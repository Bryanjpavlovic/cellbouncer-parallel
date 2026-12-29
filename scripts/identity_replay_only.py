#!/usr/bin/env python3
"""Replay current identity rules from saved evidence and report missing comparisons.

The login-node entry point prepares or submits one compute driver. Scientific
inputs are opened only by that driver. New measurements belong to a separate run.
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import traceback
import uuid

VERSION = 1
TERMINAL_FAILURE = {"FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL", "BOOT_FAIL",
                    "DEADLINE", "PREEMPTED", "REVOKED", "SPECIAL_EXIT"}


def atomic_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            json.dump(data, handle, indent=2, sort_keys=True)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def read_json(path):
    return json.loads(Path(path).read_text())


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


@contextmanager
def locked(path, *, blocking=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | (0 if blocking else fcntl.LOCK_NB))
        except BlockingIOError as exc:
            raise RuntimeError(f"A replay operation is already active: {path}") from exc
        yield


def numbers(value):
    if value is None:
        return None
    result = set()
    for part in str(value).split(","):
        part = part.strip().removeprefix("lib")
        if re.fullmatch(r"[1-9]\d*-[1-9]\d*", part):
            start, end = map(int, part.split("-"))
            if end < start:
                raise ValueError(f"Reversed library range: {part}")
            result.update(range(start, end + 1))
        elif re.fullmatch(r"[1-9]\d*", part):
            result.add(int(part))
        else:
            raise ValueError(f"Invalid library selection: {value}")
    if not result:
        raise ValueError("Library selection is empty")
    return sorted(result)


def directory(config):
    return Path(config["output_root"]) / "replay_control"


def read_state(config):
    return read_json(directory(config) / "state.json")


def write_state(config, state):
    state["updated"] = now()
    atomic_json(directory(config) / "state.json", state)


def script(config, name, operation, argument):
    folder = directory(config) / "jobs"
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / (name + ".sbatch")
    config_path = directory(config) / "config.json"
    command = shlex.join(["python3", "-B", "-u", str(Path(__file__).resolve()), operation,
                          "--config", str(config_path), "--item", str(argument)])
    root = Path(config["output_root"])
    modules = ["miniforge/3", "genomics-base/latest"]
    if operation == "_measure":
        modules.extend(["htslib/1.20", "cellbouncer/dev"])
    body = ["#!/bin/bash", "#SBATCH --nodes=1", "#SBATCH --ntasks=1", "#SBATCH --no-requeue",
            "#SBATCH --partition=" + config["partition"], "#SBATCH --time=" + config["time"],
            "#SBATCH --cpus-per-task=" + str(config["cpus"]), "#SBATCH --mem=" + config["memory"],
            "#SBATCH --output=" + str(folder / (name + "_%j.out")),
            "#SBATCH --error=" + str(folder / (name + "_%j.err")),
            "set -eo pipefail", "module purge", "module load " + shlex.join(modules), "module list 2>&1",
            "command -v python3 >/dev/null", "command -v sbatch >/dev/null" if operation == "_driver" else ":",
            "mkdir -p -- " + shlex.quote(str(root / "tmp")),
            "TASK_TMP=$(mktemp -d -- " + shlex.quote(str(root / "tmp" / "replay_${SLURM_JOB_ID:-local}.XXXXXX")) + ")",
            'export TMPDIR="$TASK_TMP" SLURM_TMPDIR="$TASK_TMP"',
            "export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1",
            "trap 'rm -rf -- \"$TASK_TMP\"' EXIT", "trap 'exit 130' INT", "trap 'exit 143' TERM", command, ""]
    if config.get("nodelist"):
        body.insert(7, "#SBATCH --nodelist=" + config["nodelist"])
    path.write_text("\n".join(body))
    subprocess.run(["bash", "-n", str(path)], check=True, capture_output=True, text=True)
    return str(path)


class SubmissionCore:
    """Use the production dispatch journal, including uncertain-acceptance recovery."""
    def __init__(self, config):
        self.config = config

    def submit_job(self, script_path, extra_args=()):
        from identity_submission import active, submission_rejected
        dispatch = active.get()
        if dispatch is None:
            raise RuntimeError("Replay submission requires the production dispatch lock")
        dispatch.stage = Path(script_path).stem
        token = dispatch.request(script_path, extra_args)
        command = ["sbatch", "--parsable", "--comment=" + token,
                   "--chdir=" + self.config["output_root"], *extra_args, str(script_path)]
        try:
            result = subprocess.run(command, check=False, capture_output=True, text=True, timeout=60)
        except FileNotFoundError:
            dispatch.rejected(token)
            raise
        except (OSError, subprocess.SubprocessError) as exc:
            # Preserve the pending intent. A timeout is not proof of rejection.
            raise RuntimeError("Slurm submission outcome is uncertain; resume reconciles accounting") from exc
        response = result.stdout.strip()
        match = re.fullmatch(r"(\d+)(?:;[^;\s]+)?", response)
        if match:
            dispatch.accepted(token, match[1])
            return match[1]
        detail = result.stderr.strip() or response or f"exit {result.returncode}"
        if result.returncode and submission_rejected(detail):
            dispatch.rejected(token)
        raise RuntimeError(f"Could not confirm replay job acceptance: {detail}")


def accepted_for(graph, dispatch):
    previous = {}
    stages = dispatch.state.get("stages", {})
    for job in graph.jobs:
        if job.name in stages:
            previous[job.id] = str(stages[job.name][0])
    return previous


def execute_graph(config, graph, *, retry=False, on_accepted=None):
    from identity_submission import claim
    with claim(directory(config)) as dispatch:
        previous = accepted_for(graph, dispatch)
        if retry and previous:
            statuses = job_states(previous.values())
            previous = {key: value for key, value in previous.items()
                        if statuses.get(value) not in TERMINAL_FAILURE}
        accepted = graph.execute(SubmissionCore(config), previously_accepted=previous, on_accepted=on_accepted)
        dispatch.finished()
    return {job.name: accepted[job.id] for job in graph.jobs}


def job_states(job_ids):
    ids = sorted(set(map(str, job_ids)))
    if not ids:
        return {}
    reply = subprocess.run(["sacct", "-X", "-n", "-P", "-j", ",".join(ids),
                            "--format=JobIDRaw,State"], capture_output=True, text=True, check=True, timeout=30)
    states = {}
    for line in reply.stdout.splitlines():
        values = line.split("|")
        if len(values) >= 2 and values[0] in ids and values[1].strip():
            states[values[0]] = values[1].strip().split()[0].rstrip("+")
    return states


def initial_graph(config, round_number, suffix=""):
    from identity_plan_preview import JobPlan
    graph = JobPlan()
    name = f"identity_replay_r{round_number:03d}_driver{suffix}"
    graph.add(name, build=lambda _: script(config, name, "_driver", round_number),
              details={"operation": "replay saved evidence and discover missing comparisons on compute node"})
    return graph


def prepare(args):
    source = Path(args.identity_root).expanduser().resolve(strict=True)
    if not source.is_dir():
        raise ValueError(f"Saved identity root is not a directory: {source}")
    root = Path(args.output_root).expanduser().resolve()
    if root == source or source in root.parents or root in source.parents:
        raise ValueError("Replay output must be separate from the saved source tree")
    if root.exists() and any(root.iterdir()):
        raise ValueError(f"Replay output is already in use; use resume or a new output directory: {root}")
    if args.cpus < 1 or args.workers < 1 or args.workers > args.cpus or args.max_rounds < 0:
        raise ValueError("Require 1 <= workers <= cpus and max-rounds >= 0 (0 means no round limit)")
    memory_match = re.fullmatch(r"([1-9]\d*)([KMGTP]?)", args.memory.upper())
    if not memory_match:
        raise ValueError("Memory must be a positive Slurm size, for example 160G")
    quantity, unit = int(memory_match[1]), memory_match[2] or "M"
    memory_mb = max(1, int(quantity * {"K": 1 / 1024, "M": 1, "G": 1024, "T": 1024 ** 2, "P": 1024 ** 3}[unit]))
    config = dict(version=VERSION, identity_root=str(source), output_root=str(root),
                  libraries=numbers(args.libraries), cpus=args.cpus, threads=args.cpus, workers=args.workers,
                  memory=args.memory.upper(), memory_mb=memory_mb, partition=args.partition, time=args.time,
                  nodelist=args.nodelist, fill_missing=False, run_mode="replay_only", new_measurements_enabled=False, max_rounds=args.max_rounds,
                  identity_policy=(str(Path(args.identity_policy).expanduser().resolve()) if args.identity_policy else None),
                  bin_dir=(str(Path(args.bin_dir).expanduser().resolve()) if args.bin_dir else None),
                  verification="skipped", created=now())
    root.mkdir(parents=True, exist_ok=True)
    atomic_json(directory(config) / "config.json", config)
    write_state(config, dict(version=VERSION, status="PREPARED", next_round=0, requests=[], rounds=[]))
    graph = initial_graph(config, 0)
    if args.submit:
        with locked(directory(config) / "driver.lock"):
            jobs = execute_graph(config, graph)
            state = read_state(config)
            state.update(status="SUBMITTED", jobs=jobs)
            write_state(config, state)
    else:
        graph.execute(SubmissionCore(config), submit=False)
        print(json.dumps(graph.describe(), indent=2))
        print(f"Prepared replay. Submit it with: orchestrate_tetraploid.py replay resume --output-root {shlex.quote(str(root))}")
    return config


def load_config(root):
    config = read_json(Path(root).expanduser().resolve() / "replay_control/config.json")
    if config.get("version") != VERSION or Path(config["output_root"]).resolve() != Path(root).expanduser().resolve():
        raise ValueError("Replay configuration does not belong to this output directory")
    return config


def publication_files(config):
    """Check this run's published products by existence only, without source scans."""
    target = Path(config["output_root"]) / "results"
    marker = target / "replay_result.json"
    if not marker.is_file():
        return [str(marker)]
    try:
        record = read_json(marker)
    except (OSError, ValueError):
        return [str(marker)]
    if (record.get("source_root"), record.get("output_root")) != (config["identity_root"], config["output_root"]):
        raise ValueError(f"Existing replay publication belongs to another run: {marker}")
    result = record.get("result", {})
    if not isinstance(result, dict) or not result.get("ledger"):
        return [str(marker) + " (missing ledger location)"]
    missing = []
    for member in record.get("products", []):
        path = (target / member).resolve()
        if target.resolve() not in path.parents:
            raise ValueError(f"Replay product is outside its publication: {path}")
        if not path.is_file():
            missing.append(str(path))
    for key in ("ledger", "assignments"):
        if key not in result:
            continue
        path = Path(result[key])
        if not path.is_absolute():
            path = target / path
        path = path.resolve()
        if target.resolve() not in path.parents:
            raise ValueError(f"Replay {key} is outside its publication: {path}")
        if key == "ledger":
            if not path.is_file():
                missing.append(str(path))
        elif not path.is_dir() or not any(member.is_file() for member in path.iterdir()):
            missing.append(str(path) + " (assignment files)")
    return missing


def resume(root):
    config = load_config(root)
    if config.get("fill_missing") is not False:
        raise RuntimeError("Legacy automatic-fill replay cannot be resumed by this recovery release; use a separate replay-only run and inspect its missing-comparison inventory")
    with locked(directory(config) / "driver.lock"):
        state = read_state(config)
        if state["status"] == "COMPLETE":
            missing = publication_files(config)
            if not missing:
                print(f"Replay complete: {Path(config['output_root']) / 'results'}")
                return state
            state.update(status="MISSING_OUTPUTS", missing_outputs=missing)
            write_state(config, state)
        from identity_submission import claim
        with claim(directory(config)) as dispatch:
            if dispatch.predecessors:
                print("Replay jobs remain active: " + ", ".join(dispatch.predecessors))
                return state
        round_number = state.get("next_round", 0)
        # A new driver retries scientific discovery, reusing completed request outputs.
        suffix = "_resume" + uuid.uuid4().hex[:8]
        jobs = execute_graph(config, initial_graph(config, round_number, suffix))
        state.update(status="SUBMITTED", jobs=jobs, error=None)
        write_state(config, state)
        return state


def show_status(root):
    config = load_config(root)
    state = read_state(config)
    if state["status"] == "COMPLETE":
        missing = publication_files(config)
        if missing:
            state = dict(state, status="MISSING_OUTPUTS", missing_outputs=missing)
    print(f"Replay: {state['status']}")
    for path in state.get("missing_outputs", []):
        print(f"Missing output: {path}")
    print(f"Output: {config['output_root']}")
    for round_info in state.get("rounds", []):
        print(f"Round {round_info['round']}: {round_info.get('comparisons', 0)} missing comparisons; "
              f"{round_info.get('tasks', 0)} measurement tasks")
    if state.get("error"):
        print(state["error"])
    if state.get("jobs"):
        states = job_states(state["jobs"].values())
        for name, job in state["jobs"].items():
            print(f"{name}: {job} {states.get(str(job), 'ACCOUNTING_PENDING')}")
        failed = {job: value for job, value in states.items() if value in TERMINAL_FAILURE}
        if failed:
            print("Replay needs resume after failed jobs: " + ", ".join(f"{job} {value}" for job, value in failed.items()))
    print(f"Logs: {directory(config) / 'jobs'}")
    return state


def request_keys(request):
    keys = request.get("keys", request.get("comparison_keys"))
    if keys is None:
        raise ValueError("Comparison discovery did not identify the requested scientific keys")
    return {json.dumps(key, sort_keys=True, separators=(",", ":")) for key in keys}


def prior_requests(config, state):
    return [read_json(path) for path in state.get("requests", [])]


def check_progress(config, state, requests):
    if not state.get("rounds") or not requests:
        return
    jobs = {name: job for previous in state["rounds"] for name, job in previous.get("measurement_jobs", {}).items()}
    if not jobs:
        return
    # A manually resumed failed worker may legitimately still be missing data.
    # An automatically released continuation already has Slurm's afterok proof.
    # Do not allow delayed accounting visibility to resubmit those same pairs.
    own = os.environ.get("SLURM_JOB_ID")
    complete = {name for previous in state["rounds"]
                if own and str(previous.get("continuation_job")) == own
                for name in previous.get("measurement_jobs", {})}
    remaining = {name: job for name, job in jobs.items() if name not in complete}
    statuses = job_states(remaining.values()) if remaining else {}
    complete.update(name for name, job in remaining.items() if statuses.get(str(job)) == "COMPLETED")
    for previous in state["rounds"]:
        for old_path, name in previous.get("request_jobs", {}).items():
            if name not in complete:
                continue
            old = read_json(old_path)
            old_keys = request_keys(old)
            for pending in requests:
                if (str(pending.get("library")), pending.get("assay")) != (str(old.get("library")), old.get("assay")):
                    continue
                repeated = old_keys & request_keys(pending)
                if repeated:
                    sample = sorted(repeated)[:3]
                    raise RuntimeError(f"Completed comparison job did not supply {len(repeated)} required outcomes. "
                                       f"No automatic resubmission: {sample}. Job {jobs[name]}; request {old_path}")


def published_paths(value, staging, target):
    if isinstance(value, dict):
        return {key: published_paths(item, staging, target) for key, item in value.items()}
    if isinstance(value, list):
        return [published_paths(item, staging, target) for item in value]
    if isinstance(value, str) and (value == str(staging) or value.startswith(str(staging) + "/")):
        return str(target) + value[len(str(staging)):]
    return value


def run_driver(config_path, round_number):
    config = read_json(config_path)
    if config.get("fill_missing") is not False:
        raise RuntimeError("Automatic calculation is disabled in the replay driver; missing comparisons require a separate measurement run")
    round_number = int(round_number)
    ctl = directory(config)
    with locked(ctl / "driver.lock", blocking=True):
        state = read_state(config)
        published = Path(config["output_root"]) / "results"
        if state["status"] == "COMPLETE" or published.exists():
            missing = publication_files(config)
            if not missing:
                state.update(status="COMPLETE", result=str(published), jobs={}, error=None)
                write_state(config, state)
                return state
            if published.exists():
                retained = published.with_name("interrupted_results_" + uuid.uuid4().hex[:12])
                published.rename(retained)
                print(f"Retained incomplete replay outputs at {retained}", flush=True)
            state["missing_outputs"] = missing
        state.update(status="REPLAYING", active_round=round_number)
        write_state(config, state)
        try:
            from identity_replay_context import context, policy
            from identity_replay_pipeline import resolve_source, prepare as prepare_evidence, finalize, pin_native_sources
            from identity_replay_comparisons import discover
            if "policy" not in config:
                with context(config):
                    config["policy"] = policy()
                atomic_json(config_path, config)
            with context(config):
                source_path = ctl / "source.json"
                if source_path.is_file():
                    source = read_json(source_path)
                else:
                    source = resolve_source(config)
                    atomic_json(source_path, source)
                attempt = uuid.uuid4().hex[:12]
                round_dir = ctl / "rounds" / f"round_{round_number:03d}" / attempt
                round_dir.mkdir(parents=True, exist_ok=True)
                extra = prior_requests(config, state)
                prepared_path = ctl / "prepared_source.json"
                if prepared_path.is_file():
                    prepared_source = read_json(prepared_path)
                    pinned_source = pin_native_sources(prepared_source, snapshot_source=source)
                    if pinned_source != prepared_source:
                        atomic_json(prepared_path, pinned_source)
                    prepared_source = pinned_source
                else:
                    prepared_source = prepare_evidence(config, source, ctl / "prepared_evidence")
                    atomic_json(prepared_path, prepared_source)
                pinned_original = pin_native_sources(source, snapshot_source=prepared_source)
                if pinned_original != source:
                    atomic_json(source_path, pinned_original)
                source = pinned_original
                atomic_json(round_dir / "source.json", prepared_source)
                requests = discover(config, prepared_source, extra, round_dir)
                check_progress(config, state, requests)
                if not requests:
                    staging = Path(tempfile.mkdtemp(prefix="result_work_", dir=config["output_root"]))
                    result = finalize(config, prepared_source, extra, staging)
                    target = Path(config["output_root"]) / "results"
                    result = published_paths(result, staging, target)
                    atomic_json(staging / "replay_result.json", dict(result=result, verification="skipped",
                                replay_mode="saved_evidence_with_missing_comparisons", source=source.get("generation"),
                                source_root=config["identity_root"], output_root=config["output_root"],
                                products=sorted(str(path.relative_to(staging)) for path in staging.rglob("*") if path.is_file()),
                                completed=now(), rounds=round_number + 1))
                    target = Path(config["output_root"]) / "results"
                    if target.exists():
                        raise ValueError(f"Replay result directory already exists: {target}")
                    staging.rename(target)
                    state.update(status="COMPLETE", result=str(target), jobs={}, error=None, missing_outputs=[])
                    write_state(config, state)
                    print(f"Replay complete: {target}", flush=True)
                    return state
                request_paths = []
                for index, request in enumerate(requests):
                    # Confirm every dispatched row has an actual discovery key.
                    request_keys(request)
                    path = round_dir / "requests" / f"request_{index:04d}.json"
                    atomic_json(path, request)
                    request_paths.append(str(path))
                summary = dict(round=round_number, attempt=attempt, tasks=len(requests),
                               comparisons=sum(len(request_keys(r)) for r in requests), requests=request_paths)
                atomic_json(round_dir / "missing.json", summary)
                if not config["fill_missing"]:
                    state.update(status="MISSING_COMPARISONS", pending=str(round_dir / "missing.json"), jobs={})
                    write_state(config, state)
                    print(f"Replay paused with missing comparisons: {round_dir / 'missing.json'}", flush=True)
                    return state
                if config["max_rounds"] and round_number >= config["max_rounds"]:
                    raise RuntimeError(f"Reached {config['max_rounds']} comparison rounds; pending requests: {round_dir / 'missing.json'}")
                from identity_plan_preview import JobPlan
                graph = JobPlan()
                parents, names = [], []
                for index, request_path in enumerate(request_paths):
                    request = requests[index]
                    name = f"identity_replay_r{round_number:03d}_{attempt}_{index:03d}_lib{request['library']}_{request['assay']}"
                    names.append(name)
                    parents.append(graph.add(name, libraries=(request["library"],),
                        build=lambda _, n=name, p=request_path: script(config, n, "_measure", p),
                        details={"operation": "measure only missing comparisons", "assay":request["assay"]}))
                next_round = round_number + 1
                continuation = f"identity_replay_r{next_round:03d}_driver_{attempt}"
                graph.add(continuation, afterok=[*parents, *([os.environ["SLURM_JOB_ID"]] if os.environ.get("SLURM_JOB_ID") else [])],
                          build=lambda _: script(config, continuation, "_driver", next_round))
                # Persist the full plan before any child can be accepted or start.
                state["requests"] = list(dict.fromkeys([*state.get("requests", []), *request_paths]))
                summary["request_jobs"] = dict(zip(request_paths, names))
                state["rounds"].append(summary)
                state.update(status="DISPATCHING", next_round=next_round)
                write_state(config, state)
                def record_acceptance(job, actual, _script):
                    state.setdefault("jobs", {})[job.name] = actual
                    if job.name in names:
                        summary.setdefault("measurement_jobs", {})[job.name] = actual
                    else:
                        summary["continuation_job"] = actual
                    write_state(config, state)
                jobs = execute_graph(config, graph, retry=True, on_accepted=record_acceptance)
                summary["measurement_jobs"] = {name: jobs[name] for name in names}
                summary["continuation_job"] = jobs[continuation]
                state.update(status="WAITING_FOR_COMPARISONS", jobs=jobs)
                write_state(config, state)
                print(f"Scheduled {len(requests)} targeted tasks; continuation job {jobs[continuation]}", flush=True)
                return state
        except BaseException as exc:
            state.update(status="FAILED", error=str(exc))
            write_state(config, state)
            raise


def run_measure(config_path, request_path):
    config = read_json(config_path)
    if config.get("fill_missing") is not True or config.get("new_measurements_enabled") is not True or config.get("run_mode") != "supplemental_measurements":
        raise RuntimeError("New measurement tasks require a separately authorized supplemental-measurements configuration")
    from identity_replay_context import context
    from identity_replay_comparisons import measure_request
    with context(config):
        return measure_request(read_json(request_path), config)


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--identity-root", "--identity-reconciliation-root", "--source-root", dest="identity_root", required=True)
    p.add_argument("--output-root", "--replay-output-root", dest="output_root", required=True)
    p.add_argument("--libraries")
    p.add_argument("--submit", action="store_true")
    p.add_argument("--no-new-comparisons", action="store_true", help="Compatibility option: replay is always saved-data-only; missing comparisons are reported separately")
    p.add_argument("--cpus", type=int, default=32)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--memory", default="160G")
    p.add_argument("--partition", default="foreground_b")
    p.add_argument("--time", default="7-00:00:00")
    p.add_argument("--nodelist")
    p.add_argument("--max-rounds", type=int, default=0, help="Optional comparison-round limit; 0 means no limit")
    p.add_argument("--identity-policy", "--policy-file", dest="identity_policy")
    p.add_argument("--bin-dir")
    return p


def run_namespace(args):
    source = getattr(args, "identity_reconciliation_root", None) or getattr(args, "identity_root", None)
    output = getattr(args, "replay_output_root", None) or getattr(args, "output_root", None)
    if not source or not output:
        raise ValueError("Replay requires --identity-root and a separate --replay-output-root")
    argv = ["--identity-root", str(source), "--output-root", str(output)]
    for key in ("libraries", "identity_policy", "bin_dir"):
        value = getattr(args, key, None)
        if value is not None:
            argv.extend(["--" + key.replace("_", "-"), str(value)])
    if getattr(args, "submit", False):
        argv.append("--submit")
    return main(argv)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    argv = [value for value in argv if value != "--replay-only"]
    if argv and argv[0] in {"_driver", "_measure"}:
        kind = argv.pop(0)
        p = argparse.ArgumentParser()
        p.add_argument("--config", required=True)
        p.add_argument("--item", required=True)
        args = p.parse_args(argv)
        if not os.environ.get("SLURM_JOB_ID"):
            p.error("Replay workers run inside submitted Slurm jobs")
        return run_driver(args.config, args.item) if kind == "_driver" else run_measure(args.config, args.item)
    if argv and argv[0] in {"status", "resume"}:
        kind = argv.pop(0)
        p = argparse.ArgumentParser()
        p.add_argument("--output-root", "--replay-output-root", required=True, dest="output_root")
        args = p.parse_args(argv)
        return show_status(args.output_root) if kind == "status" else resume(args.output_root)
    return prepare(parser().parse_args(argv))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
