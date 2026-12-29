#!/usr/bin/env python3
"""Run isolated CellBouncer investigation stages from existing evidence.

Python 3.9+, standard library. Use launch, status, and harvest for session tasks.
Use replay --initial-rules --submit for saved-only initial decisions.
Use launch --sessions 02 --measure-required with a separate output root to
authorize only missing parent contrasts. Supply the same --parent-store for
subsequent runs. Both commands operate on a completed demultiplexing release.
Plain replay retains the established full-pipeline replay interface.
The previous workflow is orchestrate_tetraploid_swap.py. Historical flag-style
callbacks remain compatible. Stage adapters own scientific computation.
"""
from __future__ import annotations

import argparse
import ast
from collections import defaultdict
from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import fcntl
import gzip
import importlib.util
from itertools import zip_longest
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
import uuid
import zipfile

RULE_VERSION = "numeric-nn-r25"
VERSION = "2026-12-17-" + RULE_VERSION
# Isolated Python skips the script directory. Only import installed siblings.
if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_parameters import load_parameter_file, parameter_file
ROOT = Path(load_parameter_file("legacy_workflow_defaults.json")["identity_runner"]["output_root"])
TERMINAL = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
            "NODE_FAIL", "BOOT_FAIL", "DEADLINE", "PREEMPTED", "REVOKED", "SPECIAL_EXIT"}
DEFAULT_MODULES = ["miniforge/3", "genomics-base/latest"]
REJECTED = re.compile(r"Invalid (?:partition|account|qos|QOS|job array|generic resource|feature)|"
                      r"Requested node configuration is not available|Unable to open file|"
                      r"unrecognized option|Invalid --|Job violates accounting/QOS policy|"
                      r"Requested time limit is invalid|QOSMaxSubmitJobPerUserLimit|AssocMaxSubmitJobLimit", re.I)


def now():
    return datetime.now(timezone.utc).isoformat(timespec="microseconds")


def read_json(path, default=None):
    try:
        with Path(path).open() as handle:
            return json.load(handle)
    except FileNotFoundError:
        return {} if default is None else default


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            json.dump(value, handle, indent=2, sort_keys=True)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


@contextmanager
def lock(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"Another operation owns {path}; retry after it finishes") from exc
        yield


def query(argv, timeout=30):
    try:
        proc = subprocess.run(argv, capture_output=True, text=True, timeout=timeout)
        return proc.returncode, proc.stdout, proc.stderr
    except (OSError, subprocess.SubprocessError) as exc:
        return -1, "", str(exc)


def library_numbers(values):
    result = set()
    for value in values:
        for part in str(value).split(","):
            part = part.removeprefix("lib")
            if re.fullmatch(r"[1-9]\d*-[1-9]\d*", part):
                first, last = map(int, part.split("-"))
                if first > last:
                    raise ValueError(f"Reversed library range: {part}")
                result.update(range(first, last + 1))
            elif re.fullmatch(r"[1-9]\d*", part):
                result.add(int(part))
            else:
                raise ValueError(f"Invalid library: {value}")
    if not result:
        raise ValueError("Select at least one library")
    return sorted(result)


def load_adapters(paths):
    definitions, owners = {}, {}
    for index, path in enumerate(paths):
        path = Path(path).resolve(strict=True)
        spec = importlib.util.spec_from_file_location(f"identity_adapter_{index}", path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        # A worker's adapter may import its private sibling modules.
        if str(path.parent) not in sys.path:
            sys.path.insert(0, str(path.parent))
        spec.loader.exec_module(module)
        if not callable(getattr(module, "run", None)) or not callable(getattr(module, "validate", None)):
            raise ValueError(f"Adapter needs run() and validate(): {path}")
        for name, settings in module.STAGES.items():
            if not re.fullmatch(r"[a-z][a-z0-9_]*", name) or name in definitions:
                raise ValueError(f"Duplicate or invalid stage: {name}")
            item = dict(settings)
            item.setdefault("deps", [])
            item.setdefault("scope", "library")
            item.setdefault("cpus", 1)
            item.setdefault("mem", "4G")
            item.setdefault("modules", DEFAULT_MODULES)
            if item["scope"] not in {"library", "cohort"}:
                raise ValueError(f"Invalid scope for {name}")
            if not re.fullmatch(r"(?:shared|session0[123])", item["session"]):
                raise ValueError(f"Invalid session for {name}")
            definitions[name] = item
            owners[name] = (module, str(path))
    for name, settings in definitions.items():
        unknown = set(settings["deps"]) - definitions.keys()
        if unknown:
            raise ValueError(f"Unknown dependencies for {name}: {sorted(unknown)}")
    return definitions, owners


def verify_initial_code(owners, *, on_worker=False):
    """Check this installation, never hash or open scientific inputs on the head."""
    adapter, source = owners["reconciliation"]
    directory = Path(source).parent
    rules = getattr(adapter, "rules", None)
    modules = {"identity_session_tasks": adapter, "identity_initial_rules": rules}
    for name in ("identity_initial_mt", "identity_parent_scores",
                 "identity_parent_import", "identity_parent_measurements"):
        if on_worker:
            modules[name] = importlib.import_module(name)
        else:
            # Do not import the native scoring stack on the submission host.
            path = directory / (name + ".py")
            tree = ast.parse(path.read_bytes(), filename=str(path))
            version = [getattr(item.value, "value", None) for item in tree.body
                       if isinstance(item, ast.Assign)
                       and any(getattr(k, "id", None) == "RULE_VERSION" for k in item.targets)]
            if version != [RULE_VERSION]:
                raise ValueError(f"Mixed identity code in {path}. Expected {RULE_VERSION}")
    for name, module in modules.items():
        if (getattr(module, "RULE_VERSION", None) != RULE_VERSION or
                Path(module.__file__).resolve() != (directory / (name + ".py")).resolve()):
            raise ValueError(f"Mixed identity code in {name}. Expected {RULE_VERSION} in {directory}")


def workflow(config):
    if config.get("initial_evidence"):
        mode = "targeted parent recovery" if config.get("measure_required") else "saved evidence only"
        return f"Simplified identity rules {RULE_VERSION}, {mode}"
    return "Session analysis"


def verify_decision_receipt(info):
    """These checks use the worker receipt only. Per-cell validation stays on the worker."""
    n = info["n_cells"]
    coverage = info["input_coverage"]
    if (info.get("rule_version") != RULE_VERSION or
            sum(info["rule_counts"].values()) != n or
            coverage.get("numeric_nn_scores", 0) + coverage.get("NN", 0) != n):
        raise ValueError("Rule version or per-cell coverage mismatch")
    if (info.get("evidence_ready") is not (info["status"] == "COMPLETE") or
            not 0 <= info["n_final_calls"] <= n or
            info["n_final_calls"] + info["n_unresolved_calls"] != n or
            type(info.get("release_ready")) is not bool or
            info["release_ready"] != bool(info["evidence_ready"] and n and info["n_final_calls"] == n)):
        raise ValueError("Inconsistent identity readiness counts")


def selected_stages(definitions, sessions, explicit=None):
    chosen = set(explicit or [name for name, item in definitions.items()
                             if item["session"] in {"session" + x for x in sessions}])
    if not chosen or chosen - definitions.keys():
        raise ValueError(f"Unknown or empty stage selection: {sorted(chosen)}")
    order, visiting, visited = [], set(), set()
    def visit(name):
        if name in visiting:
            raise ValueError(f"Dependency cycle at {name}")
        if name in visited:
            return
        visiting.add(name)
        for parent in definitions[name]["deps"]:
            visit(parent)
        visiting.remove(name)
        visited.add(name)
        order.append(name)
    for name in definitions:
        if name in chosen:
            visit(name)
    return order


def units(stage, config):
    return [0] if stage["scope"] == "cohort" else config["libraries"]


def output_dir(config, definitions, stage, unit):
    item = definitions[stage]
    return Path(config["output_root"]) / item["session"] / stage / ("cohort" if unit == 0 else f"lib{unit}")


def control(config):
    return Path(config["output_root"]) / "_control"


def task_key(stage, unit):
    return f"{stage}:{unit}"


def parents_for(definitions, stage, unit, config):
    for parent in definitions[stage]["deps"]:
        if definitions[parent]["scope"] == "cohort":
            yield parent, 0
        elif unit:
            yield parent, unit
        else:
            for library in config["libraries"]:
                yield parent, library


def check(owners, definitions, config, stage, unit, full=False, path=None):
    try:
        if config.get("initial_evidence") and not full and stage in {"prepare","reconciliation"}:
            # Only inspect receipts and paths on the submission host. Old hashes,
            # timestamps and compressed scientific tables are never opened here.
            dest = output_dir(config, definitions, stage, unit)
            info = read_json(dest / "summary.json")
            versions = {VERSION}
            if stage == "prepare" and all("demux_original_assignment" in p.get("fields", ())
                                           for p in info.get("products", [])):
                # Reuse only slices with the original demultiplexing column.
                versions.update({"2026-12-17-parent-recovery", "2026-12-17-numeric-nn-r24"})
            if (info.get("stage") != stage or info.get("unit") != unit or
                info.get("runner_version") not in versions or
                info.get("status") not in {"PARTIAL","COMPLETE"}):
                return False, "Current worker receipt absent"
            if stage == "prepare" and not set(config["libraries"]) <= set(info["selected_libraries"]):
                return False, "Need additional library slices"
            if stage == "reconciliation" and info.get("decision_pass") != config.get("decision_pass"):
                return False, "Decision refresh requested"
            if stage == "reconciliation":
                verify_decision_receipt(info)
            for product in info["products"]:
                if not (dest / product["path"]).is_file():
                    return False, "Worker product missing: " + product["path"]
            return True, "Worker receipt and products present"
        return owners[stage][0].validate(stage, unit, config,
                                        path or output_dir(config, definitions, stage, unit), full=full)
    except Exception as exc:
        return False, f"{type(exc).__name__}: {exc}"


def journals(config):
    return [(p, read_json(p)) for p in sorted((control(config) / "submissions").glob("*/submission.json"))]


def recover_submission(path, record):
    if record.get("state") != "UNKNOWN":
        return record
    reply = path.parent / "submit.out"
    parsed = re.fullmatch(r"(\d+)(?:;[^\s;]+)?", reply.read_text().strip()) if reply.is_file() else None
    candidates = {parsed[1]} if parsed else set()
    if not candidates:
        commands = [
            ["squeue", "-h", "-r", "--name", record["job_name"], "-o", "%i|%j"],
            ["sacct", "-n", "-P", "-X", "-S", record["created"][:10],
             "--name", record["job_name"], "--format=JobID,JobName%100"],
        ]
        for command in commands:
            rc, out, _ = query(command)
            if rc == 0:
                for line in out.splitlines():
                    parts = line.split("|")
                    if len(parts) > 1 and parts[1].strip() == record["job_name"]:
                        match = re.fullmatch(r"(\d+)(?:_\d+)?", parts[0].strip())
                        if match:
                            candidates.add(match[1])
    if len(candidates) == 1:
        record.update(state="SUBMITTED", job_id=candidates.pop(), recovered=now())
        atomic_json(path, record)
    return record


def scheduler(records):
    ids = sorted({r["job_id"] for _, r in records if r.get("job_id")})
    rows, errors = {}, []
    if not ids:
        return rows, errors
    since = min(r["created"][:10] for _, r in records if r.get("job_id"))
    rc, out, err = query(["sacct", "-n", "-P", "-X", "-S", since,
                          "-j", ",".join(ids), "--format=JobID,State%40,ExitCode"])
    if rc == 0:
        for line in out.splitlines():
            fields = [x.strip() for x in line.split("|")]
            if len(fields) >= 3 and fields[1] and re.fullmatch(r"\d+(?:_\d+)?", fields[0]):
                rows[fields[0]] = {"state": fields[1].split()[0].rstrip("+"), "exit": fields[2], "reason": "", "live": False}
    else:
        errors.append("sacct: " + err.strip())
    rc, out, err = query(["squeue", "-h", "-r", "-j", ",".join(ids), "-o", "%i|%T|%R"])
    if rc == 0:
        for line in out.splitlines():
            fields = [x.strip() for x in line.split("|", 2)]
            if len(fields) == 3 and re.fullmatch(r"\d+(?:_\d+)?", fields[0]):
                rows[fields[0]] = {"state": fields[1], "exit": "", "reason": fields[2], "live": True}
    else:
        errors.append("squeue: " + err.strip())
    return rows, errors


def latest_tasks(records):
    latest = {}
    for path, record in sorted(records, key=lambda p: (p[1].get("created", ""), p[1].get("created_ns", 0))):
        for unit in record["units"]:
            latest[task_key(record["stage"], unit)] = (path, record)
    return latest


def task_state(stage, unit, valid, reason, latest, snapshot):
    if valid:
        return {"state": "COMPLETE", "reason": reason}
    old = latest.get(task_key(stage, unit))
    if not old:
        return {"state": "READY", "reason": reason}
    _, record = old
    if record.get("state") == "REJECTED":
        return {"state": "RETRY", "reason": record.get("error", reason)}
    if not record.get("job_id"):
        return {"state": "UNKNOWN", "reason": f"Unconfirmed submission {old[0]}"}
    jid = f"{record['job_id']}_{unit}"
    job = snapshot.get(jid, {})
    state = job.get("state", "UNKNOWN")
    if job.get("live") and state not in TERMINAL:
        return {"state": "LIVE", "job_id": jid, "base_id": record["job_id"], **job,
                "task_state": "LIVE", "record": record}
    if state in TERMINAL:
        return {"state": "RETRY", "reason": f"{state}; {reason}", "job_id": jid}
    return {"state": "UNKNOWN", "reason": f"Job {jid} is neither confirmed live nor terminal; {reason}", "job_id": jid}


def partial_retry(info, stage, config):
    # Retry only on a new, explicit launch. Do not loop or resubmit from status.
    if info.get("status") != "PARTIAL":
        return False
    if stage == "prepare":
        return bool(set(config["libraries"]) - set(info.get("valid_libraries", [])))
    return stage == "reconciliation"


def render_job(spec_path, modules):
    loads = "module purge\n" + "".join("module load " + shlex.quote(x) + "\n" for x in modules)
    return ("#!/bin/bash -l\nset -eo pipefail\numask 077\n" + loads +
            "module list 2>&1\ncommand -v python3 >/dev/null\n" +
            "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1\n" +
            "exec python3 -B " + shlex.quote(str(Path(__file__).resolve())) +
            " _worker --job " + shlex.quote(str(spec_path)) + " --unit \"${SLURM_ARRAY_TASK_ID:?}\"\n")


def submit(stage, selected, dep_corr, dep_ok, config, definitions, owners):
    item = definitions[stage]
    attempt = uuid.uuid4().hex
    folder = control(config) / "submissions" / attempt
    folder.mkdir(parents=True)
    resources = dict(item)
    if stage == "reconciliation" and config.get("measure_required"):
        resources.update(cpus=8, mem="48G", max_concurrent=2)
    elif stage == "reconciliation":
        resources.update(max_concurrent=3)
    resources.update(config.get("resources", {}).get(stage, {}))
    resources.update(config.get("resource_overrides", {}))
    cpus = int(resources.get("cpus", 1))
    if cpus < 1:
        raise ValueError("CPU count must be positive")
    modules = resources.get("modules", DEFAULT_MODULES)
    specification = {"stage": stage, "units": selected, "config": config,
                     "modules": config["adapter_paths"], "resources": {"cpus": cpus},
                     "runner_version": VERSION}
    atomic_json(folder / "job.json", specification)
    script = folder / "worker.sbatch"
    script.write_text(render_job(folder / "job.json", modules))
    checked = subprocess.run(["bash", "-n", str(script)], capture_output=True, text=True)
    if checked.returncode:
        raise ValueError(checked.stderr)
    job_name = "cbi_" + stage[:20] + "_" + attempt[:12]
    array = ",".join(map(str, selected))
    maximum = int(resources.get("max_concurrent", config.get("max_concurrent", 0)))
    if maximum < 0:
        raise ValueError("max_concurrent must be nonnegative")
    if maximum:
        array += "%" + str(maximum)
    command = ["sbatch", "--parsable", "--nodes=1", "--ntasks=1", "--no-requeue",
               "--partition=" + str(resources.get("partition", config.get("partition", "foreground_b"))),
               "--time=" + str(resources.get("time", config.get("time", "7-00:00:00"))),
               "--cpus-per-task=" + str(cpus), "--mem=" + str(resources.get("mem", "4G")),
               "--array=" + array, "--job-name=" + job_name,
               "--chdir=" + str(folder), "--output=" + str(folder / "%A_%a.out"),
               "--error=" + str(folder / "%A_%a.err")]
    if resources.get("nodelist", config.get("nodelist")):
        command.append("--nodelist=" + str(resources.get("nodelist", config.get("nodelist"))))
    dependencies = []
    if dep_corr:
        dependencies.append("aftercorr:" + ":".join(sorted(dep_corr)))
    if dep_ok:
        dependencies.append("afterok:" + ":".join(sorted(dep_ok)))
    if dependencies:
        command += ["--dependency=" + ",".join(dependencies), "--kill-on-invalid-dep=yes"]
    command.append(str(script))
    record = {"stage": stage, "units": selected, "state": "UNKNOWN", "created": now(), "created_ns": time.time_ns(),
              "job_name": job_name, "command": command, "dependencies": dependencies,
              "dependency_tasks": {str(u): config.get("_dependency_tasks", {}).get(str(u), []) for u in selected}}
    receipt = folder / "submission.json"
    atomic_json(receipt, record)
    try:
        with (folder / "submit.out").open("w") as stdout, (folder / "submit.err").open("w") as stderr:
            proc = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=45)
        record["returncode"] = proc.returncode
        response = (folder / "submit.out").read_text().strip()
        match = re.fullmatch(r"(\d+)(?:;[^\s;]+)?", response)
        if match:
            record.update(state="SUBMITTED", job_id=match[1])
        elif proc.returncode and REJECTED.search((folder / "submit.err").read_text()):
            record.update(state="REJECTED", error=(folder / "submit.err").read_text().strip())
        else:
            record["error"] = "Submission outcome uncertain; use status before retrying"
    except FileNotFoundError as exc:
        record.update(state="REJECTED", error=str(exc))
    except (OSError, subprocess.SubprocessError) as exc:
        record["error"] = str(exc)
    atomic_json(receipt, record)
    record = recover_submission(receipt, record)
    print(f"{stage}: {record.get('job_id', record['state'])}; units {','.join(map(str, selected))}; "
          f"{cpus} CPU, {resources.get('mem', '4G')} RAM; "
          f"partition {resources.get('partition', config.get('partition', 'foreground_b'))}; "
          f"time {resources.get('time', config.get('time', '7-00:00:00'))}; "
          f"array limit {maximum or 'scheduler'}; logs {folder}", flush=True)
    return record


def launch(config, definitions, owners, order):
    # Only short planning/submission is serialized. No computation runs here.
    with lock(control(config) / "launch.lock"):
        old_config = read_json(control(config) / "run.json")
        if old_config and old_config.get("ledger") != config.get("ledger"):
            raise ValueError("This output root belongs to a different ledger; use a new output root")
        atomic_json(control(config) / "run.json", config)
        records = [(path, recover_submission(path, r)) for path, r in journals(config)]
        snapshot, errors = scheduler(records)
        latest = latest_tasks(records)
        available, submitted, issues = set(), {}, []
        for stage in order:
            batches = defaultdict(list)
            dep_tasks = {}
            for unit in units(definitions[stage], config):
                key = task_key(stage, unit)
                valid, reason = check(owners, definitions, config, stage, unit)
                receipt = {}
                if config.get("initial_evidence") and stage in {"prepare", "reconciliation"}:
                    try:
                        receipt = read_json(output_dir(config, definitions, stage, unit) / "summary.json")
                    except (OSError, ValueError):
                        receipt = {}
                    if not isinstance(receipt, dict):
                        receipt = {}
                    if valid and partial_retry(receipt, stage, config):
                        valid, reason = False, "Recheck partial evidence in a worker"
                if valid:
                    available.add(key)
                    print(f"{key}: reuse")
                    continue
                parents, corr, afterok, blocked = [], set(), set(), []
                for parent, parent_unit in parents_for(definitions, stage, unit, config):
                    pkey = task_key(parent, parent_unit)
                    if pkey in available:
                        continue
                    job = submitted.get(pkey)
                    if not job:
                        blocked.append(pkey)
                    else:
                        parents.append(job["job_id"])
                        if definitions[stage]["scope"] == definitions[parent]["scope"] == "library":
                            corr.add(job["base_id"])
                        else:
                            afterok.add(job["job_id"])
                state = task_state(stage, unit, False, reason, latest, snapshot)
                if state.get("task_state") == "LIVE":
                    old_parents = state["record"].get("dependency_tasks", {}).get(str(unit), [])
                    replacement = set(old_parents) != set(parents)
                    waiting = state["state"] == "PENDING" and "Dependency" in state.get("reason", "")
                    if waiting and not blocked and (replacement or "NeverSatisfied" in state.get("reason", "")):
                        rc, _, err = query(["scancel", state["job_id"]])
                        if rc:
                            issues.append(f"{key}: could not cancel obsolete pending dependency: {err}")
                            continue
                        print(f"{key}: replaced obsolete pending job {state['job_id']}")
                    else:
                        submitted[key] = {"base_id": state["base_id"], "job_id": state["job_id"]}
                        print(f"{key}: live {state['job_id']} {state['state']}")
                        continue
                elif state["state"] == "UNKNOWN":
                    # Accounting can expire. Only an atomically published receipt
                    # from the exact latest submission proves it already returned.
                    if key not in latest or receipt.get("job_token") != latest[key][0].parent.name:
                        issues.append(f"{key}: {state['reason']}")
                        continue
                if blocked:
                    issues.append(f"{key}: blocked by {', '.join(blocked)}")
                    continue
                try:
                    if hasattr(owners[stage][0], "preflight"):
                        owners[stage][0].preflight(stage, unit, config)
                    elif stage == "prepare":
                        ledger = Path(config["ledger"])
                        if not ledger.is_file() or ledger.stat().st_size == 0:
                            raise ValueError(f"Required ledger is missing/empty: {ledger}")
                    batches[(tuple(sorted(corr)), tuple(sorted(afterok)))].append(unit)
                    dep_tasks[str(unit)] = sorted(parents)
                except Exception as exc:
                    issues.append(f"{key}: {exc}")
            for (corr, afterok), selected in batches.items():
                run_config = dict(config, _dependency_tasks=dep_tasks)
                try:
                    record = submit(stage, selected, corr, afterok, run_config, definitions, owners)
                    if record.get("job_id"):
                        for unit in selected:
                            submitted[task_key(stage, unit)] = {"base_id": record["job_id"],
                                                              "job_id": f"{record['job_id']}_{unit}"}
                    else:
                        issues.append(f"{stage}: {record['state']}: {record.get('error', '')}")
                except Exception as exc:
                    issues.append(f"{stage}: {exc}")
        for problem in issues:
            print("BLOCKED " + problem, file=sys.stderr)
        if issues and errors:
            print("Scheduler diagnostics: " + "; ".join(errors), file=sys.stderr)
        return 1 if issues else 0


def preserve_prepared_slices(dest, staging):
    """Keep existing readers stable when a cohort gains libraries.

    Compare actual uncompressed content only for this expansion. This is not a
    launch-time source fingerprint or a gate on ordinary output reuse.
    """
    if not dest.exists():
        return set()
    try:
        previous = read_json(dest / "summary.json")
        if not isinstance(previous, dict):
            previous = {}
    except (OSError, ValueError):
        previous = {}
    current = read_json(staging / "summary.json")
    products = {item["path"]: item for item in current["products"]}
    descriptions = previous.get("products")
    descriptions = descriptions if isinstance(descriptions, list) else []
    old_products = {item["path"]: item for item in descriptions
                    if isinstance(item, dict) and isinstance(item.get("path"), str)
                    and isinstance(item.get("fields"), list) and isinstance(item.get("rows"), int)
                    and isinstance(item.get("size_bytes"), int)}
    old_names = set(old_products)
    preserved = set()
    if old_names - products.keys():
        raise ValueError("Preparation would remove an existing library slice; use a new output root")
    for name, item in products.items():
        old, new = dest / name, staging / name
        description = old_products.get(name)
        # A failed publication may leave unlisted additions. Missing or damaged
        # published products and unlisted leftovers are repairable task output.
        if description is None or not old.is_file():
            continue
        try:
            if old.stat().st_size != description.get("size_bytes"):
                continue
            with gzip.open(old, "rt", newline="") as handle:
                rows = csv.reader(handle, delimiter="\t")
                header = next(rows, [])
                if header != description["fields"]:
                    continue
                count, malformed = 0, False
                for row in rows:
                    count += 1
                    malformed |= len(row) != len(header)
                if malformed or count != description["rows"]:
                    continue
        except (OSError, EOFError, UnicodeError, csv.Error):
            continue
        if item["fields"] == description["fields"] + ["demux_original_assignment"]:
            # An R23/R24 narrow ledger gains original RNA provenance. Verify
            # every earlier field before replacing this derived slice.
            with gzip.open(old, "rt", newline="") as left, gzip.open(new, "rt", newline="") as right:
                for a, b in zip_longest(csv.reader(left, delimiter="\t"), csv.reader(right, delimiter="\t")):
                    if a is None or b is None or a != b[:-1]:
                        raise ValueError("RNA provenance upgrade changed the base ledger. Use a new output root")
            continue
        with gzip.open(old, "rb") as left, gzip.open(new, "rb") as right:
            while True:
                a, b = left.read(1024 * 1024), right.read(1024 * 1024)
                if a != b:
                    raise ValueError("Preparation would change an existing library slice; use a new output root")
                if not a:
                    break
        new.unlink()
        shutil.copy2(old, new)
        item["size_bytes"] = old.stat().st_size
        preserved.add(name)
    atomic_json(staging / "summary.json", current)
    return preserved


def publish_preparation(dest, staging, preserved):
    if not dest.exists():
        os.replace(staging, dest)
        return
    # Publish additions first and summary last. Existing readers never lose
    # their directory, summary, or open input files during scope expansion.
    current = read_json(staging / "summary.json")
    for item in current["products"]:
        target = dest / item["path"]
        target.parent.mkdir(parents=True, exist_ok=True)
        if item["path"] not in preserved:
            os.replace(staging / item["path"], target)
    os.replace(staging / "summary.json", dest / "summary.json")
    shutil.rmtree(staging)


def worker(job_path, unit):
    specification = read_json(job_path)
    if unit not in specification["units"]:
        raise ValueError(f"Unit {unit} is not selected in {job_path}")
    config = specification["config"]
    if config.get("initial_evidence") and not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("Initial evidence processing belongs in a Slurm allocation")
    definitions, owners = load_adapters(specification["modules"])
    stage = specification["stage"]
    initial = config.get("initial_evidence") and stage in {"prepare", "reconciliation"}
    token = Path(job_path).parent.name
    if initial:
        if specification.get("runner_version") != VERSION:
            raise ValueError("Worker version differs from the submitted identity run")
        verify_initial_code(owners, on_worker=stage == "reconciliation")
    dest = output_dir(config, definitions, stage, unit)
    event = control(config) / "execution" / f"{stage}_{unit}.json"
    with lock(control(config) / "locks" / f"{stage}_{unit}.lock"):
        valid, reason = check(owners, definitions, config, stage, unit)
        if valid and initial:
            existing = read_json(dest / "summary.json")
            if partial_retry(existing, stage, config) and existing.get("job_token") != token:
                valid = False
        if valid:
            print(f"REUSED {stage}:{unit}: {reason}")
            return 0
        for parent, parent_unit in parents_for(definitions, stage, unit, config):
            okay, why = check(owners, definitions, config, parent, parent_unit)
            if not okay:
                raise ValueError(f"Required producer {parent}:{parent_unit} is unusable: {why}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(prefix=f".{dest.name}.partial-", dir=dest.parent))
        task_work = dest.parent / (dest.name + ".work")
        checkpoint = dest.parent / (dest.name + ".checkpoints")
        task_work.mkdir(exist_ok=True)
        checkpoint.mkdir(exist_ok=True)
        temp = Path(tempfile.mkdtemp(prefix="tmp-", dir=task_work))
        run_config = dict(config, cpus=specification["resources"]["cpus"],
                          threads=specification["resources"]["cpus"],
                          task_work_dir=str(task_work), task_checkpoint_dir=str(checkpoint),
                          task_log_dir=str(Path(job_path).parent))
        if stage == "prepare":
            # Expanding a subset must retain already prepared library slices.
            try:
                previous_scope = read_json(dest / "summary.json")
                if isinstance(previous_scope, dict) and previous_scope.get("source_path") == config.get("ledger"):
                    run_config["libraries"] = library_numbers(
                        [*config["libraries"], *previous_scope.get("selected_libraries", [])])
            except (ValueError, TypeError):
                pass
            # Recover the prior scope even if its summary was interrupted.
            existing = [int(p.name.split(".")[0][3:])
                        for p in (dest / "libraries").glob("lib*.cells.tsv.gz")
                        if re.fullmatch(r"lib[1-9]\d*\.cells\.tsv\.gz", p.name)]
            run_config["libraries"] = library_numbers([*run_config["libraries"], *existing])
        os.environ.update(TMPDIR=str(temp), TMP=str(temp), TEMP=str(temp),
                          XDG_CACHE_HOME=str(temp / "cache"), MPLCONFIGDIR=str(temp / "matplotlib"))
        atomic_json(event, {"stage": stage, "unit": unit, "state": "RUNNING", "started": now(),
                            "job": os.environ.get("SLURM_JOB_ID", ""), "output": str(dest)})
        try:
            owners[stage][0].run(stage, unit, run_config, staging)
            if initial:
                meta = read_json(staging / "summary.json")
                meta.update(runner_version=VERSION, workflow_description=workflow(config), job_token=token,
                            decision_pass=config.get("decision_pass"))
                if stage == "reconciliation":
                    verify_decision_receipt(meta)
                atomic_json(staging / "summary.json", meta)
            if stage == "prepare":
                preserved = preserve_prepared_slices(dest, staging)
            valid, reason = check(owners, definitions, config, stage, unit, full=True, path=staging)
            if not valid:
                raise ValueError(f"Primary output invalid: {reason}")
            if stage == "prepare":
                publish_preparation(dest, staging, preserved)
            else:
                previous = None
                if dest.exists():
                    previous = dest.parent / ("." + dest.name + ".previous-" + uuid.uuid4().hex)
                    os.replace(dest, previous)
                try:
                    os.replace(staging, dest)
                except BaseException:
                    if previous is not None:
                        os.replace(previous, dest)
                    raise
            outcome=read_json(dest/"summary.json").get("status","COMPLETE") if stage=="reconciliation" else "COMPLETE"
            atomic_json(event, {"stage": stage, "unit": unit, "state": outcome, "finished": now(),
                                "output": str(dest), "reason": reason})
            print(f"{outcome} {stage}:{unit}: {reason}")
            return 0
        except BaseException as exc:
            atomic_json(event, {"stage": stage, "unit": unit, "state": "FAILED", "finished": now(),
                                "error": str(exc), "partial_output": str(staging)})
            raise
        finally:
            shutil.rmtree(temp, ignore_errors=True)


def status_rows(config, definitions, owners, order):
    records = [(p, recover_submission(p, r)) for p, r in journals(config)]
    snapshot, errors = scheduler(records)
    latest = latest_tasks(records)
    rows = []
    for stage in order:
        for unit in units(definitions[stage], config):
            valid, reason = check(owners, definitions, config, stage, unit)
            key = task_key(stage, unit)
            if valid and config.get("initial_evidence") and key in latest:
                previous = read_json(output_dir(config, definitions, stage, unit) / "summary.json")
                if (partial_retry(previous, stage, config)
                        and previous.get("job_token") != latest[key][0].parent.name):
                    valid, reason = False, "Earlier receipt is partial. A later submission exists"
            state = task_state(stage, unit, valid, reason, latest, snapshot)
            if valid and stage == "prepare":
                preparation = read_json(output_dir(config, definitions, stage, unit) / "summary.json")
                if preparation.get("status") == "PARTIAL":
                    state["state"] = "PARTIAL"
                    state["reason"] = "Usable partial preparation; rejected libraries: " + ",".join(
                        sorted(preparation.get("rejected_libraries", {}), key=int))
            if valid and stage == "reconciliation":
                info=read_json(output_dir(config, definitions, stage, unit) / "summary.json")
                parent=info.get("parent_recovery",{})
                coverage=info.get("input_coverage",{})
                state["state"]=info["status"]
                state["reason"]=(f"parent gaps {parent.get('remaining_contrasts','unknown')}, "
                                 f"prior recovery {parent.get('PRIOR_RECOVERY',0)}, "
                                 f"saved supplements {parent.get('SAVED_SUPPLEMENT',0)}, "
                                 f"recovery returns {parent.get('AUTHORIZED_RECOVERY',0)}, "
                                 f"other input issues {coverage.get('input_gaps','unknown')}")
            rows.append({"stage": stage, "unit": unit, "state": state["state"],
                         "job_id": state.get("job_id", ""), "reason": state.get("reason", reason),
                         "output": str(output_dir(config, definitions, stage, unit))})
    return rows, errors


def readiness(rows):
    selected = [r for r in rows if r["stage"] == "reconciliation"]
    summaries = [read_json(Path(r["output"]) / "summary.json") for r in selected
                 if r["state"] in {"COMPLETE", "PARTIAL"}]
    complete = bool(selected) and len(summaries) == len(selected)
    evidence = complete and all(s.get("evidence_ready") for s in summaries)
    release = evidence and all(s.get("release_ready") for s in summaries)
    return dict(evidence_ready=evidence, release_ready=release,
                n_final_calls=sum(s.get("n_final_calls", 0) for s in summaries),
                n_cells_reviewed=sum(s["n_cells"] for s in summaries))


def readiness_message(summary):
    return ("Evidence {}. Final calls {:,} of {:,} reviewed cells. Release {}.".format(
        "ready" if summary["evidence_ready"] else "incomplete",
        summary["n_final_calls"], summary["n_cells_reviewed"],
        "ready" if summary["release_ready"] else "not ready"))


def show_status(config, definitions, owners, order):
    rows, errors = status_rows(config, definitions, owners, order)
    print("stage\tunit\tstate\tjob_id\treason")
    for row in rows:
        print("\t".join(str(row[x]).replace("\n", " ") for x in ("stage", "unit", "state", "job_id", "reason")))
    for message in errors:
        print("Scheduler warning: " + message, file=sys.stderr)
    selected = [r for r in rows if r["stage"]=="reconciliation"]
    if selected:
        print(readiness_message(readiness(rows)))
    ready = [r for r in selected if r["state"] in {"COMPLETE","PARTIAL"}]
    if ready:
        summaries=[read_json(Path(r["output"])/"summary.json") for r in ready]
        def total(section,key):
            return sum(s.get(section,{}).get(key,0) for s in summaries)
        print(f"Library receipts {len(ready)}/{len(selected)}. Cells {sum(s['n_cells'] for s in summaries):,}.")
        print("Required parent contrasts {:,}. Remaining {:,}. Prior recovery {:,}. Stored supplements {:,}. "
              "Authorized returns {:,}. Low-information contrasts {:,}.".format(*(total('parent_recovery',k) for k in
              ('required_contrasts','remaining_contrasts','PRIOR_RECOVERY','SAVED_SUPPLEMENT',
               'AUTHORIZED_RECOVERY','completed_low_information_contrasts'))))
        print("Parent checks across {:,} cells. Incomplete {:,}. Complete with low information {:,}.".format(
              *(total('parent_recovery',k) for k in ('required_cells','incomplete_cells','complete_low_information_cells'))))
        print("MT targets {:,}. Missing MT {:,}. Absent nominations {:,}. Missing or invalid NN inputs {:,}. Numeric NN scores {:,}.".format(
              *(total('input_coverage',k) for k in ('mt_targets','MT','NOMINATION','NN','numeric_nn_scores'))))
        print("Planned parent contrasts {:,}.".format(total('parent_recovery','planned_contrasts')))
        if all(s.get('rule_counts') for s in summaries):
            from identity_initial_rules import RULE_NUMBERS
            print("Cells by rule " + "  ".join(f"#{rule} {total('rule_counts',rule):,}" for rule in RULE_NUMBERS))
        print("No production releases. See parent_plan.tsv.gz, input_issues.tsv.gz and review_flags.tsv.gz.")
    return 0 if all(r["state"] == "COMPLETE" for r in rows) else 1


def harvest(config, definitions, owners, order, destination):
    rows, errors = status_rows(config, definitions, owners, order)
    root = Path(config["output_root"])
    destination = Path(destination or root / "CellBouncer_Identity_Sessions_harvest.zip").absolute()
    destination.parent.mkdir(parents=True, exist_ok=True)
    budget, limit = 20 * 1024 * 1024, 2 * 1024 * 1024
    files, inventory = [], []
    selected_keys = {(r["stage"], r["unit"]) for r in rows}
    for row in rows:
        folder = Path(row["output"])
        if not folder.is_dir():
            continue
        for path in sorted(folder.rglob("*")):
            if not path.is_file():
                continue
            size = path.stat().st_size
            include = (row["stage"] != "prepare" or path.name == "summary.json") and size <= limit and size <= budget
            inventory.append((str(path), size, "included" if include else "shared_path"))
            if include:
                files.append((path, "outputs/" + str(path.relative_to(root))))
                budget -= size
    for receipt, record in journals(config):
        if not any((record["stage"], u) in selected_keys for u in record["units"]):
            continue
        for path in sorted(receipt.parent.iterdir()):
            if not path.is_file():
                continue
            size = path.stat().st_size
            if size <= limit and size <= budget:
                files.append((path, "logs/" + receipt.parent.name + "/" + path.name))
                budget -= size
            else:
                inventory.append((str(path), size, "shared_path"))
    # Include exactly the runner and configured adapters, not the source archive.
    code_files = [(Path(__file__).resolve(), "code/scripts/" + Path(__file__).name)]
    code_files.extend([
        (Path(__file__).resolve().with_name("run_parameters.py"), "code/scripts/run_parameters.py"),
        (parameter_file("legacy_workflow_defaults.json"), "code/Run_Parameters/legacy_workflow_defaults.json"),
    ])
    seen_modules = set()
    for name, (module, source) in owners.items():
        if name not in order or source in seen_modules:
            continue
        seen_modules.add(source)
        source = Path(source)
        builtin = Path(__file__).resolve().with_name("identity_session_tasks.py")
        prefix = "code/scripts" if source.resolve() == builtin else f"code/adapters/{len(seen_modules):02d}"
        code_files.append((source, prefix + "/" + source.name))
        for relative in getattr(module, "SOURCE_FILES", []):
            relative = Path(relative)
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError(f"Adapter SOURCE_FILES entry must be a relative file: {relative}")
            child = (source.parent / relative).resolve(strict=True)
            child.relative_to(source.parent.resolve())
            if not child.is_file():
                raise ValueError(f"Adapter SOURCE_FILES entry is not a file: {child}")
            code_files.append((child, prefix + "/" + relative.as_posix()))
    temporary = destination.with_name(destination.name + ".partial-" + uuid.uuid4().hex)
    complete = all(r["state"] == "COMPLETE" for r in rows)
    readiness_summary = readiness(rows) if any(r["stage"] == "reconciliation" for r in rows) else {}
    report = ["# CellBouncer session harvest", "", f"Created: {now()}", workflow(config),
              f"Operational coverage: {'complete' if complete else 'partial'}.",
              readiness_message(readiness_summary) if readiness_summary else "",
              "No production releases were changed.", "",
              "| Stage | Unit | State | Job |", "| --- | --- | --- | --- |"]
    report += [f"| {r['stage']} | {r['unit']} | {r['state']} | {r['job_id']} |" for r in rows]
    report += ["", "Inspect status.json for reasons and ARTIFACTS.tsv for bulk output paths.",
               "Durable checkpoints and work remain beside their task outputs on shared storage."]
    try:
        with zipfile.ZipFile(temporary, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.writestr("REPORT.md", "\n".join(report) + "\n")
            archive.writestr("status.json", json.dumps({"tasks": rows, "scheduler_warnings": errors,
                              "workflow": workflow(config), **readiness_summary}, indent=2) + "\n")
            # Include all worker counts even when the optional file budget runs out.
            ready = [r for r in rows if r["stage"] == "reconciliation" and r["state"] in {"COMPLETE","PARTIAL"}]
            if ready:
                summaries = [read_json(Path(r["output"]) / "summary.json") for r in ready]
                keys = ("unit", "n_cells", "rule_counts", "input_coverage", "parent_recovery",
                        "workflow", "rule_version", "evidence_ready", "n_final_calls", "release_ready",
                        "measurement_mode", "status", "runner_version")
                compact = [{k:s[k] for k in keys if k in s} for s in summaries]
                archive.writestr("reconciliation_summary.json", json.dumps(compact, indent=2) + "\n")
                if all(s.get("rule_counts") for s in summaries):
                    from identity_initial_rules import RULE_NUMBERS
                    counts = [(rule,sum(s["rule_counts"][rule] for s in summaries)) for rule in RULE_NUMBERS]
                    archive.writestr("rule_counts.tsv", "rule\tcells\n" + "".join(f"{k}\t{v}\n" for k,v in counts))
            archive.writestr("run_config.json", json.dumps(config, indent=2) + "\n")
            archive.writestr("ARTIFACTS.tsv", "path\tbytes\tdelivery\n" + "".join(f"{p}\t{s}\t{i}\n" for p, s, i in inventory))
            written = set()
            for path, name in code_files:
                if name not in written:
                    archive.write(path, name)
                    written.add(name)
            for path, name in files:
                archive.write(path, name)
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)
    print(destination)
    return 0


def resolve_config(args):
    supplied = read_json(args.config) if args.config else {}
    if args.config and not Path(args.config).is_file():
        raise ValueError(f"Configuration missing: {args.config}")
    root = Path(args.output_root or supplied.get("output_root", ROOT)).expanduser().absolute()
    stored = read_json(root / "_control/run.json")
    # An explicit worker configuration must not inherit a sibling's adapters or
    # scientific settings merely because they share one prepared-input root.
    config = {**(supplied if args.config else stored), "output_root": str(root)}
    for name in ("ledger", "identity_root", "analysis_root", "nn_root", "initial_mt_root", "corrected_mt_root",
                 "initial_atac_root", "parent_store", "prior_parent_recovery", "bin_dir", "mt_root"):

        value = getattr(args, name, None)
        if value:
            config[name] = str(Path(value).expanduser().absolute())
    if not config.get("ledger") and config.get("identity_root"):
        identity = Path(config["identity_root"])
        release = identity / "aggregate/.identity_releases/current/aggregate"
        places = [release] if release.is_dir() else [identity / "aggregate", identity]
        candidates=("identity_reconciliation_final_cells.tsv.gz","identity_assignments.tsv.gz")
        if args.stages==["reconciliation"] or (args.sessions or config.get("sessions"))==["02"]:
            candidates=candidates[::-1]
        for filename in candidates:
            found = {(place/filename).resolve() for place in places if (place/filename).is_file()}
            if found:
                break
        if len(found) != 1:
            raise ValueError("Use --ledger to select one complete ledger from this run")
        config["ledger"] = str(found.pop())
    if config.get("ledger"):
        config["ledger"] = str(Path(config["ledger"]).expanduser().resolve())
        try:
            Path(config["ledger"]).relative_to(root.resolve())
        except ValueError:
            pass
        else:
            raise ValueError("Source ledger must be outside the output root")
    config["libraries"] = library_numbers(args.libraries or config.get("libraries", list(range(1, 41))))
    config["sessions"] = args.sessions or config.get("sessions", ["01", "02", "03"])
    initial = "reconciliation" in (args.stages or ()) if args.stages else "02" in config["sessions"]
    if initial:
        if not config.get("ledger"):
            raise ValueError("Provide --ledger or --identity-root for initial rules")
        ledger = Path(config["ledger"])
        generation = ledger.parent.parent
        source = (generation.parent.parent.parent if generation.parent.name==".identity_releases"
                  else generation if ledger.parent.name=="aggregate" else ledger.parent)
        config.setdefault("identity_root", str(source))
        for ancestor in ledger.parents:
            if ancestor.name=="aggregate_library_analysis":
                config.setdefault("analysis_root",str(ancestor.parent))
                break
        config.setdefault("bin_dir",str(Path(__file__).resolve().parent))
        if not config.get("parent_store"):
            store = (root.parent / "parent_evidence" / generation.name
                     if generation.parent.name==".identity_releases" else root / "parent_evidence")
            config["parent_store"]=str(store.resolve())
        for field in ("identity_root","analysis_root","parent_store","initial_mt_root","corrected_mt_root","mt_root","initial_atac_root",
                      "initial_parent_root","nn_root","prior_parent_recovery","bin_dir"):
            if config.get(field):
                config[field]=str(Path(config[field]).expanduser().resolve())
        if stored.get("initial_evidence") and stored.get("corrected_mt_root") != config.get("corrected_mt_root"):
            raise ValueError("corrected_mt_root differs. Select a separate output root and reuse --parent-store")
        if args.command=="launch":
            # Permission is per launch. It cannot be inherited from an old run or a JSON path.
            allowed=args.measure_required
            if allowed and args.initial_rules:
                raise ValueError("Saved-only replay cannot authorize measurements")
            if allowed and not args.output_root and not supplied.get("output_root"):
                raise ValueError("Select a separate recovery --output-root")
            if args.initial_rules and not args.output_root and not supplied.get("output_root"):
                raise ValueError("Select an explicit saved replay --output-root")
            config.update(initial_evidence=True, measure_required=allowed, new_measurements_enabled=allowed,
                          fill_missing=allowed, run_mode="parent_recovery" if allowed else "replay_only")
            if args.refresh_decisions or not config.get("decision_pass"):
                config["decision_pass"]=uuid.uuid4().hex
            if stored and stored.get("initial_evidence"):
                for key in ("measure_required","parent_store","prior_parent_recovery","initial_parent_root",
                            "initial_mt_root","mt_root","initial_atac_root","identity_root","analysis_root",
                            "native_score_paths","targeted_score_paths","identity_policy","nn_root","bin_dir"):
                    if stored.get(key)!=config.get(key):
                        raise ValueError(f"{key} differs. Select a separate output root and reuse --parent-store")
            for field in ("identity_root","prior_parent_recovery","initial_parent_root","initial_mt_root","corrected_mt_root",
                          "mt_root","initial_atac_root","nn_root","bin_dir"):
                if not config.get(field):
                    continue
                saved=Path(config[field])
                for place in (root.resolve(),Path(config["parent_store"])):
                    if place.is_relative_to(saved) or saved.is_relative_to(place):
                        raise ValueError(f"Output and parent evidence must be separate from {field}")
            if config.get("prior_parent_recovery") and not Path(config["prior_parent_recovery"]).is_dir():
                raise ValueError("The selected prior recovery directory is absent")
            if config.get("corrected_mt_root") and not Path(config["corrected_mt_root"]).is_dir():
                raise ValueError("The selected corrected MT directory is absent")
            if not ledger.is_file():
                raise ValueError("Selected ledger is absent")
            print("Required-parent recovery enabled." if allowed else "Saved evidence only. No measurements enabled.")
            print("Parent store",config["parent_store"])
    elif getattr(args,"measure_required",False):
        raise ValueError("--measure-required requires the reconciliation stage")
    config["adapter_paths"] = [str(Path(__file__).with_name("identity_session_tasks.py").resolve())]
    config["adapter_paths"] += [str(Path(p).resolve()) for p in (args.adapter or config.get("extra_adapters", []))]
    config["extra_adapters"] = config["adapter_paths"][1:]
    config["prepare_dir"] = str(root / "shared/prepare/cohort")
    overrides = {key: getattr(args, key) for key in ("cpus", "mem", "partition", "time", "nodelist", "max_concurrent")
                 if getattr(args, key) is not None}
    config["resource_overrides"] = overrides
    config.pop("_dependency_tasks", None)
    if stored and stored.get("ledger") != config.get("ledger"):
        raise ValueError("Different source ledger selected for an existing output root; choose a new output root")
    return config


def parser():
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument("--version", action="version", version=VERSION)
    commands = result.add_subparsers(dest="command", required=True)
    for name in ("launch", "status", "harvest"):
        sub = commands.add_parser(name)
        sub.add_argument("--config", type=Path)
        sub.add_argument("--output-root", type=Path)
        sub.add_argument("--ledger", type=Path)
        sub.add_argument("--identity-root", type=Path)
        sub.add_argument("--analysis-root", type=Path)
        sub.add_argument("--nn-root", type=Path)
        sub.add_argument("--prior-parent-recovery", type=Path, help="Optional completed recovery directory")
        sub.add_argument("--parent-store", type=Path, help="Shared, source-specific supplemental parent evidence")
        sub.add_argument("--initial-mt-root", type=Path, help="Optional prior exact MT check tables")
        sub.add_argument("--corrected-mt-root", type=Path, help="Optional validated ambient-corrected MT challenger results")
        sub.add_argument("--mt-root", type=Path, help="Native MT evidence directory")
        sub.add_argument("--initial-atac-root", type=Path)
        sub.add_argument("--bin-dir", type=Path)
        if name=="launch":
            sub.add_argument("--measure-required", action="store_true",
                             help="Authorize only absent parent contrasts in compute workers")
            sub.add_argument("--refresh-decisions", action="store_true", help="Reapply rules, retaining saved evidence")
            sub.add_argument("--initial-rules", action="store_true", help=argparse.SUPPRESS)
            sub.add_argument("--submit", action="store_true", help=argparse.SUPPRESS)
        sub.add_argument("--libraries", nargs="+")
        sub.add_argument("--sessions", nargs="+", choices=("01", "02", "03"))
        sub.add_argument("--stages", nargs="+", help="explicit stages, including their real prerequisites")
        sub.add_argument("--adapter", action="append", help="private Python stage module for later rounds")
        sub.add_argument("--cpus", type=int)
        sub.add_argument("--mem")
        sub.add_argument("--partition")
        sub.add_argument("--time")
        sub.add_argument("--nodelist")
        sub.add_argument("--max-concurrent", type=int)
        if name == "harvest":
            sub.add_argument("--destination", type=Path)
    internal = commands.add_parser("_worker", help="internal scheduler entry point")
    internal.add_argument("--job", type=Path, required=True)
    internal.add_argument("--unit", type=int, required=True)
    commands.add_parser("replay", help="reapply current rules using saved evidence; see replay --help")
    return result


def __getattr__(name):
    # These two names occur in already-generated production python -c jobs.
    # Newly generated jobs import the renamed module directly. Keep the main
    # runner import lightweight and do not alias either module over the other.
    if name in {"selected_ambient_outputs_current", "_ambient_figures"}:
        return getattr(importlib.import_module("orchestrate_tetraploid_swap"), name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1]==["replay"] and "--initial-rules" in argv:
        if "--help" in argv or "-h" in argv:
            print("Saved-only initial rules. Use --submit to schedule workers. Measurement options are disabled.")
        if "--measure-required" in argv or "--sessions" in argv or "--stages" in argv:
            print("Initial replay is saved-only and selects reconciliation automatically",file=sys.stderr)
            return 1
        argv=["launch",*argv[1:],"--sessions","02"]
    elif argv[:1] == ["replay"] or "--replay-only" in argv:
        print("Workflow: legacy full-pipeline replay. Use replay --initial-rules for simplified identity rules.",
              file=sys.stderr)
        if "--help" in argv or "-h" in argv:
            print("For initial no-swap rules, use replay --initial-rules --submit --help. "
                  "The following options apply to the original full-pipeline replay.")
        from identity_replay_only import main as replay_main
        try:
            replay_main(argv[1:] if argv[:1] == ["replay"] else argv)
            return 0
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1
    if argv and argv[0].startswith("-") and argv[0] not in {"-h", "--help", "--version"}:
        # Existing Slurm scripts may still call this path with the previous
        # flag-style CLI. New subcommands always stay with the new runner.
        previous = Path(__file__).resolve().with_name("orchestrate_tetraploid_swap.py")
        if not previous.is_file():
            print(f"ERROR: Previous workflow entry point missing: {previous}", file=sys.stderr)
            return 1
        os.execv(sys.executable, [sys.executable, "-B", "-u", str(previous), *argv])
    args = parser().parse_args(argv)
    try:
        if args.command == "_worker":
            return worker(args.job, args.unit)
        config = resolve_config(args)
        definitions, owners = load_adapters(config["adapter_paths"])
        order = selected_stages(definitions, config["sessions"], args.stages)
        if "reconciliation" in order and config.get("initial_evidence"):
            verify_initial_code(owners)
        print("Workflow:", workflow(config))
        print(f"Output: {config['output_root']}\nLedger: {config.get('ledger', 'not required by selected stages')}\n"
              f"Stages: {', '.join(order)}\nLibraries: {','.join(map(str, config['libraries']))}", flush=True)
        if args.command == "launch":
            if args.initial_rules and not args.submit:
                print("Preview only. Add --submit to schedule the saved-only replay.")
                return 0
            return launch(config, definitions, owners, order)
        if args.command == "status":
            return show_status(config, definitions, owners, order)
        return harvest(config, definitions, owners, order, args.destination)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        if args.command == "_worker":
            traceback.print_exc()
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
