"""Account for every batch submission in an identity recovery, including the planner's children."""
import json
import os
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path


from evidence_files import atomic_json


def save(directory, name, value):
    atomic_json(Path(directory)/(name + ".json"), value, create_mode=0o666)


def accepted(directory, job, script):
    # The recovery prologue submits ordinary single jobs. Descendant array
    # indices are recorded directly at submission by the structured planner.
    save(directory, str(job), {"job":str(job), "script":Path(script).name})


def attach_legacy_status(directories, journal, script):
    """Attach a queued old-format payload to its existing status directory once."""
    job = os.environ.get("SLURM_JOB_ID")
    paths = [directories] if isinstance(directories, str) else directories or ()
    for directory in paths:
        path = Path(directory)
        if job and (path / (path.name + ".json")).is_file() and not (path / "journal.json").exists():
            save(path, "continuation_" + job, {"journal":str(journal), "job":job, "script":script})


def _descendants(journal, jobs, first_planner):
    finished = True
    seen = set()
    pending = [str(first_planner)]
    while pending:
        job = pending.pop()
        if job in seen:
            continue
        seen.add(job)
        directory = journal / "descendants" / job
        # Planner completion is published only after its child IDs have been recorded.
        if not (directory / "finished.json").is_file():
            finished = False
        for path in directory.glob("*.json"):
            if path.stem.isdecimal():
                record = json.loads(path.read_text())
                jobs[path.stem] = record
                if record["script"] in {"identity_final_evidence.sbatch", "identity_final_evidence_only.sbatch",
                                       "identity_tail_planner.sbatch","identity_donor_inventory.sbatch"}:
                    pending.append(path.stem)
    state = journal / "submissions.json"
    if state.is_file():
        unknown = json.loads(state.read_text()).get("uncertain", {}).values()
        finished &= not any(isinstance(row, dict) and row.get("parent") in seen for row in unknown)
    return finished


def _expected_tasks(job, array):
    tasks = set()
    for item in array.split("%", 1)[0].split(","):
        match = re.fullmatch(r"(\d+)(?:-(\d+)(?::(\d+))?)?", item)
        if not match:
            return None
        first, last, step = match.groups()
        first, last, step = int(first), int(last or first), int(step or 1)
        if last < first or step < 1:
            return None
        tasks.update(f"{job}_{n}" for n in range(first, last + 1, step))
    return tasks


def _timestamp(value):
    if value in {"", "Unknown", "None", "N/A"}:
        return None
    return datetime.fromisoformat(value).replace(tzinfo=timezone.utc)


def report(directory, records=None):
    directory = Path(directory)
    jobs = {p.stem: json.loads(p.read_text()) for p in directory.glob("*.json") if p.stem.isdecimal()}
    first = directory.name
    if first not in jobs:
        raise ValueError(f"No tracked identity recovery in {directory}")
    submitted = directory / "submitted.json"
    stages = json.loads(submitted.read_text()) if submitted.is_file() else {}
    journal = directory / "journal.json"
    if journal.is_file() and stages.get("IDENTITY_FINAL_EVIDENCE"):
        sealed = _descendants(Path(json.loads(journal.read_text())), jobs, stages["IDENTITY_FINAL_EVIDENCE"])
    else:
        # Read historical status directories created before parent/job edges.
        sealed = submitted.is_file() and (directory / "dispatched.json").is_file()
        bridges = [json.loads(path.read_text()) for path in directory.glob("continuation_*.json")]
        if bridges:
            sealed = submitted.is_file()
            for bridge in bridges:
                job = bridge["job"]
                jobs[job] = {"job": job, "script": bridge["script"]}
                sealed &= _descendants(Path(bridge["journal"]), jobs, job)
        pending_tail = directory / "tail_pending.json"
        if pending_tail.is_file() and not (directory / "tail_dispatched.json").is_file():
            sealed &= json.loads(pending_tail.read_text())["planner"] in {b["job"] for b in bridges}
    if records is None:
        records = subprocess.run(
            ["sacct", "-X", "--array", "-nP", "-j", ",".join(sorted(jobs)),
             "-o", "JobID%50,State%50,Submit,Start,End,Elapsed"],
            capture_output=True, text=True, check=True,
            env={**os.environ, "TZ": "UTC", "SLURM_TIME_FORMAT": "standard"}).stdout
    by_job = {job: [] for job in jobs}
    observed_tasks = {job: set() for job in jobs}
    now = datetime.now(timezone.utc)
    for line in records.splitlines():
        task, state, submit, start, end, elapsed = line.rstrip("|").split("|")
        job = task.partition("_")[0]
        if job in jobs and state.strip():
            observed_tasks[job].add(task)
            by_job[job].append((state.split()[0], _timestamp(submit), _timestamp(start), _timestamp(end), elapsed))
    print("Job ID    Stage / script                                      Scheduler states")
    all_rows = []
    coverage_ok = True
    for job in sorted(jobs, key=int):
        rows = by_job[job]
        all_rows.extend(rows)
        states = sorted({r[0] for r in rows})
        if "array" in jobs[job]:
            expected = _expected_tasks(job, jobs[job]["array"])
            if expected is None or not expected.issubset(observed_tasks[job]):
                coverage_ok = False
                states.append("ARRAY ACCOUNTING INCOMPLETE")
        print(f"{job:9} {jobs[job]['script']:51} {','.join(states) or 'AWAITING ACCOUNTING'}")
    started = by_job[first][0] if by_job[first] else None
    if stages:
        originals = [by_job.get(str(stages.get(stage)), [])
                     for stage in ("IDENTITY_RECONCILE", "IDENTITY_VALIDATE", "IDENTITY_FINAL_EVIDENCE")]
        if all(len(rows) == 1 and rows[0][0] == "COMPLETED" for rows in originals):
            submit, start, end = originals[0][0][1], originals[0][0][2], originals[-1][0][3]
            if start and end:
                seconds = (end - start).total_seconds()
                print(f"Reconcile, validate and planner: {seconds:.0f}s from first start.")
                if all(row[0][2] and row[0][3] for row in originals):
                    durations = [(row[0][3] - row[0][2]).total_seconds() for row in originals]
                    active_seconds = sum(durations)
                    print(f"Job execution: reconcile {durations[0]:.0f}s, validation {durations[1]:.0f}s, "
                          f"planner {durations[2]:.0f}s. Combined {active_seconds:.0f}s. "
                          f"600-second target {'MET' if active_seconds <= 600 else 'MISSED'}.")
                    print(f"Between-stage wait: {seconds - active_seconds:.0f}s.")
                if submit:
                    print(f"Initial queue wait: {(start-submit).total_seconds():.0f}s.")
    complete = coverage_ok and sealed and all(by_job.values()) and all(r[0] == "COMPLETED" and r[3] for r in all_rows)
    if complete and all(r[1] and r[2] for r in all_rows):
        end = max(r[3] for r in all_rows)
        from_submit = (end - min(r[1] for r in all_rows)).total_seconds()
        from_start = (end - min(r[2] for r in all_rows)).total_seconds()
        print(f"Complete: submission to last output {from_submit:.0f}s; first start to last output {from_start:.0f}s.")
    else:
        state = "dispatch complete" if sealed else "planner dispatch unconfirmed"
        print(f"Complete results unconfirmed ({state}).")
        if started and started[2]:
            print(f"First stage started {(now-started[2]).total_seconds():.0f}s ago.")
