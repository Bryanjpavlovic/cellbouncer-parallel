"""Track and serialize final-evidence dispatches sharing one analysis namespace."""
from contextlib import contextmanager
from contextvars import ContextVar
from datetime import datetime, timezone
import fcntl
import getpass
import json
import os
import re
from pathlib import Path
import subprocess
import tempfile
import uuid

from identity_job_contracts import atomic, digest

active = ContextVar("identity_dispatch", default=None)


def submission_rejected(message):
    """Recognize definitive client/controller refusals while preserving uncertain transport failures."""
    return bool(re.search(
        r"Invalid (?:partition|account|job|feature|dependency|qos)|unrecognized option|invalid option"
        r"|sbatch: error: (?:Unable to open file|This does not look like a batch script|Batch script is empty)"
        r"|Job violates accounting/QOS policy|Requested node configuration is not available"
        r"|Requested time limit is invalid|QOSMaxSubmitJobPerUserLimit|AssocMaxSubmitJobLimit",
        message, re.IGNORECASE))


def record_child(root, parent, job, script, array=None):
    """One edge per accepted job, also usable by a second parent sharing a retry."""
    if parent:
        info = {"job": str(job), "script": Path(script).name}
        if array:
            info["array"] = array
        atomic(root / "descendants" / str(parent) / (str(job) + ".json"), info)


def _array_states(job):
    """Read user-owned array elements, including their individual hold reasons."""
    reply = subprocess.run(["squeue", "--noheader", "--array", "--user", getpass.getuser(),
                            "--format=%F|%T|%Q|%r"], check=True, capture_output=True, text=True)
    rows = (line.strip().split("|", 3) for line in reply.stdout.splitlines())
    return [(status, priority, reason) for member, status, priority, reason in rows if member == job]


def _record_acceptance(root, state, token, job):
    info = state["uncertain"].pop(token)
    job = str(job)
    state["jobs"].append(job)
    if not isinstance(info, dict):
        return
    if info.get("stage"):
        state.setdefault("stages", {})[info["stage"]] = [job, info["script"]]
    if info.get("optional"):
        state.setdefault("optional_jobs", []).append(job)
    if info.get("held_dependencies") is not None:
        state.setdefault("held_arrays", {})[job] = info["held_dependencies"]
    if info.get("deferred_key"):
        state["deferred"][info["deferred_key"]] = job
        if "timings" in info:  # Prior-format request recovered by scheduler comment.
            state.setdefault("deferred_tracking", {})[job] = {"timings": info["timings"], "script": info["script"]}
    record_child(root, info.get("parent"), job, info["script"], info.get("array"))


class Dispatch:
    def __init__(self, root, state):
        self.root = root
        self.path = root / "submissions.json"
        self.state = state
        self.directory = Path(tempfile.mkdtemp(prefix="dispatch_", dir=root))

    def request(self, script, options=(), held_dependencies=None):
        token = "identity-" + uuid.uuid4().hex
        self.state["uncertain"][token] = {
            "script": str(script), "parent": os.environ.get("SLURM_JOB_ID"),
            "optional": getattr(self, "optional", False), "deferred_key": getattr(self, "deferred_key", None),
            "array": next((arg.partition("=")[2] for arg in options if arg.startswith("--array=")), None),
            "time": datetime.now(timezone.utc).astimezone().strftime("%Y-%m-%dT%H:%M:%S")}
        if getattr(self, "stage", None):
            self.state["uncertain"][token]["stage"] = self.stage
        if held_dependencies is not None or self.state["uncertain"][token]["array"]:
            self.state["uncertain"][token]["held_dependencies"] = held_dependencies
        atomic(self.path, self.state)
        return token

    def finished(self):
        parent = os.environ.get("SLURM_JOB_ID")
        if parent:
            atomic(self.root / "descendants" / parent / "finished.json", {"planner":parent})

    def rejected(self, token):
        self.state["uncertain"].pop(token,None)
        atomic(self.path, self.state)

    def accepted(self, token, job):
        _record_acceptance(self.root, self.state, token, job)
        atomic(self.path, self.state)

    def finish_held_array(self, job, *, recovering=False):
        """Restore a held array from its recorded dependency map before permitting any task to run."""
        arrays = self.state["held_arrays"]
        dependencies = arrays[job]
        if dependencies is not None:
            for task, parents in dependencies.items():
                dependency = "afterok:" + ":".join(parents) if parents else ""
                subprocess.run(["scontrol", "update", f"JobId={job}_{task}",
                                "Dependency=" + dependency], check=True)
            # After this atomic write a retry may release, but must never edit
            # dependencies again: Slurm could have accepted the first release.
            arrays[job] = None
            atomic(self.path, self.state)
        try:
            subprocess.run(["scontrol", "release", job], check=True)
        except subprocess.CalledProcessError:
            if not recovering:
                raise
            # Already released arrays can be running, finished, or waiting
            # for ordinary dependencies. Preserve an actual user hold for retry.
            if any(status == "PENDING" and (priority == "0" or "Held" in reason)
                   for status, priority, reason in _array_states(job)):
                raise
        del arrays[job]
        atomic(self.path, self.state)

@contextmanager
def claim(root,*,wait_for_reports=True):
    root = Path(root) / "identity_evidence_dispatches"
    root.mkdir(parents=True, exist_ok=True)
    with (root / "dispatch.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        path = root / "submissions.json"
        state = json.loads(path.read_text()) if path.is_file() else {"jobs":[],"uncertain":{}}
        state.setdefault("deferred", {})
        own = os.environ.get("SLURM_JOB_ID")
        live = set()
        if state["jobs"] or state["uncertain"] or state["deferred"] or state.get("held_arrays"):
            reply = subprocess.run(["squeue","--noheader","--user",getpass.getuser(),"--format=%i|%k"],
                                   check=True, capture_output=True, text=True)
            by_comment = {}
            for line in reply.stdout.splitlines():
                job, sep, comment = line.strip().partition("|")
                if not sep:
                    raise RuntimeError("Cannot interpret squeue while reconciling prior identity submissions")
                base = job.partition("_")[0]
                live.add(base)
                by_comment[comment.strip()] = base
            unresolved = set(state["uncertain"]) - by_comment.keys()
            if unresolved:
                times = [state["uncertain"][key].get("time","1970-01-01") if isinstance(state["uncertain"][key],dict)
                         else "1970-01-01" for key in unresolved]
                try:
                    accounting=subprocess.run(["sacct","-X","-n","-P","-u",getpass.getuser(),
                        "-S",min(times),"--format=JobIDRaw,Comment"],check=False,capture_output=True,text=True)
                    lines=accounting.stdout.splitlines()
                except OSError:
                    lines=[]
                for line in lines:
                    job,_,comment=line.partition("|")
                    if comment.strip() in unresolved:
                        by_comment[comment.strip()]=job.split("_")[0]
            for token in list(state["uncertain"]):
                if token in by_comment:
                    job = by_comment[token]
                    info = state["uncertain"][token]
                    # Old report intents omitted the dependency map. Only retire a
                    # positively identified, entirely user-held abandoned array.
                    if (job in live and isinstance(info, dict) and info.get("optional") and info.get("array")
                            and "held_dependencies" not in info and info["script"].endswith("_contam_r.sbatch")):
                        rows = _array_states(job)
                        if rows and all(status == "PENDING" and reason == "JobHeldUser"
                                        for status, _, reason in rows):
                            subprocess.run(["scancel", "--state=PENDING", job], check=True)
                            live.discard(job)
                    _record_acceptance(root, state, token, job)
            mandatory_unknown=[item for item in state["uncertain"].values() if not isinstance(item,dict) or not item.get("optional")]
            if mandatory_unknown:
                atomic(path,state)
                raise RuntimeError(f"Slurm cannot confirm a previous submission. Check the recorded "
                                   f"request comments in scheduler accounting before retrying: {path}")
            if "deferred_tracking" in state:
                state["deferred_tracking"] = {job: old for job, old in state["deferred_tracking"].items()
                                              if job in live or job == own}
            state["deferred"] = {key:job for key,job in state["deferred"].items() if job in live and job != own}
            state["jobs"] = sorted((live.intersection(state["jobs"])) - set(state["deferred"].values()) - {own})
            state["optional_jobs"]=sorted(set(state.get("optional_jobs",[])) & live)
            atomic(path,state)
        dispatch = Dispatch(root,state)
        for job in list(state.get("held_arrays", {})):
            if job in live:
                dispatch.finish_held_array(job, recovering=True)
            else:
                del state["held_arrays"][job]
                atomic(path, state)
        dispatch.predecessors = [job for job in state["jobs"] if wait_for_reports or job not in state.get("optional_jobs",[])]
        dispatch.uncertain_reports = bool(state["uncertain"])
        token = active.set(dispatch)
        try:
            yield dispatch
        finally:
            active.reset(token)


def recovery_request_keys(libraries, args, parameter_path, profile):
    """Retain the old key while excluding retired benchmark options from new admissions."""
    options = {key: value for key, value in vars(args).items() if key not in
               {"_identity_mt_repairs", "_identity_mt_rebind", "_identity_chain_timing"}}
    legacy = digest([list(libraries), options, parameter_path, profile])
    current_options = {key: value for key, value in options.items()
                       if not key.startswith("benchmark_")}
    current_profile = dict(profile)
    current_profile["defaults"] = {key: value for key, value in profile["defaults"].items()
                                   if not key.startswith("benchmark_")}
    current = digest(["identity_recovery_v2", list(libraries), current_options,
                      parameter_path, current_profile])
    return legacy, current


@contextmanager
def recovery_admission(directory, request, mt_repairs, aggregate, *, request_v2=None):
    """Continue a partial three-stage launch using the IDs Slurm already accepted."""
    with claim(directory) as dispatch:
        stages = dispatch.state.get("stages", {})
        dispatch.completed = set()
        live = set(dispatch.predecessors)
        if not live and "IDENTITY_FINAL_EVIDENCE" in stages:
            # Initial and downstream jobs use separate journals. A retry owns
            # this same chain until all descendants of its planner have settled.
            from identity_chain_timing import _descendants
            planner = stages["IDENTITY_FINAL_EVIDENCE"][0]
            with claim(aggregate) as tail:
                members = {planner: {}}
                _descendants(tail.root, members, planner)
                live.update(members.keys() & (set(tail.predecessors) | set(tail.state["deferred"].values())))
                for token, info in tail.state["uncertain"].items():
                    if isinstance(info, dict) and info.get("parent") in members:
                        live.add(token)
        previous_request = dispatch.state.get("recovery_request")
        previous_v2 = dispatch.state.get("recovery_request_v2", {})
        same_request = previous_request == request or (
            request_v2 is not None and isinstance(previous_v2, dict)
            and previous_v2.get("legacy") == previous_request
            and previous_v2.get("key") == request_v2)
        if stages and not same_request:
            if live:
                raise RuntimeError("Another initial recovery with different options is active in this identity root. "
                                   "Retry after jobs " + ", ".join(sorted(live)) + " settle.")
            stages = {}
        if stages and dispatch.state.get("fully_admitted") and not live:
            # All initial jobs have left the queue. A later explicit recovery
            # is a fresh launch and can consume a changed dataset.
            stages = {}
        elif stages and not dispatch.state.get("fully_admitted"):
            ended = {job for job, _ in stages.values()} - live
            if ended:
                lines = subprocess.run(["sacct", "-X", "-nP", "-j", ",".join(sorted(ended)),
                                        "-o", "JobIDRaw,State"], capture_output=True, text=True, check=True).stdout
                statuses = {row[0]: row[1].split()[0] for line in lines.splitlines()
                            if len(row := line.rstrip("|").split("|")) == 2 and row[1].strip()}
                if not ended <= statuses.keys():
                    raise RuntimeError("Previous initial job(s) awaiting scheduler accounting: "
                                       + ", ".join(sorted(ended - statuses.keys())))
                terminal_failure = {"BOOT_FAIL", "CANCELLED", "DEADLINE", "FAILED", "NODE_FAIL",
                                    "OUT_OF_MEMORY", "PREEMPTED", "REVOKED", "SPECIAL_EXIT", "TIMEOUT"}
                pending = [job for job in ended if statuses[job] not in terminal_failure | {"COMPLETED"}]
                if pending:
                    raise RuntimeError("Previous initial jobs have unresolved scheduler state: " + ", ".join(pending))
                if any(statuses[job] in terminal_failure for job in ended):
                    if live:
                        raise RuntimeError("Previous initial job failed; retry after active dependent jobs settle: "
                                           + ", ".join(sorted(live)))
                    stages = {}
                else:
                    dispatch.completed = ended
        new_repairs = [n for n in mt_repairs if f"MT_IDENTITY_SCORE_lib{n}" not in stages]
        if "IDENTITY_RECONCILE" in stages and new_repairs:
            if live:
                raise RuntimeError("Required MT inputs changed after initial reconciliation was submitted. "
                                   "Retry after jobs " + ", ".join(sorted(live)) + " settle.")
            stages = {}
        # Keep the original request for already accepted jobs and older workers.
        # Bind the new key to it: an old worker updating only recovery_request
        # must not leave a stale v2 key authorizing a different admission.
        saved_request = previous_request if stages else request
        dispatch.state.update(stages=stages, recovery_request=saved_request, fully_admitted=False)
        if request_v2 is not None:
            dispatch.state["recovery_request_v2"] = {"legacy": saved_request, "key": request_v2}
        else:
            dispatch.state.pop("recovery_request_v2", None)
        atomic(dispatch.path, dispatch.state)
        yield dispatch
        dispatch.state["fully_admitted"] = True
        atomic(dispatch.path, dispatch.state)


def record_refresh_jobs(root,jobs):
    root=Path(root)
    path=root/"downstream_jobs.json"
    with (root/"downstream_jobs.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        prior=json.loads(path.read_text())["jobs"] if path.is_file() else []
        atomic(path,{"jobs":list(dict.fromkeys([*prior,*map(str,jobs)]))})


@contextmanager
def continue_dispatch(root, group):
    """Append children of a running, dependency-bound planner to its parent journal."""
    root=Path(root)/"identity_evidence_dispatches"
    directory=Path(group)
    if directory.parent!=root or not directory.is_dir():
        raise ValueError("Invalid final-evidence dispatch continuation")
    with (root/"dispatch.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        state=json.loads((root/"submissions.json").read_text())
        dispatch=Dispatch(root,state)
        token=active.set(dispatch)
        try:
            yield dispatch
        finally:
            active.reset(token)
