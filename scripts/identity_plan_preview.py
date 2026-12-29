"""A final-evidence task graph. The records printed to the operator drive Slurm submission."""
from dataclasses import dataclass, field
import subprocess
import sys


@dataclass
class Job:
    id: str
    name: str
    libraries: tuple
    arms: tuple
    array: tuple
    parents: dict
    per_task: dict
    build: object
    optional: bool
    deferred: dict | None
    details: dict
    programs: tuple

    def dependencies(self, resolve):
        return ",".join(kind + ":" + ":".join(resolve(p) for p in values)
                        for kind, values in self.parents.items() if values)

    def describe(self):
        record = dict(id=self.id, name=self.name, libraries=list(self.libraries),
                      arms=list(self.arms), array=list(self.array), tasks=len(self.array) or 1,
                      dependency=self.dependencies(str), optional=self.optional)
        if self.per_task:
            record["per_task_afterok"] = self.per_task
        if self.deferred:
            record["deferred_children"] = self.deferred
        if self.details:
            record["details"] = self.details
        return record


@dataclass
class JobPlan:
    jobs: list = field(default_factory=list)
    warnings: list = field(default_factory=list)

    def add(self, name, *, libraries=(), arms=(), array=(), afterok=(), afterany=(), aftercorr=(),
            element_afterok=None, build, optional=False, deferred=None, details=None, programs=()):
        job_id = f"P{len(self.jobs) + 1}"
        parents = {kind: tuple(dict.fromkeys(p for p in values if p))
                   for kind, values in (("afterok", afterok), ("afterany", afterany), ("aftercorr", aftercorr))}
        per_task = {int(i): tuple(parents) for i, parents in (element_afterok or {}).items() if parents}
        indices = tuple(array)
        if len(indices) != len(set(indices)) or not set(per_task).issubset(indices):
            raise ValueError(f"Invalid array membership for {name}")
        self.jobs.append(Job(job_id, name, tuple(libraries), tuple(arms), indices, parents,
                             per_task, build, optional, deferred, details or {}, tuple(programs)))
        return job_id

    def describe(self):
        jobs = [job.describe() for job in self.jobs]
        known = sum(row["tasks"] for row in jobs)
        result = dict(jobs=jobs)
        if self.warnings:
            result["warnings"] = self.warnings
        limits = [job.deferred for job in self.jobs if job.deferred]
        if limits:
            result.update(known_tasks=known, downstream_task_bounds=[
                known + sum(scope["minimum"] for scope in limits),
                known + sum(scope["maximum"] for scope in limits)])
        else:
            result["downstream_tasks"] = known
        return result

    def execute(self, core, *, submit=True, on_accepted=None, previously_accepted=None):
        """Materialize each declared script once, substituting its accepted parent IDs."""
        from identity_submission import active
        dispatch = active.get()
        accepted = dict(previously_accepted or {})

        def resolve(ref):
            if not ref or not str(ref).startswith("P"):
                return ref
            base, sep, index = ref.partition("_")
            job = accepted[base]
            if job is None:
                if submit:
                    raise RuntimeError(f"Parent {ref} was not accepted")
                return None
            return job + sep + index

        for job in self.jobs:
            if job.id in accepted:
                continue
            try:
                if dispatch:
                    dispatch.optional = job.optional
                deps = job.dependencies(resolve) if submit else ""
                script = job.build(resolve)
                actual = None
                if submit:
                    options = ["--job-name=" + job.name, "--kill-on-invalid-dep=yes"]
                    if job.array:
                        options.append("--array=" + ",".join(map(str, job.array)))
                    if deps:
                        options.append("--dependency=" + deps)
                    if job.per_task:
                        parents = {i: [resolve(ref) for ref in deps] for i, deps in job.per_task.items()}
                        actual = core.submit_job_array(script, parents, extra_args=tuple(options))
                    else:
                        actual = core.submit_job(script, extra_args=tuple(options))
                    print(f"  {job.name}: Slurm job {actual}", flush=True)
                    if on_accepted is not None:
                        on_accepted(job, actual, script)
                accepted[job.id] = actual
            except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as exc:
                if not job.optional:
                    raise
                accepted[job.id] = None
                print(f"WARNING: optional {job.name} was not submitted: {exc}", file=sys.stderr)
            finally:
                if dispatch:
                    dispatch.optional = False
        return accepted
