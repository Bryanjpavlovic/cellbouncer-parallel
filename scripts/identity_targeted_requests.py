"""Inventory and schedule only missing, independently nominated per-assay donor contrasts."""
import csv
import fcntl
import os
import gzip
import io
import json
import shlex
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

from evidence_files import atomic_json, raw_digest
from identity_direct_comparison import dosage_pair
from identity_reconciliation_common import capture_barcode_key
from identity_replay_context import active as replay_active

SCOPE = "nominations"
LEGACY_VERSION = "nominated_assay_contrasts_v1"
VERSION = "nominated_assay_contrasts_v2"
FIELDS = ("library", "barcode", "reference", "rival", "origin")
PLANNER = "identity_donor_inventory"


def _base(root, pin, scope, version=VERSION):
    if scope != SCOPE or len(pin) != 64 or any(c not in "0123456789abcdef" for c in pin):
        raise ValueError("Invalid nomination inventory scope or source receipt")
    base = Path(root).absolute() / "targeted_donor_comparisons" / pin / scope
    if version == LEGACY_VERSION:
        return base
    if version != VERSION:
        raise ValueError(f"Unknown donor nomination inventory version: {version}")
    return base / version


def _source(generation, pin):
    path = Path(generation) / "aggregate/identity_release_receipt.json"
    if raw_digest(path) != pin:
        raise ValueError(f"Published generation changed since planning: {path}")
    return json.loads(path.read_bytes())


def load_plan(root, pin, scope, version=VERSION):
    path = _base(root, pin, scope, version) / "plan.json"
    plan = json.loads(path.read_bytes())
    if (plan["version"], plan["source_sha256"], plan["scope"]) != (version, pin, scope):
        raise ValueError(f"Nomination inventory differs from requested release: {path}")
    source = _source(plan["generation"], pin)["source"]
    assays = ["rna", "atac"] if source["mode"] == "rna-atac" else ["rna"]
    if (plan["cohort"] != source["libraries"] or plan["assays"] != assays
            or set(plan["libraries"]) != {str(n) for n in plan["cohort"]}
            or plan["library_inventory_sha256"].keys() != plan["libraries"].keys()):
        raise ValueError(f"Nomination inventory scope differs from the published release: {path}")
    for items in plan["libraries"].values():
        if set(items) != set(assays) or any(
                not 0 <= row["cells"] <= row["pairs"] or bool(row.get("sha256")) != bool(row["pairs"])
                for row in items.values()):
            raise ValueError(f"Nomination inventory has incomplete per-assay coverage: {path}")
    return plan


def _requests(root, plan, library):
    n = int(str(library).removeprefix("lib"))
    if n not in plan["cohort"]:
        raise ValueError(f"Library {n} is outside the nomination inventory")
    base = _base(root, plan["source_sha256"], plan["scope"], plan["version"])
    # Empty inventories are also scientific results. Require their original
    # per-capture record before trusting a zero task count.
    marker = base / "requests" / f"lib{n}" / "inventory.json"
    if raw_digest(marker) != plan["library_inventory_sha256"][str(n)]:
        raise ValueError(f"Per-capture nomination inventory changed: {marker}")
    record = json.loads(marker.read_bytes())
    if ((record["library"], record["source_sha256"], record["version"], record["assays"]) !=
            (n, plan["source_sha256"], plan["version"], plan["libraries"][str(n)])):
        raise ValueError(f"Summary disagrees with the original nomination inventory: {marker}")
    return {
        assay: {**item, "scope": SCOPE, "library": n, "assay": assay, "generation": plan["generation"],
                "receipt_sha256": plan["source_sha256"], "directory": str(base / "results" / f"lib{n}" / assay),
                "path": str(base / "requests" / f"lib{n}" / (assay + ".tsv.gz"))}
        for assay, item in plan["libraries"][str(n)].items() if item["pairs"]
    }


def library_requests(root, pin, scope, library):
    requests = _requests(root, load_plan(root, pin, scope), library)
    for request in requests.values():
        if raw_digest(request["path"]) != request["sha256"]:
            raise ValueError(f"Nomination request changed after publication: {request['path']}")
    return requests


def library_request(root, pin, scope, library, assay):
    if assay not in {"rna", "atac"}:
        raise ValueError(f"Unrecognized donor assay: {assay}")
    return library_requests(root, pin, scope, library).get(assay)


def targeted_release_files(root, pin, scope):
    from identity_targeted_donor_scores import completed_targeted_scores
    plan = load_plan(root, pin, scope)
    path = _base(root, pin, scope) / "plan.json"
    result = {str(path): raw_digest(path)}
    for n in plan["cohort"]:
        for request in _requests(root, plan, n).values():
            if raw_digest(request["path"]) != request["sha256"] or not completed_targeted_scores(request, verify=True):
                raise ValueError(f"Missing or stale nominated donor comparison: lib{n}/{request['assay']}")
            receipt = Path(request["directory"]) / "targeted_scores.json"
            result[request["path"]] = request["sha256"]
            result[str(receipt)] = raw_digest(receipt)
    return result


def published_layers(root, source):
    """Read immutable inventory pointers recorded in this release, including v1."""
    scope = source.get("donor_repair_scope")
    if not scope:
        return []
    pin = source["donor_repair_source"]
    layers = source.get("donor_repair_layers", [[pin, LEGACY_VERSION]])
    if not layers or layers[-1][0] != pin or len(set(map(tuple, layers))) != len(layers):
        raise ValueError("Invalid published donor measurement layers")
    for key, version in layers:
        path = str(_base(root, key, scope, version) / "plan.json")
        if path not in source["donor_repair_files"] or not source["files"].get(path):
            raise ValueError(f"Published donor inventory is missing its authenticated plan: {path}")
    return layers


def current_inventory(source):
    layers = source.get("donor_repair_layers") or []
    return source.get("donor_repair_scope") == SCOPE and bool(layers) and layers[-1][1] == VERSION


def published_inventory_generation(root, source):
    """Resolve the immutable release whose nominees and incumbent defined this inventory."""
    pin, version = published_layers(root, source)[-1]
    path = _base(root, pin, SCOPE, version) / "plan.json"
    if raw_digest(path) != source["files"][str(path)]:
        raise ValueError(f"Published donor inventory changed: {path}")
    plan = load_plan(root, pin, SCOPE, version)
    generation = Path(plan["generation"]).resolve(strict=True)
    return generation, _source(generation, pin)


def inherited_requests(root, seal, library, *, consuming_inventory=False):
    """Authenticate nomination plans and score receipts against the published release."""
    if replay_active():
        from identity_replay_comparisons import saved_requests
        return saved_requests(root, seal, library)
    source = seal["source"]
    layers = published_layers(root, source)
    if not layers:
        return []
    signed = source["files"]
    members = set(source["donor_repair_files"])
    def verify(path):
        if str(path) not in members or raw_digest(path) != signed.get(str(path)):
            raise ValueError(f"Published donor measurement input changed: {path}")
    result = []
    for pin, version in layers:
        path = _base(root, pin, SCOPE, version) / "plan.json"
        verify(path)
        plan = load_plan(root, pin, SCOPE, version)
        if plan["cohort"] != source["libraries"]:
            raise ValueError(f"Published donor inventory has different libraries: {path}")
        for request in _requests(root, plan, library).values():
            if signed.get(request["path"]) != request["sha256"]:
                raise ValueError(f"Published donor request differs from its inventory: {request['path']}")
            verify(request["path"])
            receipt = Path(request["directory"]) / "targeted_scores.json"
            verify(receipt)
            # Only earlier inventories may carry pairs outside the graph being
            # consumed. Rows from the selected inventory must match its nominees.
            older = (pin, version) != tuple(layers[-1])
            result.append(dict(request, inherited=older or not consuming_inventory))
    return result


def _one_inventory(task):
    from final_identity_assessment import discover_library_comparisons
    root, pin, generation, number = task
    seal = _source(generation, pin)
    root, generation = Path(root), Path(generation)
    lib = f"lib{number}"
    dest = _base(root, pin, SCOPE) / "requests" / lib
    marker = dest / "inventory.json"
    assays = ("rna", "atac") if seal["source"]["mode"] == "rna-atac" else ("rna",)
    if marker.is_file():
        prior = json.loads(marker.read_bytes())
        if ((prior["source_sha256"], prior["version"], prior["library"]) != (pin, VERSION, number)
                or set(prior["assays"]) != set(assays)):
            raise ValueError(f"Stale nomination inventory: {marker}")
        for assay, item in prior["assays"].items():
            if item["pairs"] and raw_digest(dest / (assay + ".tsv.gz")) != item["sha256"]:
                raise ValueError(f"Changed nominated {assay} request file for {lib}")
        print(f"{lib}: reusing completed nomination inventory", flush=True)
        return number, prior["assays"]

    pairs = {assay: {} for assay in assays}

    def request_pair(assay, barcode, reference, rival, origin):
        key = capture_barcode_key(barcode, lib)
        if key[1] is None or assay not in pairs or not origin:
            raise ValueError(f"Invalid {assay} nomination at {lib}/{barcode}: {origin}")
        bound = (key, dosage_pair(reference, rival))
        record = pairs[assay].setdefault(bound, (barcode, reference, rival, set()))
        if record[0] != barcode:
            raise ValueError(f"Multiple barcode spellings in a nominated comparison: {lib}/{barcode}")
        record[3].add(origin)

    print(f"{lib}: checking recorded RNA/ATAC nominations against signed per-assay evidence", flush=True)
    discover_library_comparisons(root, generation, seal, lib, request_pair, inherited_requests(root, seal, lib))
    stats = {}
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=f".{lib}-", dir=dest.parent) as temp:
        work = Path(temp)
        for assay, records in pairs.items():
            item = {"pairs":len(records), "cells":len({key for key, _ in records})}
            if records:
                path = work / (assay + ".tsv.gz")
                with path.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=1, mtime=0) as zipped, io.TextIOWrapper(zipped, newline="") as out:
                    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
                    writer.writerow(FIELDS)
                    for barcode, ref, rival, origins in sorted(records.values()):
                        writer.writerow((lib, barcode, ref, rival, "|".join(sorted(origins))))
                item["sha256"] = raw_digest(path)
            stats[assay] = item
        atomic_json(work / "inventory.json", {"version": VERSION, "source_sha256": pin,
                                               "library": number, "assays": stats})
        work.rename(dest)
    print(f"{lib}: missing nominated comparisons: " +
          ", ".join(f"{assay} {v['pairs']:,} across {v['cells']:,} cells" for assay, v in stats.items()), flush=True)
    return number, stats


def compute_inventory(root, generation, pin, workers):
    base = _base(root, pin, SCOPE)
    base.mkdir(parents=True, exist_ok=True)
    with (base / "inventory.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (base / "plan.json").is_file():
            return load_plan(root, pin, SCOPE)
        return _compute_inventory(root, generation, pin, workers, base)


def _compute_inventory(root, generation, pin, workers, base):
    source = _source(generation, pin)["source"]
    cohort = source["libraries"]
    tasks = [(root, pin, generation, n) for n in cohort]
    with ProcessPoolExecutor(max_workers=min(workers, len(cohort))) as pool:
        libraries = {str(n): stats for n, stats in pool.map(_one_inventory, tasks)}
    plan = {"version": VERSION, "scope": SCOPE, "source_sha256": pin, "generation": str(generation),
            "cohort": cohort, "assays": ["rna", "atac"] if source["mode"] == "rna-atac" else ["rna"],
            "libraries": libraries, "library_inventory_sha256":{
                str(n): raw_digest(base / "requests" / f"lib{n}" / "inventory.json") for n in cohort}}
    atomic_json(base / "plan.json", plan)
    return load_plan(root, pin, SCOPE)


def add_measurement_jobs(graph, core, args, root, plan):
    from identity_targeted_donor_scores import completed_targeted_scores
    parents = []
    for assay in plan["assays"]:
        details = []
        pending = []
        for n in plan["cohort"]:
            request = _requests(root, plan, n).get(assay)
            if request:
                complete = completed_targeted_scores(request)
                details.append(dict(library=n, cells=request["cells"], comparisons=request["pairs"], reusable=complete))
                if not complete:
                    pending.append(n)
        print(f"{assay.upper()}: {sum(v['comparisons'] for v in details):,} requested contrasts, "
              f"{len(pending)} library measurement tasks", flush=True)
        if not pending:
            continue
        name = "identity_donor_" + assay
        def build(_resolve, name=name, members=tuple(pending), assay=assay):
            cmd = ["python3", "-B", "-u", core._identity_helper("identity_targeted_donor_scores.py"),
                   "--identity-root", str(root), "--source-sha256", plan["source_sha256"], "--scope", SCOPE,
                   "--assay", assay, "--threads", str(args.identity_assessment_cpus),
                   "--memory-mb", str(args.identity_assessment_memory_mb)]
            return core._write_identity_sbatch(name, shlex.join(cmd) + ' --library "${SLURM_ARRAY_TASK_ID}"',
                        cpus=args.identity_assessment_cpus, mem=args.identity_assessment_memory,
                        time=args.time, array=",".join(map(str, members)), commands=("python3",))
        parents.append(graph.add(name, libraries=pending, array=pending, build=build,
            details={"scope": SCOPE, "assay": assay, "per_library": details}))
    return parents


def add_inventory_planner(graph, core, args, root, generation, pin, libraries, cutoff, afterok=(), source_handoff=None):
    from identity_submission import active
    generation = str(Path(root) / "aggregate/.identity_releases" / generation) if generation else None
    mode = args.identity_evidence_mode
    inventory_only = bool(getattr(args, "donor_inventory_only", False))
    def build(_resolve):
        folder = Path(core.get_script_dir())
        folder.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(mode="w", dir=folder, prefix="donor_inventory_", suffix=".json", delete=False) as f:
            json.dump(dict(group=str(active.get().directory), args=vars(args), root=str(root), generation=generation,
                           pin=pin, cutoff=cutoff, libraries=list(libraries), source_handoff=str(source_handoff) if source_handoff else None), f)
        body = shlex.join(["python3", "-B", "-u", core._identity_helper("orchestrate_tetraploid_swap.py"),
                           "--_identity-donor-inventory", f.name])
        from orchestrator_jobs import _slurm_memory_kib
        workers = min(len(libraries), args.identity_assessment_cpus)
        # Each concurrent capture loads its own native likelihood and nomination tables.
        memory_kib = _slurm_memory_kib(args.identity_assessment_memory)
        memory = "0" if args.identity_assessment_memory == "0" else f"{int(memory_kib) * workers}K"
        return core._write_identity_sbatch(PLANNER, body, cpus=workers, mem=memory,
                                           time=args.time, commands=("python3", "sbatch"))
    maximum = (2 if mode == "rna-atac" else 1) * len(libraries) + 1
    if getattr(args, "_post_donor_consumers", False):
        # Report the exact bound supplied by the producer for its publication consumers.
        maximum += getattr(args, "_post_donor_task_bound", 0)
    return graph.add(PLANNER, libraries=libraries, afterok=afterok, build=build,
        deferred=(None if inventory_only else {"minimum": 1, "maximum": maximum,
                  "reason": "Per-library assay nominations and exact same-pair outcomes are in the signed compute-node tables"}),
        details={"operation":"inventory only" if inventory_only else "inventory, dispatch only missing per-assay contrasts, then validate release",
                 "scope": SCOPE, "raw_pileups_read_for_inventory": False})


def inventory_worker(core, payload_file):
    import argparse
    from identity_submission import claim
    from identity_release_replay import _checkpoint_plan, published_receipt
    data = json.loads(Path(payload_file).read_bytes())
    args = argparse.Namespace(**data["args"])
    core._identity_worker_configure(args)
    root = Path(data["root"])
    group = Path(data["group"])
    journal = Path(core.AGGREGATE_ROOT) / "identity_evidence_dispatches"
    if group.parent != journal or not group.is_dir():
        raise ValueError("Invalid nomination-planner dispatch directory")
    own = os.environ["SLURM_JOB_ID"]
    descendants = journal / "descendants" / own
    if (descendants / "finished.json").is_file():
        print(f"Donor inventory job {own} already finished dispatching its graph", flush=True)
        return
    # Check the producer before reading and again after the potentially long inventory.
    seal, pin, generation = published_receipt(root)
    expected_pin, expected_generation = data["pin"], data["generation"]
    if not expected_pin:
        if not data.get("source_handoff"):
            raise ValueError("Fresh nomination planning requires the preceding assessment's immutable receipt")
        handoff = json.loads(Path(data["source_handoff"]).read_bytes())
        expected_pin, expected_generation = handoff["pin"], handoff["generation"]
    if ((pin, str(generation)) != (expected_pin, expected_generation)
            or seal["source"]["libraries"] != data["libraries"] or seal["source"]["mode"] != args.identity_evidence_mode):
        raise ValueError("The published identity generation or selected cohort changed since nomination planning")
    compute_inventory(root, generation, pin, args.identity_assessment_cpus)
    with claim(core.AGGREGATE_ROOT) as dispatch:
        if (descendants / "finished.json").is_file():
            return
        _, after, _ = published_receipt(root)
        if after != pin:
            raise ValueError("The identity release changed while checking its donor nominations")
        cutoff = seal["source"].get("release_nn_tetraploid_min") if data["cutoff"] is None else data["cutoff"]
        graph, _, _ = _checkpoint_plan(core, root, data["libraries"], args, seal["source"],
                                       generation.name, pin, cutoff)
        if not getattr(args, "donor_inventory_only", False):
            if any(job.name == PLANNER for job in graph.jobs):
                raise RuntimeError("Completed inventory did not produce an executable nomination plan")
            if getattr(args, "_post_donor_consumers", False):
                from orchestrator_jobs import add_post_assessment_consumers
                parents = [job.id for job in graph.jobs if job.name == "identity_release_replay"]
                add_post_assessment_consumers(graph, data["libraries"], args, parents,
                    include_refresh=getattr(args, "_include_refresh_after_donor_measurements", False))
            core.finish_plot_plan(graph, args, data["libraries"])
            print("Verified nominated-comparison task graph: " + json.dumps(graph.describe(), sort_keys=True), flush=True)
            # A scheduler retry can restart this planner after sbatch accepted
            # a child. claim() reconciles uncertain requests before we read the
            # durable children of this exact Slurm job ID.
            previous = {}
            for path in descendants.glob("*.json"):
                if not path.stem.isdecimal():
                    continue
                prior = json.loads(path.read_bytes())
                for job in graph.jobs:
                    if prior["script"] == job.name + ".sbatch":
                        previous[job.id] = prior["job"]
            graph.execute(core, previously_accepted=previous)
        dispatch.finished()
