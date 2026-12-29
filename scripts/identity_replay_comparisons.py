"""Compute-side discovery and missing-only measurement of saved donor evidence.

Discovery reads existing evidence using the current decision rules. It never
invokes a native producer. Measurement accepts only the exact missing pairs
written by discovery and uses the saved fixed ambient backgrounds.
"""
from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path
import shutil
import sys

from evidence_files import atomic_json
from identity_direct_comparison import dosage_pair
from identity_reconciliation_common import capture_barcode_key
from identity_replay_context import active, context


def _number(library):
    return int(str(library).removeprefix("lib"))


def _request_counts(path, library, *, scores=False):
    """Count physical requested cells/pairs without any historical verification."""
    pairs, cells = set(), set()
    with gzip.open(path, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if _number(row["library"]) != _number(library):
                raise ValueError(f"Wrong library in saved comparison data: {path}")
            key = capture_barcode_key(row["barcode"], library)
            if key[1] is None:
                raise ValueError(f"Invalid capture barcode in saved comparison data: {path}: {row['barcode']}")
            left, right = ((row["candidate_b"], row["candidate_a"]) if scores else
                           (row["reference"], row["rival"]))
            pair = dosage_pair(left, right)
            pairs.add((key, pair))
            cells.add(key)
    return len(cells), len(pairs)


def saved_requests(root, seal, library):
    """Locate only layers explicitly recorded in this selected source release.

    Plans and score receipts are useful indexes, not permission to read existing
    measurements. Missing index files do not hide known assay TSVs. No unrelated
    runs or unrecorded directories are searched.
    """
    root = Path(root)
    source = seal.get("source", {})
    lib, number = "lib" + str(_number(library)), _number(library)
    bases = []
    layers = source.get("donor_repair_layers") or []
    if not layers and source.get("donor_repair_source"):
        layers = [[source["donor_repair_source"], "nominated_assay_contrasts_v1"]]
    for pin, version in layers:
        # The recorded digest is a directory locator, never recomputed here.
        if len(str(pin)) != 64 or any(c not in "0123456789abcdef" for c in str(pin)):
            continue
        base = root / "targeted_donor_comparisons" / pin / "nominations"
        if version != "nominated_assay_contrasts_v1":
            if Path(str(version)).name != str(version):
                raise ValueError(f"Invalid saved comparison layer path: {version}")
            base /= version
        bases.append(base)
    declared_scores = set()
    for name in source.get("donor_repair_files", ()):
        path = Path(name)
        if not path.is_absolute():
            path = root / path
        if path.name == "plan.json" and "targeted_donor_comparisons" in path.parts:
            bases.append(path.parent)
        if ("targeted_donor_comparisons" in path.parts and "results" in path.parts
                and path.parent.name in {"rna", "atac"} and path.parent.parent.name == lib
                and path.name in {"targeted_scores.json", path.parent.name + ".tsv.gz"}):
            # The saved release explicitly records a result at this location.
            # Its optional receipt need not survive, but the measurement must.
            declared_scores.add(path.parent / (path.parent.name + ".tsv.gz"))
            bases.append(path.parent.parent.parent.parent)
    for scores in sorted(declared_scores):
        if not scores.is_file():
            raise FileNotFoundError(f"Recorded saved targeted scores are unavailable: {scores}")
    result = []
    for base in dict.fromkeys(bases):
        for assay in ("rna", "atac"):
            directory = base / "results" / lib / assay
            scores = directory / (assay + ".tsv.gz")
            if not scores.is_file():
                continue
            path = base / "requests" / lib / (assay + ".tsv.gz")
            cells, pairs = _request_counts(path if path.is_file() else scores, lib, scores=not path.is_file())
            if pairs:
                result.append({"library": number, "assay": assay, "scope": "nominations",
                               "directory": str(directory), "path": str(path), "cells": cells,
                               "pairs": pairs, "inherited": True, "trusted_replay": True})
    return result


def _extras(extra_requests, library):
    if isinstance(extra_requests, dict):
        values = extra_requests.get("lib" + str(_number(library)),
                                    extra_requests.get(str(_number(library)), []))
    else:
        values = extra_requests or []
    return [dict(r, inherited=True) for r in values if _number(r["library"]) == _number(library)]


def _one_library(task):
    config, source, extra_requests, output_dir, number = task
    # Explicit initialization also works with multiprocessing's spawn method.
    with context(config):
        from final_identity_assessment import discover_library_comparisons, REFERENCE_MODEL, AMBIENT_MODEL
        lib = "lib" + str(number)
        mode = source.get("mode", source["seal"]["source"]["mode"])
        assays = ("rna", "atac") if mode == "rna-atac" else ("rna",)
        requested = {assay: {} for assay in assays}

        def request_pair(assay, barcode, reference, rival, origin):
            physical = capture_barcode_key(barcode, lib)
            if assay not in requested or physical[1] is None or not origin:
                raise ValueError(f"Invalid missing comparison: {lib}/{barcode}/{assay}/{origin}")
            pair = dosage_pair(reference, rival)
            key = (physical, pair)
            item = requested[assay].setdefault(key, [barcode, reference, rival, set()])
            if item[0] != barcode:
                raise ValueError(f"Multiple spellings of one physical cell in {lib}: {item[0]}, {barcode}")
            item[3].add(origin)

        old = saved_requests(source["root"], source["seal"], lib)
        additional = _extras(source.get("prior_requests", []), lib) + _extras(extra_requests, lib)
        from identity_targeted_donor_scores import completed_targeted_scores
        completed = [r for r in additional if completed_targeted_scores(r)]
        prior = list({(r["directory"], r["assay"]): r for r in old + completed}.values())
        discover_library_comparisons(source["root"], source["generation"], source["seal"],
                                     lib, request_pair, prior)
        results = []
        for assay, pairs in requested.items():
            if not pairs:
                continue
            directory = Path(output_dir) / "comparisons" / lib / assay
            directory.mkdir(parents=True, exist_ok=True)
            path = directory / "requests.tsv.gz"
            temporary = path.with_suffix(".tmp")
            with gzip.open(temporary, "wt", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(("library", "barcode", "reference", "rival", "origin"))
                for barcode, reference, rival, origins in sorted(pairs.values()):
                    writer.writerow((lib, barcode, reference, rival, "|".join(sorted(origins))))
            temporary.replace(path)
            keys = [[number, physical[1], physical[0], assay, pair[0], pair[1],
                     REFERENCE_MODEL, AMBIENT_MODEL] for physical, pair in sorted(pairs)]
            request = {"library": number, "assay": assay, "scope": "nominations",
                       "generation": source.get("measurement_generation", source["generation"]),
                       "source_seal": source.get("measurement_seal", source["seal"]),
                       "path": str(path), "directory": str(directory), "pairs": len(pairs),
                       "cells": len({key[0] for key in pairs}), "keys": keys,
                       "trusted_replay": True, "provenance_verification": "skipped",
                       "fit_sources": [str(Path(r["directory"]) / (lib + ".ambient_candidate_fits.tsv"))
                                       for r in old + additional if r["assay"] == assay]}
            atomic_json(directory / "request.json", request)
            results.append(request)
        print(f"{lib}: missing comparisons: " + ", ".join(f"{a}={len(p)}" for a, p in requested.items()), flush=True)
        return results


def discover(config, source, extra_requests, output_dir):
    """Replay current comparison decisions on compute nodes; emit missing work only."""
    if not active():
        raise RuntimeError("Missing-comparison discovery requires the explicit replay context")
    libraries = [_number(n) for n in source["libraries"]]
    workers = max(1, min(int(config.get("workers", 1)), len(libraries)))
    tasks = [(config, source, extra_requests, str(output_dir), n) for n in libraries]
    if workers == 1:
        groups = [_one_library(task) for task in tasks]
    else:
        import multiprocessing
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            groups = list(pool.map(_one_library, tasks))
    return [request for group in groups for request in group]


def measure_request(request, config):
    """Run one exact assay request with saved profiles and only missing fits."""
    if config.get("fill_missing") is False or config.get("new_measurements_enabled") is not True or config.get("run_mode") != "supplemental_measurements":
        raise RuntimeError("New comparisons require a separately authorized supplemental-measurements configuration")
    from identity_targeted_donor_scores import measure
    binary = config.get("bin_dir")
    if binary:
        binary = Path(binary).absolute()
    else:
        executable = shutil.which("tetra_score_calls")
        if not executable:
            raise FileNotFoundError("tetra_score_calls is unavailable; load cellbouncer/dev or set --bin-dir")
        binary = Path(executable).resolve().parent
    with context(config):
        measure(request, binary, int(config.get("threads", config.get("cpus", 1))),
                int(config.get("memory_mb", 160000)))
    return {"library": request["library"], "assay": request["assay"],
            "directory": request["directory"], "pairs": request["pairs"]}
