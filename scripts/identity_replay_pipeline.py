"""Compute-side replay of saved CellBouncer evidence under current decisions.

This module never submits jobs or runs an upstream producer.  It builds a private
current-decision view, then uses the established final decision writer.  Historical
receipts are optional path indices, never admission or freshness checks.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from copy import deepcopy
import csv
import gzip
import json
import multiprocessing
import os
from pathlib import Path
import pickle
import shutil

from identity_replay_context import active, policy, require_file

LEDGER = "identity_reconciliation_final_cells.tsv.gz"
SOURCE_MANIFEST = "replay_source_manifest.json"


def _json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    temporary.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def _read_json(path, default=None):
    path = Path(path)
    if not path.is_file():
        return deepcopy(default)
    return json.loads(path.read_text())


def _require_context():
    if not active():
        raise RuntimeError("Saved-evidence replay must run inside its explicit compute-worker context")


def _numbers(values):
    from identity_reconciliation_common import parse_library_spec
    if isinstance(values, str):
        values = [values]
    return sorted(parse_library_spec([str(v) for v in values]))


def _unique_path(paths, name, fallback=None):
    found = sorted({str(Path(p).absolute()) for p in paths if Path(p).name == name and Path(p).is_file()})
    if len(found) > 1:
        raise ValueError(f"Multiple saved sources for {name}: {found}; select the intended source run")
    if found:
        return Path(found[0])
    if fallback is not None:
        return require_file(fallback)
    raise FileNotFoundError(f"Required saved replay data cannot be located: {name}")


def pin_native_sources(source, snapshot_source=None):
    """Record native score paths once, including a metadata-only legacy resume.

    Never refresh an existing snapshot from moving public aliases. The source
    map is propagated in both the decision seal and original measurement seal
    so discovery, measurement planning and finalization consume the same files.
    """
    _require_context()
    from identity_saved_sources import resolve_score_sources, SavedSourceError
    updated = deepcopy(source)
    shared = None
    if snapshot_source:
        shared = snapshot_source.get('measurement_seal', {}).get('replay_native_sources')
        if shared is None:
            shared = snapshot_source.get('seal', {}).get('replay_native_sources')
    if shared is not None:
        for field in ('seal', 'measurement_seal'):
            target = updated.setdefault(field, deepcopy(updated['seal']))
            current = target.get('replay_native_sources')
            if current is not None:
                for number in updated['libraries']:
                    lib = 'lib'+str(number).removeprefix('lib')
                    if current.get(lib, {}).get('locations') != shared.get(lib, {}).get('locations'):
                        raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: conflicting run/prepared native snapshots for {lib}')
            target['replay_native_sources'] = deepcopy(shared)
    seal = updated.get('measurement_seal', updated['seal'])
    decision_pin = updated['seal'].get('replay_native_sources')
    measurement_pin = seal.get('replay_native_sources')
    if decision_pin is not None and measurement_pin is not None:
        for number in updated['libraries']:
            lib = 'lib'+str(number).removeprefix('lib')
            if decision_pin.get(lib, {}).get('locations') != measurement_pin.get(lib, {}).get('locations'):
                raise SavedSourceError(f'SOURCE_LOOKUP_FAILED: conflicting decision/measurement snapshots for {lib}')
    # A snapshot may have been recorded before the separate measurement seal.
    if 'replay_native_sources' not in seal and 'replay_native_sources' in updated['seal']:
        seal = dict(seal, replay_native_sources=deepcopy(updated['seal']['replay_native_sources']))
    generation = Path(updated.get('measurement_generation', updated['generation']))
    found = resolve_score_sources(generation/'aggregate/identity_release_receipt.json', seal, updated['libraries'])
    # Keep the first snapshot byte-for-byte stable on subsequent resumes.
    pinned = deepcopy(seal.get('replay_native_sources', found))
    updated['seal']['replay_native_sources'] = deepcopy(pinned)
    updated.setdefault('measurement_seal', deepcopy(seal))['replay_native_sources'] = deepcopy(pinned)
    updated['native_source_snapshot_version'] = 1
    return updated


def resolve_source(config):
    """Resolve one existing run. Called only by the submitted compute worker."""
    _require_context()
    selected = config.get("identity_root") or config.get("source_root")
    if not selected:
        raise ValueError("Replay requires an identity source root")
    root = Path(selected).expanduser().absolute()
    generation_arg = config.get("source_generation")
    if generation_arg:
        generation = Path(generation_arg).expanduser().resolve(strict=True)
        aggregate = generation / "aggregate"
    elif (root / "aggregate/.identity_releases/current").is_dir():
        generation = (root / "aggregate/.identity_releases/current").resolve(strict=True)
        aggregate = generation / "aggregate"
    elif (root / "aggregate" / LEDGER).is_file():
        generation, aggregate = root, root / "aggregate"
    elif (root / LEDGER).is_file():
        aggregate, generation = root, root.parent
        root = root.parent
    else:
        raise FileNotFoundError(f"Saved final-cell evidence not found under {root}: {LEDGER}")
    require_file(aggregate / LEDGER)
    manifest_record = _read_json(aggregate / SOURCE_MANIFEST, {})
    evidence_root = manifest_record.get("identity_root")
    seal = deepcopy(manifest_record.get("seal", {}))
    marker = aggregate / "identity_release_receipt.json"
    if not seal and marker.is_file():
        try:
            record = _read_json(marker)
            if isinstance(record, dict) and isinstance(record.get("source"), dict):
                seal = record
        except (UnicodeError, ValueError):
            # A damaged optional provenance receipt must not hide usable data.
            seal = {}
    if generation.parent.name == ".identity_releases":
        root = generation.parent.parent.parent
    if evidence_root:
        root = Path(evidence_root).absolute()
    decisions = Path(config.get("decisions_root") or seal.get("source", {}).get("decisions") or root / "decisions").absolute()
    decision_manifest = _read_json(require_file(decisions / "reconciliation_manifest.json"))
    available = _numbers(seal.get("source", {}).get("libraries") or decision_manifest["libraries"])
    libraries = _numbers(config["libraries"]) if config.get("libraries") else available
    missing = set(libraries) - set(available)
    if missing:
        raise ValueError(f"Requested libraries absent from saved run: {sorted(missing)}")
    mode = seal.get("source", {}).get("mode") or decision_manifest["evidence_mode"]
    if mode not in {"rna", "rna-atac"}:
        raise ValueError(f"Unsupported saved evidence mode: {mode}")
    measurements = decision_manifest.get("input_generations", {}).get("measurements", {})
    files = dict(seal.get("source", {}).get("files", {}))
    files.update({name: files.get(name) for name in measurements})
    files[str(decisions / "reconciliation_manifest.json")] = None
    for n in libraries:
        require_file(decisions / f"lib{n}.reconciled_cells.tsv.gz")
        require_file(aggregate / f"lib{n}.final_identity_assessment.tsv.gz")
        files[str(decisions / f"lib{n}.reconciled_cells.tsv.gz")] = None
    require_file(aggregate / "final_identity_assessment_inputs.json")
    first = libraries[0]
    candidate_name = f"lib{first}.identity_candidates.tsv.gz"
    candidate_index = measurements if any(Path(p).name == candidate_name for p in measurements) else files
    candidate = (require_file(Path(config["candidate_root"]) / candidate_name) if config.get("candidate_root")
                 else _unique_path(candidate_index, candidate_name, root / "candidates" / candidate_name))
    assignment_name = f"lib{first}_demuxed.assignments"
    assignment_index = measurements if any(Path(p).name == assignment_name for p in measurements) else files
    assignment = (require_file(Path(config["demux_root"]) / f"Tet_2025_Multiome-RNA_{first}/demux_nomito" / assignment_name)
                  if config.get("demux_root") else _unique_path(assignment_index, assignment_name))
    demux_root = Path(config.get("demux_root") or assignment.parent.parent.parent).absolute()
    candidate_root = Path(config.get("candidate_root") or candidate.parent).absolute()
    old_source = seal.get("source", {})
    seal["source"] = dict(old_source, files=files, decisions=str(decisions), libraries=libraries, mode=mode)
    products = dict(seal.get("products", {}))
    for item in aggregate.iterdir():
        if item.is_file():
            products.setdefault("aggregate/" + item.name, None)
    for n in libraries:
        member = generation / "final_assignments" / f"lib{n}.reconciled.assignments"
        require_file(member)
        products.setdefault("final_assignments/" + member.name, None)
    seal["products"] = products
    return pin_native_sources(dict(root=str(root), generation=str(generation), aggregate=str(aggregate),
                libraries=libraries, mode=mode, seal=seal, decisions=str(decisions),
                demux_root=str(demux_root), candidate_root=str(candidate_root),
                measurement_generation=str(generation), measurement_seal=deepcopy(seal),
                prior_requests=manifest_record.get("prior_requests", []), source_libraries=available))


def _arguments(config, source, output_root=None):
    saved = source["seal"]["source"]
    return argparse.Namespace(
        libraries=[str(n) for n in source["libraries"]], decisions_root=source["decisions"],
        demux_root=source["demux_root"], candidate_root=source["candidate_root"],
        evidence_mode=source["mode"], output_root=str(output_root or ""), workers=max(1, int(config.get("workers", 4))),
        nn_homotypic_threshold=config.get("nn_homotypic_threshold"),
        run_id=str(config.get("run_id") or Path(config["output_root"]).name),
        auto_apply=config.get("auto_apply", saved.get("auto_apply")),
        release_policy_only_replay=False, reuse_published_direct=False,
        checkpoint_only=True, review_input="", figure_root="", donor_repair_scope=None,
        donor_repair_identity_root=source["root"], previous_copy_libraries=(),
        release_copy_controls=(saved.get("copy_controls") or {}).get("libraries", {}),
        replay_assessment_figure_present=False)


def _prepare_capture(task):
    number, args, sources, directory, decisions = task
    import identity_reconciliation as rec
    lib = f"lib{number}"
    marker = Path(directory) / f"{lib}.complete.json"
    target = Path(directory) / f"{lib}.pkl"
    decision_file = Path(decisions) / f"{lib}.reconciled_cells.tsv.gz"
    if marker.is_file() and target.is_file() and decision_file.is_file():
        print(f"Replay decisions {lib}: reusing this replay's completed preparation", flush=True)
        return lib
    _check_preparation_inputs(lib, args, sources)
    # NN refreshes can postdate the preliminary decisions. They are already
    # calculated inputs in the selected final ledger, not grounds to rerun a
    # network or retain the preliminary table's older prediction.
    from final_identity_assessment import fields_of, rows_of, writer
    nn_path = Path(args.replay_nn_directory) / f"{lib}.tsv"
    nn_rows = {}
    for row in rows_of(nn_path):
        if row["library"] != lib or not row["barcode"] or row["barcode"] in nn_rows:
            raise ValueError(f"Invalid saved NN cell identity in {nn_path}")
        nn_rows[row["barcode"]] = row
    input_path = Path(args.replay_input_decisions) / f"{lib}.reconciled_cells.tsv.gz"
    original_path = Path(args.decisions_root) / f"{lib}.reconciled_cells.tsv.gz"
    fields = list(dict.fromkeys([*fields_of(original_path), *fields_of(nn_path)]))
    with writer(input_path, fields) as out:
        for row in rows_of(original_path):
            if row["library"] != lib or row["barcode"] not in nn_rows:
                raise ValueError(f"Saved NN scores and preliminary cells differ: {lib}/{row.get('barcode')}")
            nn = nn_rows.pop(row["barcode"])
            row.update(nn)
            out.writerow(row)
    if nn_rows:
        raise ValueError(f"Saved NN scores contain extra cells for {lib}")
    effective_args = argparse.Namespace(**vars(args))
    effective_args.decisions_root = args.replay_input_decisions
    result = rec._replay_capture_evidence(lib, effective_args, sources)
    temporary = target.with_suffix(".pkl.tmp")
    with temporary.open("wb") as handle:
        pickle.dump(result, handle, protocol=pickle.HIGHEST_PROTOCOL)
    temporary.replace(target)
    rows = rec.iter_tsv(str(input_path))
    first = next(rows, None)
    if first is None:
        raise ValueError(f"Saved preliminary decision table is empty for {lib}")
    from itertools import chain
    fields = list(first)
    additions = set()
    for _, _, patch in result.values():
        additions.update(patch)
    fields.extend(sorted(additions - set(fields)))
    with writer(Path(decisions) / f"{lib}.reconciled_cells.tsv.gz", fields) as out:
        for row in chain((first,), rows):
            barcode = row["barcode"]
            current, previous, patch = result[barcode]
            row.update(patch)
            row.update(proposed_donor_genotype=patch["nominated_proposal"],
                       reconciliation_action=patch["preliminary_reconciliation_action"],
                       action_applied=patch["preliminary_action_applied"],
                       reconciled_assignment=patch["preliminary_reconciled_assignment"],
                       decision_confidence=patch["preliminary_decision_confidence"],
                       decision_reason_codes=patch["preliminary_decision_reason_codes"])
            out.writerow(row)
    _json(marker, {"library": lib, "cells": len(result)})
    print(f"Replay decisions {lib}: {len(result):,} cells from saved RNA, ATAC, MT and occupancy evidence", flush=True)
    return lib


def _check_preparation_inputs(lib, args, sources):
    """Do not turn a declared missing assay file into an empty evidence map.

    Only the paths consumed by capture preparation are considered. Historical
    hashes and unrelated/optional input families are not checked. Completed
    preparation bypasses this check because these inputs are no longer read.
    """
    roots, _, measurements = sources
    declared = {str(Path(path).absolute()) for path in measurements}
    consumed = [Path(args.candidate_root)/f'{lib}.identity_candidates.tsv.gz',
                Path(roots['nuclear'])/f'{lib}.identity_hypothesis_scores.tsv.gz',
                Path(roots['nuclear'])/f'{lib}.identity_site_fold_scores.tsv.gz',
                Path(roots['nuclear'])/f'{lib}.ambient_candidate_fits.tsv']
    if args.evidence_mode == 'rna-atac':
        consumed.append(Path(roots['atac'])/f'{lib}.atac_identity_scores.tsv.gz')
    for path in consumed:
        if str(path.absolute()) in declared:
            require_file(path)
            # Opening without reading establishes accessibility; the scientific
            # reader subsequently checks its own row schema during normal use.
            with path.open('rb'):
                pass


def _prepare_nn_inputs(source, directory):
    """One bounded ledger pass for all selected libraries' latest saved NN data."""
    from final_identity_assessment import fields_of, rows_of
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    selected = {f"lib{n}" for n in source["libraries"]}
    marker = directory / "complete.json"
    if marker.is_file() and all((directory / f"{lib}.tsv").is_file() for lib in selected):
        return
    ledger = Path(source["aggregate"]) / LEDGER
    available = set(fields_of(ledger))
    fields = ["library", "barcode", *[name for name in
        ("nn_prob_tetraploid", "nn_qc_pass", "nn_ploidy_call") if name in available]]
    counts = dict.fromkeys(selected, 0)
    with ExitStack() as handles:
        writers = {}
        for lib in selected:
            handle = handles.enter_context((directory / f"{lib}.tsv.tmp").open("w", newline=""))
            writers[lib] = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            writers[lib].writeheader()
        for row in rows_of(ledger):
            lib = row["library"]
            if lib in writers:
                writers[lib].writerow(row)
                counts[lib] += 1
    for lib in selected:
        (directory / f"{lib}.tsv.tmp").replace(directory / f"{lib}.tsv")
    _json(marker, {"libraries": counts, "fields": fields})


def prepare(config, source, output_dir):
    """Reapply saved-stage decision logic before asking for missing comparisons."""
    _require_context()
    source = pin_native_sources(source)
    if source.get("prepared_captures"):
        for n in source["libraries"]:
            require_file(Path(source["prepared_captures"]) / f"lib{n}.pkl")
            require_file(Path(source["decisions"]) / f"lib{n}.reconciled_cells.tsv.gz")
        return source
    import identity_reconciliation as rec
    # A retry gets a new dispatch directory, but completed library preparation
    # belongs to this replay run and survives interrupted later libraries.
    output_dir = Path(config["output_root"]) / "replay_control" / "prepared"
    completed = output_dir / "prepared_source.json"
    if completed.is_file():
        cached = pin_native_sources(_read_json(completed), snapshot_source=source)
        for n in cached["libraries"]:
            require_file(Path(cached["prepared_captures"]) / f"lib{n}.pkl")
            require_file(Path(cached["decisions"]) / f"lib{n}.reconciled_cells.tsv.gz")
        return cached
    captures, decisions = output_dir / "prepared_captures", output_dir / "decisions"
    captures.mkdir(parents=True, exist_ok=True)
    decisions.mkdir(parents=True, exist_ok=True)
    args = _arguments(config, source)
    sources = rec._replay_decision_sources(args)
    input_decisions = output_dir / "input_decisions"
    input_decisions.mkdir(parents=True, exist_ok=True)
    shutil.copy2(Path(source["decisions"]) / "reconciliation_manifest.json", input_decisions / "reconciliation_manifest.json")
    nn_directory = output_dir / "latest_saved_nn"
    _prepare_nn_inputs(source, nn_directory)
    args.replay_nn_directory = str(nn_directory)
    args.replay_input_decisions = str(input_decisions)
    tasks = [(n, args, sources, str(captures), str(decisions)) for n in source["libraries"]]
    workers = min(args.workers, len(tasks))
    if workers > 1:
        # Explicit spawn, and the replay context is propagated through the
        # inherited process environment. Do not rely on a platform fork default.
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            for _ in pool.map(_prepare_capture, tasks):
                pass
    else:
        for task in tasks:
            _prepare_capture(task)
    manifest = _read_json(Path(source["decisions"]) / "reconciliation_manifest.json")
    manifest["decision_thresholds"] = policy()
    manifest["libraries"] = source["libraries"]
    manifest["event_min_cells"] = int(policy()["event_min_cells"])
    manifest["unexpected_line_autoapply_min_cells"] = int(policy()["unexpected_line_autoapply_min_cells"])
    manifest["provenance_verification"] = "skipped_for_saved_evidence_replay"
    _json(decisions / "reconciliation_manifest.json", manifest)
    updated = deepcopy(source)
    updated.update(decisions=str(decisions), prepared_captures=str(captures))
    updated["seal"]["source"]["decisions"] = str(decisions)
    for path in decisions.iterdir():
        if path.is_file():
            updated["seal"]["source"]["files"][str(path)] = None
    _json(completed, updated)
    return updated


def discover(config, source, extra_requests, output_dir):
    from identity_replay_comparisons import discover as discover_comparisons
    return discover_comparisons(config, source, extra_requests, output_dir)


def _copy_rows(path, dest, libraries, *, allow_all=False):
    from final_identity_assessment import fields_of, rows_of, writer
    selected = {f"lib{n}" for n in libraries}
    with writer(dest, fields_of(path)) as out:
        for row in rows_of(path):
            value = str(row.get("library", ""))
            normalized = "lib" + value if value.isdecimal() else value
            if normalized in selected or allow_all and value.upper() == "ALL":
                out.writerow(row)


def _requests_by_library(*groups):
    from identity_targeted_donor_scores import completed_targeted_scores
    result, seen = {}, set()
    for group in groups:
        if isinstance(group, dict):
            items = [item for value in group.values() for item in (value if isinstance(value, list) else [value])]
        else:
            items = group or []
        for item in items:
            # Failed or interrupted measurements stay in the controller's job
            # history but are not evidence overlays. A replacement may supply
            # their pair without the old request ever producing an output.
            product = Path(item["directory"]) / (str(item["assay"]).lower() + ".tsv.gz")
            if not product.is_file() or not completed_targeted_scores(item):
                continue
            key = (str(item.get("directory")), str(item.get("assay")), str(item.get("path")))
            if key in seen:
                continue
            seen.add(key)
            lib = "lib" + str(int(str(item["library"]).removeprefix("lib")))
            result.setdefault(lib, []).append(item)
    return result


def finalize(config, source, extra_requests, output_dir):
    """Create new calls/reports from saved data; no producer or historical gate."""
    _require_context()
    import identity_reconciliation as rec
    from final_identity_assessment import _replay_score_sources
    source_aggregate = Path(source["aggregate"])
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    if destination.resolve() == Path(source["generation"]).resolve() or destination.resolve() == Path(source["root"]).resolve():
        raise ValueError("Replay output must be separate from its source run")
    aggregate, assignments = destination / "aggregate", destination / "final_assignments"
    aggregate.mkdir(parents=True, exist_ok=True)
    assignments.mkdir(parents=True, exist_ok=True)
    libraries = source["libraries"]
    selected = {f"lib{n}" for n in libraries}
    # Only inputs actually consumed by the final writer are copied. Native
    # measurements, pileups, BAMs, and other large evidence stay in place.
    _copy_rows(require_file(source_aggregate / LEDGER), aggregate / LEDGER, libraries)
    summary = source_aggregate / "identity_reconciliation_run_summary.tsv"
    if summary.is_file():
        _copy_rows(summary, aggregate / summary.name, libraries, allow_all=True)
    else:
        rec.write_tsv(str(aggregate / summary.name), [{"library": lib} for lib in [*sorted(selected), "ALL"]], ["library"])
    for name in ("final_identity_assessment_summary.tsv",):
        require_file(source_aggregate / name)
        _copy_rows(source_aggregate / name, aggregate / name, libraries)
    for lib in selected:
        for name in (f"{lib}.final_identity_assessment.tsv.gz", f"{lib}.final_identity_alternatives.tsv.gz"):
            if (source_aggregate / name).is_file():
                shutil.copy2(source_aggregate / name, aggregate / name)
    gather = _read_json(require_file(source_aggregate / "final_identity_assessment_inputs.json"))
    # Keep direct paths even when the final assignment changes and the old
    # endpoint-specific assessment summary must be marked unavailable.
    found = _replay_score_sources(source_aggregate / "identity_release_receipt.json", source["seal"], sorted(selected))
    gather["direct_score_sources"] = {lib: found[lib] for lib in selected if lib in found}
    for key in ("assignment_projections", "workers", "locations", "scores"):
        if isinstance(gather.get(key), dict):
            gather[key] = {lib: value for lib, value in gather[key].items() if lib in selected}
    _json(aggregate / "final_identity_assessment_inputs.json", gather)
    args = _arguments(config, source, aggregate)
    args.figure_root = str(destination / "plots")
    args.replay_source_aggregate = source_aggregate
    args.replay_source_seal = source["seal"]
    args.replay_extra_requests = _requests_by_library(source.get("prior_requests", []), extra_requests)
    args.replay_prepared_captures = Path(source["prepared_captures"]) if source.get("prepared_captures") else None
    rec.FINAL_FIGURE_ROOT_OVERRIDE = destination / "plots"
    rec._final_resume_from_checkpoint(args, libraries, [f"lib{n}" for n in libraries], aggregate, assignments)
    # Publish a transparent path index, not a historical verification receipt.
    seal = deepcopy(source["seal"])
    seal["source"]["provenance_verification"] = "skipped_for_saved_evidence_replay"
    seal["source"]["decision_thresholds"] = policy()
    seal["source"]["libraries"] = libraries
    seal["source"]["direct_comparison_applied"] = True
    seal["products"] = {"aggregate/" + path.name: None for path in aggregate.iterdir() if path.is_file()}
    seal["products"].update({"final_assignments/" + path.name: None for path in assignments.iterdir() if path.is_file()})
    prior = [request for requests in args.replay_extra_requests.values() for request in requests]
    _json(aggregate / SOURCE_MANIFEST, {"version": 1, "seal": seal, "prior_requests": prior,
        "source_generation": source["generation"], "identity_root": source["root"], "policy": policy(),
        "provenance_verification": "skipped_for_saved_evidence_replay"})
    return {"status": "complete", "libraries": libraries, "mode": source["mode"],
            "ledger": "aggregate/" + LEDGER, "assignments": "final_assignments",
            "provenance_verification": "skipped_for_saved_evidence_replay"}
