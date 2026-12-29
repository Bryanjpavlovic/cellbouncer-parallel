#!/usr/bin/env python3
"""Republish identity decisions from replacement NN calls and saved native measurements."""
import argparse
import json
import os
import re
import tempfile
import subprocess
from collections import Counter
from argparse import Namespace
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from evidence_files import atomic_json, json_digest, persistent_stamp, raw_digest
from final_identity_assessment import owned_lock
from identity_reconciliation_common import clean, iter_tsv
from identity_release_receipts import (
    RECEIPT, input_contract, release_stage, require_current_final,
    require_validated_decisions, set_stage_source, validate_final_exports,
)
from identity_release_replay import published_receipt


MEASURED_CANDIDATE_BINDING = "exact_genotype_slots_v1"


def _needs_candidate_rebinding(coverage_path):
    """Identify old projections whose named assay slots may differ under exact-set reuse."""
    for row in iter_tsv(str(coverage_path)):
        if row["status"] != "PROJECTED":
            return True
        before = row["old_candidates"].split(";")
        after = row["new_candidates"].split(";")
        if set(before) == set(after):
            return True
    return False


def prepare_capture(n, *, old, work, calls, mode, require_mt, cutoff=None):
    from identity_ploidy_candidates import refresh_capture_candidates
    from ploidy_refresh_coverage import prepare_cached_capture

    lib = f"lib{n}"
    receipt = work / "coverage" / f"{lib}.verified.json"
    def products():
        paths = [work / "coverage" / f"{lib}.tsv"]
        for folder in ("candidates", "nuclear", "atac", "mt"):
            paths.extend((work / folder).glob(f"{lib}.*"))
        paths.extend((work / "tetra_refine" / lib).glob(f"{lib}.*"))
        return {str(p): persistent_stamp(p) for p in paths if p.is_file()}

    calls_stamp = persistent_stamp(calls / f"{lib}.ploidy_calls_nn.tsv")
    if receipt.is_file():
        verified = json.loads(receipt.read_text())
        if (verified.get("calls") == calls_stamp and verified.get("products") == products()
                and verified.get("nn_tetraploid_min") == cutoff):
            binding = verified.get("candidate_binding")
            if binding == MEASURED_CANDIDATE_BINDING:
                return
            if binding is None and not _needs_candidate_rebinding(work / "coverage" / f"{lib}.tsv"):
                verified["candidate_binding"] = MEASURED_CANDIDATE_BINDING
                atomic_json(receipt, verified)
                return
            print(f"{lib}: updating native assay references for the refreshed candidates", flush=True)
    receipt.unlink(missing_ok=True)
    # Each file below is scratch owned by this keyed generation. Unlink file
    # aliases themselves on retry, never mutate a source through a symlink.
    for folder in ("nuclear", "atac", "mt"):
        for path in (work / folder).glob(f"{lib}.*"):
            if path.is_file() or path.is_symlink():
                path.unlink()
    refresh_capture_candidates(n, aggregate=old.parent, decisions=old / "decisions",
                               workspace=work, calls_root=calls, cutoff=cutoff)
    prepare_cached_capture(n, old, work, mode, require_mt)
    if persistent_stamp(calls / f"{lib}.ploidy_calls_nn.tsv") != calls_stamp:
        raise ValueError(f"{lib}: inference file changed during refresh")
    atomic_json(receipt, {"calls": calls_stamp, "products": products(), "nn_tetraploid_min": cutoff,
                          "candidate_binding": MEASURED_CANDIDATE_BINDING})


def prepare_all(libraries, workers, **kwargs):
    errors = {}
    with ProcessPoolExecutor(max_workers=min(workers, len(libraries))) as pool:
        futures = {pool.submit(prepare_capture, number, **kwargs): number for number in libraries}
        for finished, task in enumerate(as_completed(futures), 1):
            number = futures[task]
            try:
                task.result()
            except (OSError, ValueError, RuntimeError, KeyError, SystemExit, subprocess.CalledProcessError) as exc:
                errors[number] = str(exc)
                print(f"lib{number}: {exc}", flush=True)
            print(f"Checked candidate and cached assay inputs for {finished}/{len(libraries)} libraries", flush=True)
    path = kwargs["work"] / "coverage" / "blocked_libraries.json"
    if errors:
        atomic_json(path, errors)
        raise ValueError(f"Unable to reproduce these captures from saved measurements: "
                         f"{', '.join(map(str, sorted(errors)))}. Details: {path}")
    path.unlink(missing_ok=True)


def _source_options(old, demux, libraries):
    from identity_reconciliation import _replay_decision_sources

    roots, policy, measurements = _replay_decision_sources(Namespace(decisions_root=old / "decisions"))
    paths = tuple(map(Path, measurements))
    numbers = set(libraries)
    # Marker counts come from the same filtered matrix used by the original
    # decisions, even if its directory differs from the demux output root.
    def capture_mappings():
        for path in paths:
            if path.name in {"matrix.mtx", "matrix.mtx.gz"} and path.parent.name == "filtered":
                m = re.fullmatch(r"Tet_2025_Multiome-RNA_(\d+)", path.parent.parent.name)
                if m and int(m[1]) in numbers:
                    yield path.parent.parent.parent

    mapping_roots = set(capture_mappings())
    if len(mapping_roots) > 1:
        raise ValueError(f"Multiple filtered-matrix roots in published decisions: {mapping_roots}")
    dd_roots = {p.parent for p in paths if re.fullmatch(r"lib\d+\.doublet_dragon_summary\.tsv", p.name)}
    if len(dd_roots) > 1:
        raise ValueError(f"Multiple measured doublet-context roots: {dd_roots}")
    panel_res = [p for p in paths if p.name == "nuclear_panel_distinguishability.tsv"]
    if len(panel_res) > 1:
        raise ValueError("Ambiguous nuclear panel distinguishability input")
    meta = json.loads((roots["metadata"] / "metadata_manifest.json").read_text())
    from occupancy_culture_source import resolve_culture_workbook
    culture, culture_status = resolve_culture_workbook(roots["metadata"], meta.get("workbook"))
    manifest = json.loads((old / "decisions/reconciliation_manifest.json").read_text())
    if not culture and "VERIFIED" in str(manifest.get("capture_workbook_status", "")):
        for alternate in paths:
            if alternate.suffix.lower() in {".xlsx", ".xlsm"}:
                culture, culture_status = resolve_culture_workbook(roots["metadata"], alternate)
                if culture:
                    break
        if not culture:
            raise ValueError("Cannot locate the verified culture workbook of the source decisions")
    return dict(metadata_root=str(roots["metadata"]), audit_root=str(roots["audit"]),
                demux_root=str(demux), culture_workbook=str(culture or ""), panel_metadata=str(roots["panel"] or ""),
                panel_distinguishability=str(next(iter(panel_res), "")), mapping_input_root=str(next(iter(mapping_roots), "")),
                doublet_context_root=str(next(iter(dd_roots), ""))), policy


def stored_markers(root, library, rows):
    from occupancy_origin_evidence import MARKER_FIELDS
    from identity_release_receipts import check_marker_measurement
    path = Path(root) / (library + ".reconciled_cells.tsv.gz")
    cells = {}
    for row in iter_tsv(str(path)):
        key = row["barcode"]
        if row["library"] != library or key in cells or not key:
            raise ValueError(f"Invalid stored cassette measurement key at {path}: {key}")
        check_marker_measurement(row)
        cells[key] = {name: row[name] for name in MARKER_FIELDS}
    if cells.keys() != {r["barcode"] for r in rows}:
        raise ValueError(f"{library}: cassette measurements and new identities cover different cells")
    return {bc: item for bc, item in cells.items() if clean(item["marker_assay_status"])}


def _branch_directory(files, name):
    dirs = {Path(p).parent for p in files}
    if not dirs:
        return ""
    if len(dirs) != 1:
        raise ValueError(f"Ambiguous published {name} evidence: {dirs}")
    return str(dirs.pop())


def _verify_nn_join(old_table, new_table, calls, lib):
    """Check exact, capture-aligned NN, QC and proposals while comparing ambient scope."""
    from identity_reconciliation import nn_map
    from identity_assay_evidence import nn_pass
    from identity_reconciliation_common import ffloat, format_value
    import math

    # These inputs govern fitted ambient rosters, receivers and strata.
    cols = ("original_demux_assignment", "current_refined_assignment", "proposed_donor_genotype",
            "reconciled_donor_genotype", "reconciled_droplet_state", "proposed_droplet_state",
            "proposed_biological_admissibility", "final_action", "decision_confidence", "reassignment_applied",
            "explicit_multiplet_evidence", "occupancy_resolution_status", "library_exchange_evidence_eligible", "event_id")
    previous = {}
    for row in iter_tsv(str(old_table)):
        key = row["barcode"]
        if row["library"] != lib or key in previous:
            raise ValueError(f"{lib}: invalid original decision key {key}")
        previous[key] = (tuple(clean(row[k]) for k in cols), row["nn_prob_tetraploid"])
    measured = nn_map(str(calls / (lib + ".ploidy_calls_nn.tsv")), lib, previous)
    counts = Counter()
    changed = False
    for row in iter_tsv(str(new_table)):
        key = row["barcode"]
        if row["library"] != lib or key not in previous:
            raise ValueError(f"{lib}: invalid new decision key {key}")
        old_fields, old_score = previous.pop(key)
        new_fields = tuple(clean(row[k]) for k in cols)
        changed |= old_fields != new_fields
        scored = measured.get(key, {})
        ptet = ffloat(scored.get("prob_tetraploid"))
        call = clean(scored.get("ploidy_call") or scored.get("predicted_ploidy"))
        qc = nn_pass(scored.get("qc_pass") or scored.get("QC_pass") or scored.get("status"))
        if (row["nn_prob_tetraploid"] != format_value(ptet) or clean(row["nn_ploidy_call"]) != call
                or nn_pass(row["nn_qc_pass"]) != qc):
            raise ValueError(f"{lib}/{key}: published decision failed to consume the recomputed NN call")
        counts["decision_cells"] += 1
        counts["new_nn_measured"] += math.isfinite(ptet)
        counts["prior_nn_measured"] += math.isfinite(ffloat(old_score))
        counts["nn_score_changed"] += format_value(ffloat(old_score)) != format_value(ptet)
        counts["refined_endpoint_changed"] += old_fields[1] != new_fields[1]
        counts["donor_proposal_changed"] += old_fields[2] != new_fields[2]
    if previous or not counts["decision_cells"] or not counts["new_nn_measured"]:
        raise ValueError(f"{lib}: refreshed ledger failed NN capture coverage ({dict(counts)})")
    print(f"{lib}: {dict(counts)}", flush=True)
    return changed, dict(counts)


def _check_calls(calls, key, numbers):
    receipt_path = calls / "inference_receipt.json"
    record = json.loads(receipt_path.read_bytes())
    if (record["key"] != key or json_digest(record["inputs"]) != key
            or record["inputs"]["libraries"] != sorted(numbers)):
        raise ValueError(f"The recorded NN generation differs from the selected input key: {receipt_path}")
    for n in numbers:
        name = f"lib{n}.ploidy_calls_nn.tsv"
        if raw_digest(calls / name) != record["products"][name]["sha256"]:
            raise ValueError(f"NN scores differ from the inference receipt: {calls / name}")
    return {str(receipt_path): raw_digest(receipt_path),
            **{str(calls / f"lib{n}.ploidy_calls_nn.tsv"): record["products"][f"lib{n}.ploidy_calls_nn.tsv"]["sha256"]
               for n in numbers}}


def _validated(root, key, pin, libs, mode, require_mt, cutoff=None):
    if not (root / "aggregate" / RECEIPT).is_file():
        return False
    receipt, observed, _ = published_receipt(root)
    if receipt["source"].get("ploidy_refresh_key") != key or receipt["source"].get("ploidy_refresh_source_sha256") != pin:
        raise ValueError(f"Existing destination contains a different identity release: {root}")
    from identity_reconciliation import FINAL_SCHEMA_VERSION
    if (receipt["source"].get("donor_release_method") != FINAL_SCHEMA_VERSION
            or receipt["source"].get("release_nn_tetraploid_min") != cutoff):
        return False
    require_current_final(root / "aggregate")
    proof = require_validated_decisions(root, libs, mode, require_mt=require_mt)
    return proof.get("final_release_sha256") == observed


def run(old, pin, key, calls, demux, workers, cutoff=None):
    from identity_reconciliation import _reconcile_main, _finalize_main, _final_review_input
    from validate_identity_reconciliation import _validate_main

    if workers < 1 or not all(re.fullmatch(r"[0-9a-f]{64}", x) for x in (pin, key)):
        raise ValueError("Expected positive worker count and SHA-256 generation keys")
    old, calls, demux = (Path(p).absolute() for p in (old, calls, demux))
    out = old / "ploidy_refresh" / key / f"from-{pin}" / "identity_reconciliation"
    receipt, actual, generation = published_receipt(old)
    if actual != pin:
        raise ValueError("Published identity generation changed since submission")
    source = receipt["source"]
    numbers, mode = source["libraries"], source["mode"]
    old_manifest = json.loads((old / "decisions/reconciliation_manifest.json").read_bytes())
    require_mt = bool(old_manifest.get("required_native_mt"))
    with owned_lock(old / "decisions", "reconcile"), owned_lock(old / "aggregate"), owned_lock(out, "ploidy_refresh"):
        if published_receipt(old)[1] != pin:
            raise ValueError("Identity source changed before the input lock was obtained")
        if _validated(out, key, pin, numbers, mode, require_mt, cutoff):
            print(f"Reusing complete validated NN refresh: {out}", flush=True)
            return
        require_current_final(old / "aggregate")
        proof = require_validated_decisions(old, numbers, mode, require_mt=require_mt)
        if proof.get("final_release_sha256") != pin or source["decisions"] != str(old / "decisions"):
            raise ValueError("Source identity release lacks matching validated decisions")
        files = _check_calls(calls, key, numbers)
        options, policy = _source_options(old, demux, numbers)
        for n in numbers:
            path = demux / f"Tet_2025_Multiome-RNA_{n}/demux_nomito/lib{n}_demuxed.assignments"
            if str(path) not in source["files"]:
                raise ValueError(f"Demux differs from the published source: {path}")

        prepare_all(numbers, workers, old=old, work=out, calls=calls, mode=mode, require_mt=require_mt, cutoff=cutoff)
        if cutoff is not None:
            policy["nn_homotypic_prob_tet"] = cutoff
        options_path = out / "identity_policy.json"
        if not options_path.exists() or json.loads(options_path.read_bytes()) != policy:
            atomic_json(options_path, policy)
        common = dict(workers=workers, libraries=numbers, evidence_mode=mode,
                      metadata_root=options["metadata_root"], demux_root=str(demux),
                      doublet_context_root=options["doublet_context_root"], candidate_root=str(out / "candidates"),
                      nuclear_root=str(out / "nuclear"), mt_root=str(out / "mt"),
                      atac_root=str(out / "atac") if mode == "rna-atac" else "",
                      reports_root=str(out / "reports"))
        args = Namespace(**(options | common), refined_root=str(out / "tetra_refine"), refined_optional=True,
                         nn_root=str(calls), require_mt=require_mt, saved_marker_decisions=str(old / "decisions"),
                         identity_policy=str(options_path),
                         output_root=str(out / "decisions"), write_reconciled_assignments=True,
                         auto_apply=old_manifest["auto_apply_enabled"], rebuild=False)
        with owned_lock(args.output_root, "reconcile"):
            _reconcile_main(args)
        branches = {name: _branch_directory(members, name) for name, members in source["branches"].items()}
        # The controlled archive API accepts its 'data' pointer or an immutable
        # generation. Pin the verified received generation for every worker.
        review = _review_path(source, generation)
        _final_review_input(review)
        skipped, counts = set(), {}
        for number in numbers:
            lib = f"lib{number}"
            name = lib + ".reconciled_cells.tsv.gz"
            changed, counts[lib] = _verify_nn_join(old / "decisions" / name, out / "decisions" / name, calls, lib)
            if changed and (branches["four_arm"] or branches["controlled"]):
                skipped.add(lib)
        comparison = out / "coverage/nn_changes.json"
        atomic_json(comparison, counts)
        files[str(comparison)] = raw_digest(comparison)
        final_args = Namespace(libraries=numbers, demux_root=str(demux), candidate_root=common["candidate_root"],
                    decisions_root=args.output_root, workers=workers, evidence_mode=mode,
                    candidate_axis_root=branches["axis"], frozen_ambient_root=branches["controlled"],
                    four_arm_root=branches["four_arm"], review_input=review,
                    auto_apply=source["auto_apply"], checkpoint_only=False, run_id=f"ploidy-refresh-{key[:12]}",
                    figure_root=str(out / "plots"), refresh_changed_ambient_scope=skipped)
        contract = input_contract(args.output_root, numbers, mode, demux, common["candidate_root"],
                    candidate_axis_root=branches["axis"], frozen_ambient_root=branches["controlled"],
                    four_arm_root=branches["four_arm"], review_input=review,
                    auto_apply=source["auto_apply"], _verified_source=source)
        contract.update(ploidy_refresh_key=key, ploidy_refresh_source_sha256=pin,
                        ambient_libraries_with_changed_inputs=sorted(skipped))
        if cutoff is not None:
            contract["release_nn_tetraploid_min"] = cutoff
        contract["files"].update(files)
        if skipped:
            print("Previous ambient comparisons have changed input populations in " + ", ".join(sorted(skipped)), flush=True)
        def validate(g):
            validation = Namespace(**common, decisions_root=args.output_root, output_root=str(out / "validation"),
                                   final_root=str(g), figure_root=str(out / "plots"))
            if _validate_main(validation):
                raise ValueError(f"Refreshed canonical validation failed. See {out / 'validation/validation_failures.tsv'}")
            if published_receipt(old)[1] != pin:
                raise ValueError("Original identity publication changed during refresh")

        with owned_lock(out / "aggregate"), release_stage(out / "aggregate", inherit=False, decisions_root=args.output_root,
                                     before_publish=validate, verified_branch_receipt=generation / "aggregate" / RECEIPT) as stage:
            final_args.output_root = str(stage)
            with tempfile.TemporaryDirectory(dir=os.environ.get("SLURM_TMPDIR"), prefix="identity-ploidy-") as work:
                _finalize_main(final_args, Path(work))
            from ploidy_refresh_assessment import carry_assessments
            carry_assessments(generation, stage, numbers, old / "candidates", out / "candidates", workers, out / "plots")
            validate_final_exports(stage, numbers)
            set_stage_source(stage, contract)
        if not _validated(out, key, pin, numbers, mode, require_mt, cutoff):
            raise ValueError("Refreshed identity release did not acquire a matching validation receipt")
        print(f"Validated refreshed canonical assignments: {out / 'aggregate/identity_assignments.tsv.gz'}", flush=True)


def _review_path(source, generation):
    # The ordinary release producer records every explicit review as a source
    # file. Inspect headers only for the small number of non-standard TSV inputs.
    summary = generation / "aggregate/identity_reconciliation_run_summary.tsv"
    counts = [int(row["review_records_present"]) for row in iter_tsv(str(summary))
              if row.get("library", "").upper() == "ALL"]
    if len(counts) != 1:
        raise ValueError(f"Could not verify published review count: {summary}")
    if not counts[0]:
        return ""
    from identity_reconciliation import _final_review_input
    from identity_reconciliation_common import open_text
    options = []
    for name in source["files"]:
        path = Path(name)
        if not path.is_file() or path.suffix not in (".gz", ".tsv", ".txt", ".csv"):
            continue
        with open_text(str(path)) as stream:
            header = stream.readline().rstrip("\r\n").split("\t")
        if "review_disposition" in header and "review_evidence_sha256" in header:
            if len(_final_review_input(name)) == counts[0]:
                options.append(name)
    if len(options) != 1:
        raise ValueError(f"Cannot uniquely recover the signed review table of this release: {options}")
    return options[0]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-root", required=True)
    p.add_argument("--expected-release-sha256", required=True)
    p.add_argument("--refresh-ploidy-key", required=True)
    p.add_argument("--refresh-ploidy-root", required=True)
    p.add_argument("--demux-root", required=True)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--nn-homotypic-threshold", type=float)
    a = p.parse_args()
    run(a.source_root, a.expected_release_sha256, a.refresh_ploidy_key, a.refresh_ploidy_root,
        a.demux_root, a.workers, a.nn_homotypic_threshold)
