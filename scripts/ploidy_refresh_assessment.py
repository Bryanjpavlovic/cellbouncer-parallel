"""Reuse released Brier comparisons only for the same endpoints and scoring menu."""
from argparse import Namespace
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby
import json
from pathlib import Path

from evidence_files import atomic_json, json_digest, persistent_stamp, raw_digest
from final_identity_assessment import (
    ASSESSMENT_FIELDS, AUDIT_FIELDS, MANIFEST_FIELDS, SCHEMA, assessment_menu, genotype,
    join_assessment_tables, ledger_index, ledger_path, rows_of, writer,
)
from identity_release_receipts import RECEIPT, unavailable_replayed_assessment


def _menu_digests(library, path, states):
    """Bind the rows the native assessment would receive, including missing-menu fallback."""
    result = {}
    def signature(barcode, group):
        exact = assessment_menu(library, barcode, group, states[barcode])
        return json_digest([[row.get(field, "") for field in MANIFEST_FIELDS] for row in exact])
    for barcode, group in groupby(rows_of(path), lambda row: row["barcode"]):
        if barcode in result or barcode not in states:
            raise ValueError(f"Repeated or unknown candidate group for {library}/{barcode}")
        result[barcode] = signature(barcode, group)
    for barcode in states.keys() - result.keys():
        result[barcode] = signature(barcode, ())
    return result


def _carry_library(task):
    library, previous, current, source, stage, old_candidates, new_candidates, published = task
    if previous.keys() != current.keys():
        raise ValueError(f"Refresh changed the assessed cell universe for {library}")
    name = f"{library}.final_identity_assessment.tsv.gz"
    alternatives = f"{library}.final_identity_alternatives.tsv.gz"
    reasons, statuses = Counter(), Counter()
    prior = {}
    if published:
        for row in rows_of(source / name):
            barcode = row["barcode"]
            if row["library"] != library or barcode in prior:
                raise ValueError(f"Repeated or misplaced assessment row: {library}/{barcode}")
            prior[barcode] = row
        if prior.keys() != current.keys():
            raise ValueError(f"Incomplete authenticated assessment for {library}")
        candidate_name = f"{library}.identity_candidates.tsv.gz"
        old_menu = _menu_digests(library, old_candidates / candidate_name, previous)
        new_menu = _menu_digests(library, new_candidates / candidate_name, current)
    retained = set()
    with writer(stage / name, ["library", "barcode", *ASSESSMENT_FIELDS]) as out:
        for barcode, state in current.items():
            final = state["final_assignment"]
            prior_row = prior.get(barcode)
            if prior_row is None:
                reason = "source_assessment_absent"
            elif previous[barcode] != state or genotype(prior_row["assessment_final_assignment"]) != final:
                reason = "assessment_endpoints_changed"
            elif old_menu[barcode] != new_menu[barcode]:
                reason = "assessment_candidate_menu_changed"
            else:
                reason = "retained"
            reasons[reason] += 1
            if reason == "retained":
                row = prior_row
                retained.add(barcode)
            else:
                row = unavailable_replayed_assessment(final)
                message = {"source_assessment_absent": "The source release has no measured assessment for this cell",
                           "assessment_endpoints_changed": "The source assessment compares different assignment endpoints",
                           "assessment_candidate_menu_changed": "The source assessment compared a different candidate menu"}[reason]
                row.update(assessment_reason=message, identity_limitations=message, library=library, barcode=barcode)
            statuses[row["assessment_status"]] += 1
            out.writerow(row)
    with writer(stage / alternatives, AUDIT_FIELDS) as out:
        if published:
            for row in rows_of(source / alternatives):
                barcode = row["barcode"]
                if barcode not in current or row["library"] != library:
                    raise ValueError(f"Unknown source alternative for {library}/{barcode}")
                if barcode in retained:
                    if genotype(row["assessment_final_assignment"]) != current[barcode]["final_assignment"]:
                        raise ValueError(f"Source alternative has a different endpoint for {library}/{barcode}")
                    out.writerow(row)
    summary = {"library":library, "n_cells":len(current), "n_available":statuses["AVAILABLE"],
               "n_partial":statuses["PARTIAL"], "n_unavailable":statuses["UNAVAILABLE"], "schema_version":SCHEMA}
    return summary, reasons


def carry_assessments(generation, stage, libraries, old_candidates, new_candidates, workers, figures):
    """Operate inside the worker's locked, authenticated input and private output generation."""
    source, stage = Path(generation) / "aggregate", Path(stage)
    receipt = json.loads((source / RECEIPT).read_bytes())
    products = receipt["products"]
    order = [f"lib{n}" for n in libraries]
    previous, _ = ledger_index(ledger_path(source), order)
    current, full = ledger_index(ledger_path(stage), order)
    old_candidates, new_candidates = Path(old_candidates), Path(new_candidates)
    manifest = json.loads((generation / "decisions/reconciliation_manifest.json").read_bytes())
    measurements = manifest["input_generations"]["measurements"]
    tasks = []
    for lib in order:
        names = [f"aggregate/{lib}.final_identity_{kind}.tsv.gz" for kind in ("assessment", "alternatives")]
        membership = [name in products for name in names]
        if any(membership) and not all(membership):
            raise ValueError(f"Source release has incomplete assessment products for {lib}")
        if all(membership):
            candidate = old_candidates / f"{lib}.identity_candidates.tsv.gz"
            if measurements.get(str(candidate)) != persistent_stamp(candidate):
                raise ValueError(f"Original assessment candidates differ from the decision evidence at {candidate}")
        tasks.append((lib, previous[lib], current[lib], source, stage, old_candidates, new_candidates, all(membership)))
    if workers == 1:
        results = list(map(_carry_library, tasks))
    else:
        with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
            results = list(pool.map(_carry_library, tasks))
    counts = ["retained", "assessment_endpoints_changed", "assessment_candidate_menu_changed", "source_assessment_absent"]
    summary = []
    with writer(stage / "identity_ploidy_refresh_assessment_reuse.tsv", ["library", *counts]) as report:
        for metrics, reasons in results:
            summary.append(metrics)
            report.writerow(dict(library=metrics["library"], **{key: reasons[key] for key in counts}))
            print(f"{metrics['library']}: Brier assessment reuse {dict(reasons)}", flush=True)
    args = Namespace(figure_root=str(figures) if figures else None)
    join_assessment_tables(args, ledger_path(stage), stage, order, full, summary)
    # A carried summary is not a newly fitted native worker. Keep its projection
    # available without claiming there are new row-level score generations.
    prior = (json.loads((source / "final_identity_assessment_inputs.json").read_bytes())
             if "aggregate/final_identity_assessment_inputs.json" in products else {})
    atomic_json(stage / "final_identity_assessment_inputs.json", {
        "version":1, "workers":{}, "scores":{}, "locations":{}, "weights":prior.get("weights"),
        "method_version":prior.get("method_version"), "source_receipt":str(source / RECEIPT),
        "source_receipt_sha256":raw_digest(source / RECEIPT), "assignment_projections":args.assignment_projections,
        "projection_ledger_stamp":persistent_stamp(ledger_path(stage)),
        "reuse_method":"same_signed_endpoints_and_native_candidates_v1",
    })
