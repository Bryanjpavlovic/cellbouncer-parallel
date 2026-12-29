#!/usr/bin/env python3
"""Report the occupancy and culture-origin evidence recorded during reconciliation."""
import argparse
from collections import Counter
import csv
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZIP_DEFLATED

from identity_reconciliation_common import clean, open_text, parse_library_spec
from identity_release_receipts import LEDGER, RECEIPT, fingerprint
from occupancy_diploid_origin import SOURCE_FIELDS
from occupancy_empirical import (COVERAGE_FIELDS, EMPIRICAL_FIELDS, count_reference_coverage,
                                 pair_endpoints, reference_coverage_text)
from occupancy_population import CONTROL_SOURCE_FIELDS, POPULATION_FIELDS

ZIP_NAME = "occupancy_case_and_diploid_origins.zip"
CASE_FIELDS = (
    "library", "barcode", "original_demux_assignment", "original_demux_type", "current_refined_assignment",
    "proposed_donor_genotype", "reconciled_donor_genotype", "current_occupancy_status", "occupancy_resolution_status",
    "current_physical_state", "proposed_physical_state", "reconciled_droplet_state", "reconciled_biological_ploidy",
    "reconciled_uid", "uid_resolution_status", "final_action", "decision_reason_codes", "decision_reason",
    "rna_identity_evidence_state", "rna_best_identity", "nuclear_delta_ll", "nuclear_informative_depth",
    "atac_identity_evidence_state", "atac_best_identity", "atac_delta_ll", "atac_informative_depth",
    "nn_prob_tetraploid", "nn_qc_pass", "nn_ploidy_call", "explicit_multiplet_evidence",
    *CONTROL_SOURCE_FIELDS, "empirical_mt", "empirical_parent_species", "mt_alternative_status",
    "mt_evidence_tier", "mt_sites_used", "mt_molecules_used", "mt_consumer_reason", "competing_technical_state",
    *POPULATION_FIELDS, *EMPIRICAL_FIELDS,
    *("current_" + field for field in (*POPULATION_FIELDS, *EMPIRICAL_FIELDS)),
)
FINAL_FIELDS = ("library", "barcode", "final_assignment", "final_occupancy_status", "reconciled_droplet_state",
                "uid_or_uid_set", "uid_resolution_status", "review_reasons", "downstream_release_status",
                "downstream_exclusion_reason", "diploid_origin", "origin_basis")
UNRECORDED = "NOT_RECORDED"


def writer(handle, fields):
    table = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore",
                           restval=UNRECORDED)
    table.writeheader()
    return table


def selected_summary(source, dest, libraries):
    with source.open(newline="") as handle, dest.open("w", newline="") as output:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "library" not in reader.fieldnames:
            raise ValueError(f"Invalid capture summary: {source}")
        table = writer(output, reader.fieldnames)
        table.writerows(row for row in reader if row["library"] in libraries)


def final_source(root, libraries, decision_hashes):
    """Pin and authenticate just the published ledger and its recorded decision ancestry."""
    pointer = root / "aggregate" / RECEIPT
    if not pointer.is_file():
        return None, "NO_FINAL_RELEASE_RECEIPT"
    receipt = pointer.resolve(strict=True)
    record = json.loads(receipt.read_text())
    source = record["source"]
    recorded_libs = {f"lib{n}" for n in source["libraries"]}
    if not libraries <= recorded_libs:
        return None, "FINAL_RELEASE_DOES_NOT_COVER_SELECTION"
    # Recorded workspaces may have been relocated. Compare the bytes of the
    # current capture decisions and their experiment manifest to the original.
    recorded_root = Path(source["decisions"])
    if any(source["files"].get(str(recorded_root / name)) != digest for name, digest in decision_hashes.items()):
        return None, "FINAL_RELEASE_FROM_DIFFERENT_DECISIONS"
    ledger = receipt.parent / LEDGER
    digest = record["products"].get("aggregate/" + LEDGER)
    if not digest or fingerprint(ledger) != digest:
        raise ValueError(f"Published final ledger fails its receipt: {ledger}")
    return ledger, "MATCHED_RECORDED_RELEASE"


def run(args):
    libraries = {f"lib{n}" for n in parse_library_spec(args.libraries)}
    root = args.identity_root
    decisions = root / "decisions"
    manifest_path = decisions / "reconciliation_manifest.json"
    paths = {lib: decisions / f"{lib}.reconciled_cells.tsv.gz" for lib in libraries}
    summaries = ("diploid_origin_summary.tsv", "fusion_culture_composition.tsv")
    inputs = [manifest_path, *paths.values(), *(decisions / n for n in summaries)]
    hashes = {p.name: fingerprint(p) for p in inputs}
    if not all(hashes.values()):
        raise ValueError("One or more selected decision or culture-summary files are unavailable")
    # The reconciler removes its manifest before publishing tables and replaces
    # it last. Bind the parsed manifest to the same before/after content check.
    manifest = json.loads(manifest_path.read_text())
    if not libraries or not libraries <= {f"lib{str(n).removeprefix('lib')}" for n in manifest["libraries"]}:
        raise ValueError("Decision generation does not cover requested libraries")
    final, final_status = final_source(root, libraries, {p.name: hashes[p.name] for p in [manifest_path, *paths.values()]})
    counts, reasons = {}, {}
    args.output_root.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_root) as tmp:
        folder = Path(tmp)
        with (folder / "cases.tsv").open("w", newline="") as pairs, (folder / "diploid_origins.tsv").open("w", newline="") as origins:
            pair_table = writer(pairs, CASE_FIELDS)
            origin_table = writer(origins, ["library", "barcode", *SOURCE_FIELDS])
            for lib in sorted(libraries, key=lambda v: int(v[3:])):
                counts[lib] = Counter(dict.fromkeys(COVERAGE_FIELDS, 0))
                reasons[lib] = Counter()
                with open_text(str(paths[lib]), "rt") as handle:
                    reader = csv.DictReader(handle, delimiter="\t")
                    if not {"library", "barcode", "original_demux_assignment", "proposed_donor_genotype"} <= set(reader.fieldnames or ()):
                        raise ValueError(f"Missing reconciliation key or endpoints in {paths[lib]}")
                    has_ranks = all(prefix + field in reader.fieldnames for prefix in ("", "current_")
                                    for field in EMPIRICAL_FIELDS)
                    for row in reader:
                        if row["library"] != lib or not row["barcode"]:
                            raise ValueError(f"Invalid capture key in {paths[lib]}")
                        count_reference_coverage(counts[lib], row, reasons[lib])
                        if any(pair_endpoints(row)):
                            pair_table.writerow(row)
                        if clean(row.get("diploid_origin_donor")):
                            origin_table.writerow(row)
                    if not has_ranks:
                        for field in COVERAGE_FIELDS[2:]:
                            counts[lib][field] = UNRECORDED
        with (folder / "library_counts.tsv").open("w", newline="") as handle:
            table = writer(handle, ("library", *COVERAGE_FIELDS))
            table.writerows(dict(library=lib, **values) for lib, values in counts.items())
        for name in summaries:
            selected_summary(decisions / name, folder / name, libraries)
        with (folder / "final_states.tsv").open("w", newline="") as handle:
            table = writer(handle, FINAL_FIELDS)
            if final:
                with open_text(str(final), "rt") as src:
                    for row in csv.DictReader(src, delimiter="\t"):
                        if row["library"] in libraries:
                            table.writerow(row)
        report = ["# Recorded occupancy and diploid origins", ""]
        for lib, values in counts.items():
            report.append(f"**{lib}**  " + (reference_coverage_text(values, reasons[lib]) if values[COVERAGE_FIELDS[2]] != UNRECORDED
                          else f"{values['ledger_rows']} decision rows. Empirical comparison coverage was not recorded."))
            report.append("")
        report += ["Each row in cases.tsv copies one barcode's recorded endpoints, same-GEM leave-one-out parental counts, NN, mitochondrial and upstream doublet observations. Reference tests and their denominators are saved with the endpoint. Culture origin, fluoro UMIs and RNA depth come from the same decisions. Positive shared fluoro can include ambient RNA. Zero counts can reflect silencing or sampling. The feature cannot identify either marker arm.",
                   "", f"Final-release source: {final_status}. final_states.tsv contains the published assignments, eligibility and UIDs when that release matches the decisions.", ""]
        (folder / "RESULTS.md").write_text("\n".join(report) + "\n")
        provenance = {"libraries": sorted(libraries), "decision_and_summary_sha256": hashes,
                      "physical_method": manifest.get("physical_adjudication_method", UNRECORDED),
                      "reference_policy": manifest.get("occupancy_reference_policy", UNRECORDED),
                      "local_parent_min_cells": manifest.get("local_diploid_population_min_cells", UNRECORDED),
                      "local_parent_min_nn_diploid": manifest.get("local_diploid_population_min_nn_diploid", UNRECORDED),
                      "final_release_status": final_status, "final_ledger": str(final) if final else None,
                      "final_ledger_sha256": fingerprint(final) if final else None}
        (folder / "provenance.json").write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
        if hashes != {p.name: fingerprint(p) for p in inputs}:
            raise ValueError("Selected decisions changed while writing the report")
        members = sorted(folder.iterdir())
        with ZipFile(folder / ZIP_NAME, "w", ZIP_DEFLATED) as archive:
            for file in members:
                archive.write(file, file.name)
        os.replace(folder / ZIP_NAME, args.output_root / ZIP_NAME)
    print(f"Published {args.output_root / ZIP_NAME}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--identity-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--libraries", nargs="+", required=True)
    # Installed callers used to pass raw inputs for a second scientific interpretation.
    for name in ("aggregate-root", "mt-panel", "panel-metadata", "joint-doublet-root", "mapping-input-root",
                 "atac-mapping-root", "ploidy-h5ad", "culture-workbook", "cluster-column", "ploidy-root",
                 "audit-root", "atac-refresh-root"):
        parser.add_argument("--" + name, help=argparse.SUPPRESS)
    run(parser.parse_args())
