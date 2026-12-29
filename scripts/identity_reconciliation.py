#!/usr/bin/env python3
"""CellBouncer identity-reconciliation command line.

Subcommands keep the SLURM stages independent without deploying a separate
Python executable for every small operation. Ambient RNA remains a nuisance
term rather than an identity evidence channel. Decision thresholds are versioned in
identity_reconciliation_common.py rather than a separate YAML file.
"""
from __future__ import annotations

import sys
from identity_replay_context import active as _saved_replay, policy as _replay_policy


# -----------------------------------------------------------------------------
# metadata
# -----------------------------------------------------------------------------

import argparse
import bisect
import csv
import gzip
import json
import math
import os
import multiprocessing
import pickle
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import partial
from tempfile import TemporaryDirectory, TemporaryFile
from time import monotonic
import re
import statistics
from collections import Counter, defaultdict
from contextlib import ExitStack
from datetime import datetime, timezone
from itertools import chain, groupby, tee
from pathlib import Path
from typing import Dict, List, Tuple
from identity_measured_endpoint import MEASURED_ENDPOINT_FIELDS

from occupancy_population import (
    CapturePopulations, HELD_STATUSES, HOMOTET_CONFOUND, PAIR_CONFOUND, POPULATION_FIELDS,
    POPULATION_RULE, UNMEASURED, frozen_evidence, adjudicate_endpoints, capture_barcode_key, callable_diploid_donors, CONTROL_SOURCE_FIELDS, nn_call_agrees,
)

from occupancy_empirical import (
    EMPIRICAL_DOUBLET, EMPIRICAL_FIELDS, EMPIRICAL_FUSION, REFERENCE_POLICY,
    EmpiricalOccupancy, assay_support, count_reference_coverage, empirical_mt_contrast,
    reference_coverage_text,
)

OCCUPANCY_FIELDS = (*POPULATION_FIELDS, *EMPIRICAL_FIELDS)

from identity_reconciliation_common import (
    EMPIRICAL_DOUBLET_ACTION, measured_doublet_proposal, confirmed_doublet_proposal,
    ASSIGNMENT_STATUSES, ASSIGNMENT_STATUS_APPLIED, ASSIGNMENT_STATUS_FINE,
    ASSIGNMENT_STATUS_REVIEW, DOWNSTREAM_SAFE_ASSIGNMENT_FIELDS,
    SCHEMA_VERSION, THREE_STATE_ASSIGNMENT_FIELDS, canonical_genotype,
    canonical_uid_set, clean, derive_downstream_safe_assignment,
    derive_three_state_assignment, RETENTION_FIELDS, RULED_OUT_DONOR_RELEASE, published_retention_incumbent, release_masks_single_uid,
    DEMUX_BASELINE_RETENTION, POPULATION_RELEASE_FIELDS, _release_comparison, _reason_tokens,
    _review_dispositions, _three_state_review_reason, retention_incumbent, direct_release_endpoint,
    format_value, iter_tsv, json_dump_atomic,
    natural_key, reconciliation_action_class, sha256_file,
    write_headerless_tsv, write_tsv,
)

EXPECTED_FIELDS = [
    "library", "canonical_genotype", "donor_components", "expected_ploidy_class",
    "n_metadata_rows", "uid_candidate_count", "uid_candidates", "reconciled_uid",
    "uid_resolution_status", "uid_resolution_basis", "uid_resolution_scope",
    "uid_member_details", "fz_batches", "corrected_fzgrps", "line_labels", "source_sheets",
]
UID_MEMBER_FIELDS = [
    "library", "uid_resolution_scope", "canonical_genotype", "uid", "ordered_wgs_key",
    "ordered_line_label", "denotion_r1", "fz_batch", "corrected_fzgrp", "source_sheet", "source_row",
]
WARNING_FIELDS = ["library", "canonical_genotype", "warning", "detail", "source_sheet", "source_row"]
GLOBAL_LINE_FIELDS = [
    "canonical_genotype", "donor_components", "biological_ploidy_class",
    "n_line_meta_rows", "uid_candidates", "line_labels", "fz_batches",
    "corrected_fzgrps", "source_sheet", "source_workbook_sha256",
]
GLOBAL_DONOR_FIELDS = [
    "donor_id", "n_global_biological_lines", "global_biological_lines",
    "source_sheet", "source_workbook_sha256",
]


def metadata_parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xlsx", required=True)
    p.add_argument("--panel-metadata", required=True)
    p.add_argument("--output-root", required=True)
    return p.parse_args()


def norm_col(df, *names):
    by = {re.sub(r"[^a-z0-9]", "", str(c).lower()): c for c in df.columns}
    for name in names:
        k = re.sub(r"[^a-z0-9]", "", name.lower())
        if k in by:
            return by[k]
    return None


def text(v):
    try:
        import pandas as pd
        if pd.isna(v):
            return ""
    except Exception:
        pass
    return clean(v)


def row_value(row, *names):
    for name in names:
        if name in row.index:
            v = text(row[name])
            if v:
                return v
    return ""


def build_aliases(convert, convert_extra):
    label_col = norm_col(convert, "Library", "library_label", "line")
    vcf_col = norm_col(convert, "VCF_ID", "vcf_id", "canonical_vcf_id")
    if not label_col or not vcf_col:
        raise SystemExit("convert sheet requires Library and VCF_ID columns")
    aliases: Dict[str, str] = {}
    sources: Dict[str, str] = {}
    supplemental = defaultdict(set)
    spsx_col = norm_col(convert, "SPSX", "spsx")
    spsx: Dict[str, str] = {}
    for _, row in convert.iterrows():
        label = text(row[label_col]); vcf = text(row[vcf_col])
        if label and vcf:
            aliases[label] = vcf; aliases.setdefault(vcf, vcf); sources[label] = "convert"
            if spsx_col:
                spsx[label] = text(row[spsx_col])
    if convert_extra is not None:
        ex_label = norm_col(convert_extra, "Library", "library_label", "line")
        ex_vcf = norm_col(convert_extra, "VCF_ID", "vcf_id", "canonical_vcf_id")
        if ex_label and ex_vcf:
            for _, row in convert_extra.iterrows():
                label = text(row[ex_label]); vcf = text(row[ex_vcf])
                if not label or not vcf:
                    continue
                if label not in aliases:
                    aliases[label] = vcf; sources[label] = "convert_extra"
                elif aliases[label] != vcf:
                    supplemental[label].add(vcf)
                aliases.setdefault(vcf, aliases.get(label, vcf))
    return aliases, sources, supplemental, spsx


def load_panel_ids(path: str):
    import csv
    ids = set()
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames:
            id_col = None
            for c in reader.fieldnames:
                if re.sub(r"[^a-z0-9]", "", c.lower()) in {"individ", "vcfid", "sample", "id"}:
                    id_col = c; break
            id_col = id_col or reader.fieldnames[0]
            for row in reader:
                v = clean(row.get(id_col))
                if v: ids.add(v)
    return ids


def infer_libnum(value: str):
    m = re.search(r"(?:lib|RNA[_-]?)(\d+)$", clean(value), re.I)
    if m: return int(m.group(1))
    if clean(value).isdigit(): return int(clean(value))
    return None


def canonical_from_metadata(raw: str, aliases: Dict[str, str]):
    parts = [clean(x) for x in re.split(r"[+x]", clean(raw)) if clean(x)]
    mapped = []
    missing = []
    for part in parts:
        if part in aliases:
            mapped.append(aliases[part])
        elif part in aliases.values():
            mapped.append(part)
        else:
            missing.append(part); mapped.append(part)
    return canonical_genotype("+".join(mapped)), missing


def metadata_main():
    args = metadata_parse_args()
    try:
        import pandas as pd
    except ImportError as exc:
        raise SystemExit("pandas/openpyxl are required") from exc

    xls = pd.ExcelFile(args.xlsx)
    required = {"convert", "libs", "Multiome3Prime10X", "2025_LineMeta", "LibUID"}
    missing_sheets = sorted(required - set(xls.sheet_names))
    if missing_sheets:
        raise SystemExit("missing required workbook sheet(s): " + ", ".join(missing_sheets))
    convert = pd.read_excel(args.xlsx, sheet_name="convert", dtype=str)
    convert_extra = pd.read_excel(args.xlsx, sheet_name="convert_extra", dtype=str) if "convert_extra" in xls.sheet_names else None
    libs = pd.read_excel(args.xlsx, sheet_name="libs", dtype=str)
    multi = pd.read_excel(args.xlsx, sheet_name="Multiome3Prime10X", dtype=str)
    line_meta = pd.read_excel(args.xlsx, sheet_name="2025_LineMeta", dtype=str)
    libuid = pd.read_excel(args.xlsx, sheet_name="LibUID", dtype=str)

    aliases, alias_sources, supplemental, spsx = build_aliases(convert, convert_extra)
    panel_ids = load_panel_ids(args.panel_metadata)
    out = Path(args.output_root); out.mkdir(parents=True, exist_ok=True)
    workbook_hash = sha256_file(args.xlsx)
    warnings: List[dict] = []

    alias_rows = []
    for label in sorted(alias_sources):
        canonical = aliases[label]
        eq = sorted(supplemental.get(label, set()))
        alias_rows.append({
            "library_label": label, "canonical_vcf_id": canonical, "spsx": spsx.get(label, ""),
            "canonical_source": alias_sources[label],
            "equivalent_or_reporter_vcf_ids": ",".join([canonical] + eq),
            "noncanonical_equivalent_ids": ",".join(eq),
            "resolution_note": "SUPPLEMENTAL_EQUIVALENT_PRESENT" if eq else "UNAMBIGUOUS",
            "source_workbook_sha256": workbook_hash,
        })
    write_tsv(str(out / "donor_aliases.tsv"), alias_rows, [
        "library_label", "canonical_vcf_id", "spsx", "canonical_source",
        "equivalent_or_reporter_vcf_ids", "noncanonical_equivalent_ids", "resolution_note",
        "source_workbook_sha256",
    ])

    # Global biological-state universe.  2025_LineMeta answers a different
    # question from LibUID/libs: did this exact biological line ever exist
    # anywhere in the project?  Unconstrained demux hypotheses must pass this
    # whitelist before they can become biological single-cell candidates.
    lm_wgs = norm_col(line_meta, "WGS_Key", "wgskey", "genotype")
    if not lm_wgs:
        raise SystemExit("2025_LineMeta requires WGS_Key")
    lm_uid = norm_col(line_meta, "UID", "uid")
    lm_den = norm_col(line_meta, "DenotionR1", "denotion", "line")
    lm_fz = norm_col(line_meta, "FzBatch", "fz_batch")
    lm_grp = norm_col(line_meta, "CorrectedFZGRP", "corrected_fzgrp")
    global_members = defaultdict(list)
    for idx, row in line_meta.iterrows():
        raw = text(row[lm_wgs])
        if not raw:
            continue
        genotype, missing = canonical_from_metadata(raw, aliases)
        if not genotype:
            continue
        global_members[genotype].append({
            "uid": text(row[lm_uid]) if lm_uid else "",
            "line_label": text(row[lm_den]) if lm_den else "",
            "fz_batch": text(row[lm_fz]) if lm_fz else "",
            "corrected_fzgrp": text(row[lm_grp]) if lm_grp else "",
            "source_row": idx + 2,
        })
        for token in missing:
            warnings.append({
                "library": "GLOBAL", "canonical_genotype": genotype,
                "warning": "MISSING_DONOR_ALIAS", "detail": token,
                "source_sheet": "2025_LineMeta", "source_row": idx + 2,
            })

    global_line_rows = []
    donor_to_lines = defaultdict(set)
    for genotype in sorted(global_members):
        members_here = global_members[genotype]
        comps = [x for x in genotype.split("+") if x]
        if len(comps) == 1:
            ploidy = "DIPLOID"
        elif len(comps) == 2 and len(set(comps)) == 1:
            ploidy = "HOMOTYPIC_TETRAPLOID"
        elif len(comps) == 2:
            ploidy = "HETEROTYPIC_TETRAPLOID"
        else:
            ploidy = "OTHER"
        global_line_rows.append({
            "canonical_genotype": genotype,
            "donor_components": ",".join(comps),
            "biological_ploidy_class": ploidy,
            "n_line_meta_rows": len(members_here),
            "uid_candidates": canonical_uid_set(m["uid"] for m in members_here),
            "line_labels": "|".join(sorted({m["line_label"] for m in members_here if m["line_label"]})),
            "fz_batches": canonical_uid_set(m["fz_batch"] for m in members_here),
            "corrected_fzgrps": canonical_uid_set(m["corrected_fzgrp"] for m in members_here),
            "source_sheet": "2025_LineMeta",
            "source_workbook_sha256": workbook_hash,
        })
        for donor in comps:
            donor_to_lines[donor].add(genotype)

    global_donor_rows = [
        {
            "donor_id": donor,
            "n_global_biological_lines": len(lines),
            "global_biological_lines": "|".join(sorted(lines)),
            "source_sheet": "2025_LineMeta",
            "source_workbook_sha256": workbook_hash,
        }
        for donor, lines in sorted(donor_to_lines.items())
    ]
    write_tsv(str(out / "global_biological_lines.tsv"), global_line_rows, GLOBAL_LINE_FIELDS)
    write_tsv(str(out / "global_donors.tsv"), global_donor_rows, GLOBAL_DONOR_FIELDS)

    # Expected genotypes from libs. This establishes library presence even when no UID row exists.
    lib_col = norm_col(libs, "lib", "library", "LibNum")
    line_col = norm_col(libs, "line", "Line", "WGS_Key")
    if not lib_col or not line_col:
        raise SystemExit("libs sheet requires lib and line columns")
    expected = defaultdict(set)
    for idx, row in libs.iterrows():
        n = infer_libnum(text(row[lib_col])); raw = text(row[line_col])
        if n is None or not raw: continue
        genotype, missing = canonical_from_metadata(raw, aliases)
        if genotype: expected[n].add(genotype)
        for token in missing:
            warnings.append({"library": f"lib{n}", "canonical_genotype": genotype, "warning": "MISSING_DONOR_ALIAS", "detail": token, "source_sheet": "libs", "source_row": idx + 2})

    # Normalize LibUID rows; prefer its library+genotype+UID relation as the physical roster.
    c_libnum = norm_col(libuid, "LibNum", "lib", "library")
    c_libid = norm_col(libuid, "LibID", "CatCoreSampleName", "sample")
    c_wgs = norm_col(libuid, "WGS_Key", "wgskey", "genotype")
    c_uid = norm_col(libuid, "UID", "uid")
    if not c_wgs or not c_uid or (not c_libnum and not c_libid):
        raise SystemExit("LibUID requires LibNum/LibID, WGS_Key, and UID columns")
    c_den = norm_col(libuid, "DenotionR1", "denotion", "line")
    c_fz = norm_col(libuid, "FzBatch", "fz_batch")
    c_grp = norm_col(libuid, "CorrectedFZGRP", "corrected_fzgrp")

    members: List[dict] = []
    grouped = defaultdict(list)
    seen_member = set()
    for idx, row in libuid.iterrows():
        n = infer_libnum(text(row[c_libnum])) if c_libnum else infer_libnum(text(row[c_libid]))
        if n is None: continue
        raw_wgs = text(row[c_wgs]); uid = text(row[c_uid])
        genotype, missing = canonical_from_metadata(raw_wgs, aliases)
        scope = f"library:{n}"
        den = text(row[c_den]) if c_den else ""
        fz = text(row[c_fz]) if c_fz else ""
        grp = text(row[c_grp]) if c_grp else ""
        key = (n, genotype, uid, raw_wgs, den, fz, grp)
        if key in seen_member:
            warnings.append({"library": f"lib{n}", "canonical_genotype": genotype, "warning": "DUPLICATE_METADATA_ROW", "detail": f"UID={uid}", "source_sheet": "LibUID", "source_row": idx + 2})
            continue
        seen_member.add(key)
        member = {
            "library": f"lib{n}", "uid_resolution_scope": scope, "canonical_genotype": genotype,
            "uid": uid, "ordered_wgs_key": raw_wgs, "ordered_line_label": den,
            "denotion_r1": den, "fz_batch": fz, "corrected_fzgrp": grp,
            "source_sheet": "LibUID", "source_row": idx + 2,
        }
        members.append(member); grouped[(n, genotype)].append(member); expected[n].add(genotype)
        for token in missing:
            warnings.append({"library": f"lib{n}", "canonical_genotype": genotype, "warning": "MISSING_DONOR_ALIAS", "detail": token, "source_sheet": "LibUID", "source_row": idx + 2})
        for donor in [x for x in genotype.split("+") if x]:
            if donor not in panel_ids:
                warnings.append({"library": f"lib{n}", "canonical_genotype": genotype, "warning": "DONOR_NOT_IN_NUCLEAR_PANEL", "detail": donor, "source_sheet": "LibUID", "source_row": idx + 2})
        if not uid:
            warnings.append({"library": f"lib{n}", "canonical_genotype": genotype, "warning": "MISSING_UID", "detail": raw_wgs, "source_sheet": "LibUID", "source_row": idx + 2})

    write_tsv(str(out / "library_uid_members.tsv"), members, UID_MEMBER_FIELDS)

    expected_rows = []
    resolution_audit = []
    genotype_to_physical = []
    for n in sorted(expected):
        for genotype in sorted(expected[n]):
            rows = grouped.get((n, genotype), [])
            uids = canonical_uid_set(r["uid"] for r in rows)
            uid_list = [x for x in uids.split("|") if x]
            if not rows:
                status = "NO_LIBRARY_METADATA_MATCH"; basis = "library_metadata"; reconciled = ""
            elif not uid_list:
                status = "MISSING_UID_MAPPING"; basis = "library_metadata"; reconciled = ""
            elif len(uid_list) == 1:
                status = "EXACT_LIBRARY_METADATA_MATCH"; basis = "library_metadata"; reconciled = uids
            else:
                status = "MULTIPLE_EXPECTED_UIDS_SAME_GENOTYPE"; basis = "physical_pool_metadata"; reconciled = uids
            detail = []
            for r in sorted(rows, key=lambda x: natural_key(x["uid"])):
                detail.append({"uid": r["uid"], "ordered_wgs_key": r["ordered_wgs_key"], "line_label": r["ordered_line_label"], "fz_batch": r["fz_batch"], "corrected_fzgrp": r["corrected_fzgrp"]})
            comps = [x for x in genotype.split("+") if x]
            ploidy = "DIPLOID" if len(comps) == 1 else ("HOMOTYPIC_TETRAPLOID" if len(set(comps)) == 1 else "HETEROTYPIC_TETRAPLOID")
            aggregate = {
                "library": f"lib{n}", "canonical_genotype": genotype,
                "donor_components": ",".join(comps), "expected_ploidy_class": ploidy,
                "n_metadata_rows": len(rows), "uid_candidate_count": len(uid_list),
                "uid_candidates": uids, "reconciled_uid": reconciled,
                "uid_resolution_status": status, "uid_resolution_basis": basis,
                "uid_resolution_scope": f"library:{n}",
                "uid_member_details": json.dumps(detail, separators=(",", ":")),
                "fz_batches": canonical_uid_set(r["fz_batch"] for r in rows),
                "corrected_fzgrps": canonical_uid_set(r["corrected_fzgrp"] for r in rows),
                "line_labels": "|".join(sorted({r["ordered_line_label"] for r in rows if r["ordered_line_label"]})),
                "source_sheets": "LibUID" if rows else "libs",
            }
            expected_rows.append(aggregate)
            resolution_audit.append(dict(aggregate))
            if rows:
                genotype_to_physical.append({"canonical_genotype": genotype, "library": f"lib{n}", "uid_resolution_scope": aggregate["uid_resolution_scope"], "uid_candidates": uids, "uid_resolution_status": status})
            else:
                warnings.append({"library": f"lib{n}", "canonical_genotype": genotype, "warning": "NO_LIBRARY_METADATA_MATCH", "detail": "genotype appears in libs but has no LibUID member", "source_sheet": "libs", "source_row": ""})

    write_tsv(str(out / "library_expected_genotypes.tsv"), expected_rows, EXPECTED_FIELDS)
    write_tsv(str(out / "library_resolution_audit.tsv"), resolution_audit, EXPECTED_FIELDS)
    write_tsv(str(out / "genotype_to_physical_lines.tsv"), genotype_to_physical, ["canonical_genotype", "library", "uid_resolution_scope", "uid_candidates", "uid_resolution_status"])
    write_tsv(str(out / "metadata_warnings.tsv"), warnings, WARNING_FIELDS)

    # Preparation relationships are descriptive context only; never broaden UID scope here.
    prep_rows = []
    multi_sample = norm_col(multi, "CatCoreSampleName", "sample", "LibID")
    for idx, row in multi.iterrows():
        lib = infer_libnum(text(row[multi_sample])) if multi_sample else None
        if lib is None: continue
        prep_rows.append({
            "library": f"lib{lib}", "relationship_scope": f"library:{lib}",
            "diff_batch": row_value(row, "DiffBatch"), "seed_batch": row_value(row, "SeedBatch"),
            "treatment_patterning": row_value(row, "Treatment_Patterning"),
            "source_sheet": "Multiome3Prime10X", "source_row": idx + 2,
        })
    write_tsv(str(out / "preparation_relationships.tsv"), prep_rows, ["library", "relationship_scope", "diff_batch", "seed_batch", "treatment_patterning", "source_sheet", "source_row"])

    json_dump_atomic(str(out / "metadata_manifest.json"), {
        "schema_version": SCHEMA_VERSION, "workbook": os.path.abspath(args.xlsx),
        "workbook_sha256": workbook_hash, "panel_metadata": os.path.abspath(args.panel_metadata),
        "panel_metadata_sha256": sha256_file(args.panel_metadata), "libraries": sorted(expected),
        "global_biological_line_source": "2025_LineMeta",
        "n_global_biological_lines": len(global_line_rows),
        "n_global_donors": len(global_donor_rows),
        "ambient_rna_evaluated": False,
    })
    print(f"Wrote identity metadata contract to {out}")
    return 0



# -----------------------------------------------------------------------------
# candidates
# -----------------------------------------------------------------------------

import argparse
import glob
import math
import os
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from identity_reconciliation_common import (
    SCHEMA_VERSION, biological_state, canonical_genotype, clean, donor_components,
    ffloat, parse_library_spec, read_assignments, read_refined_assignments, read_tsv,
    write_tsv,
)

FIELDS = [
    "library", "barcode", "hypothesis_id", "state_notation", "donor_genotype",
    "donor_components", "biological_ploidy", "droplet_state", "droplet_constituents",
    "candidate_origin", "current_state_notation", "current_donor_genotype",
    "expected_genotype_status", "project_genotype_status", "biological_admissibility",
    "physical_resolution_status", "source_identity",
    "replaced_component", "replacement_component", "preserved_partner",
    "candidate_priority", "candidate_generation_notes", "candidate_scope_complete", "schema_version",
]
CANDIDATE_EVENT_FIELDS = ["library", "unexpected_component", "source_identity", "replaced_component", "preserved_partner", "n_cells_nominated", "candidate_origin"]

TECHNICAL_MULTIPLET_FIELDS = [
    "library", "barcode", "technical_hypothesis", "technical_class",
    "donor_composition", "current_donor_genotype", "additional_donor",
    "candidate_origin", "global_biological_status", "demux_type",
    "audit_delta_ll_best_vs_expected", "current_droplet_flag", "quad_pattern_score",
    "identification_status", "native_audit_evidence", "schema_version",
]

CANDIDATE_AUDIT_REQUIRED_FIELDS = [
    "library", "barcode", "event_id", "candidate_raw",
    "candidate_canonical", "candidate_kind", "candidate_components",
    "candidate_source", "candidate_tier", "candidate_rank_within_source",
    "candidate_eligibility", "candidate_set_aside_reason",
    "selected_as_proposal", "selected_for_candidate_axis",
    "axis_endpoint_role", "lower_rank_considered_after_set_aside",
]
CANDIDATE_AUDIT_FIELDS = list(dict.fromkeys(
    CANDIDATE_AUDIT_REQUIRED_FIELDS + FIELDS + TECHNICAL_MULTIPLET_FIELDS
))

DOUBLET_SUMMARY_FIELDS = [
    "library", "status", "eligible_singlet_cells", "usable_doublet_cells",
    "excluded_real_biological_pair_cells", "excluded_unresolvable_doublet_cells",
    "doublet_rate", "input_assignments", "dd_all", "dd_indv", "detail",
]
DOUBLET_PAIR_FIELDS = [
    "library", "donor_pair", "observed_count", "expected_count", "binomial_p",
    "observed_expected_ratio", "doublet_rate",
]


from identity_assay_evidence import choose_alternative, nn_pass, upstream_donor_anchor
from identity_reconciliation_common import published_nn_confidence
from identity_reconciliation_common import derive_assay_adjudication


def _assay_barcode_key(barcode, library=None):
    """Group 1 admits the native bare form. Preserve other explicit GEM groups."""
    return capture_barcode_key(barcode, library)


def _assay_barcode_index(canonical_barcodes, library=None):
    targets = {}
    for barcode in canonical_barcodes:
        key = _assay_barcode_key(barcode, library)
        if key in targets and targets[key] != barcode:
            raise ValueError(f"Ambiguous within-capture barcode alias: {barcode}")
        targets[key] = barcode
    return targets


def _align_assay_barcode_keys(records, canonical_barcodes, library=None):
    targets = _assay_barcode_index(canonical_barcodes, library)
    aligned = {}
    for barcode, value in records.items():
        target = targets.get(_assay_barcode_key(barcode, library))
        if target is None:
            continue
        if target in aligned:
            raise ValueError(f"Duplicate assay barcode after alignment: {target}")
        aligned[target] = value
    return aligned


def _atac_nomination_prefix(root, n):
    if not root:
        return ""
    root = Path(root); lib = f"lib{n}"
    candidates = [root / lib / "demux" / f"{lib}_atac_demuxed",
                  root / "libraries" / lib / "demux" / f"{lib}_atac_demuxed",
                  root / lib / f"{lib}_atac_demuxed",
                  root / "demux" / f"{lib}_atac_demuxed",
                  root / f"{lib}_atac_demuxed",
                  root / lib / "demux_nomito" / f"{lib}_demuxed",
                  root / f"Tet_2025_Multiome-ATAC_{n}" / "demux_nomito" / f"{lib}_demuxed"]
    found = [str(x) for x in candidates if Path(str(x)+".assignments").is_file()]
    if len(found) > 1:
        raise ValueError(f"{lib}: ambiguous ATAC nomination prefixes under {root}: {found}")
    return found[0] if found else ""


def args_parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--libraries", nargs="+", required=True)
    p.add_argument("--demux-root", required=True, help="mapping_output root containing Tet_2025_Multiome-RNA_N")
    p.add_argument("--audit-root", required=True)
    p.add_argument("--refined-root", default="")
    p.add_argument("--nn-root", required=True)
    p.add_argument("--measured-candidate-root",
                   help="Reuse native assay row order and hypothesis IDs for an unchanged genotype set during a ploidy refresh")
    p.add_argument("--metadata-root", required=True)
    p.add_argument("--output-root", required=True)
    p.add_argument("--atac-nominations-root", "--atac-root", default="", help="Current independent ATAC demux products; no RNA-derived nomination substitute")
    p.add_argument("--require-atac-audits", action="store_true",
                   help="Require complete native RNA and ATAC constrained and unconstrained audits")
    p.add_argument("--top-k", type=int, default=5)
    p.add_argument("--max-candidates", type=int, default=12)
    p.add_argument("--nn-homotypic-threshold", type=float, default=0.90)
    return p.parse_args()


def demux_prefix(root: str, n: int) -> str:
    return os.path.join(root, f"Tet_2025_Multiome-RNA_{n}", "demux_nomito", f"lib{n}_demuxed")


def audit_path(root: str, n: int, suffix: str) -> str:
    return os.path.join(root, f"lib{n}", f"lib{n}.{suffix}")


def read_optional_tsv(path: str) -> List[dict]:
    try:
        return read_tsv(path) if path and os.path.isfile(path) else []
    except Exception:
        return []


def read_runnerups(path: str, limit: int) -> dict:
    """Read only each barcode's first K distinct native runners, in native file order."""
    if not path or not os.path.isfile(path) or not limit:
        return {}
    out = defaultdict(dict)
    # A broad audit can contain hundreds of runners per cell. Stream the full
    # gzip, retaining only the native rankings that nomination will consume.
    from identity_reconciliation_common import open_text
    with open_text(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        fields = next(reader, [])
        barcode_col = fields.index("barcode")
        identity_col = fields.index("identity")
        details = {k: fields.index(k) for k in
                   ("rank", "llr_vs_winner", "comparison_state", "selection_resolved",
                    "winner_candidate", "min_margin") if k in fields}
        for row in reader:
            if not row:
                continue
            bc = row[barcode_col].strip()
            if not bc or len(out[bc]) >= limit:
                continue
            ident = canonical_genotype(row[identity_col])
            if ident and ident not in out[bc]:
                out[bc][ident] = {k: row[i] for k, i in details.items()}
    return out


def _unresolved_audit_candidates(path):
    """Native diagnostics keep the leading uncalled alternative outside the runner table."""
    if not path or not os.path.isfile(path):
        return {}
    from identity_reconciliation_common import open_text
    unresolved = {}
    with open_text(path) as fh:
        records = csv.DictReader(fh, delimiter="\t")
        if "selection_resolved" not in (records.fieldnames or ()):
            return {}  # Older RNA diagnostics do not identify unresolved selections.
        for record in records:
            if record["selection_resolved"] == "0":
                barcode = clean(record.get("barcode"))
                if not barcode or barcode in unresolved:
                    raise ValueError(f"{path}: missing or duplicate unresolved barcode {barcode!r}")
                unresolved[barcode] = {
                    k: record[k] for k in ("selection_resolved", "candidate_identity", "min_margin",
                                           "runnerup_comparison_state", "worst_comparison_state",
                                           "missing_comparison_alternatives", "worst_competitor") if k in record}
    return unresolved


def _audit_product_stamps(directory, lib):
    names = ("identity_candidates.tsv.gz", "technical_multiplet_candidates.tsv.gz",
             "identity_candidate_audit.tsv.gz", "target_identity_universe.txt")
    stamps = {}
    for suffix in names:
        name = f"{lib}.{suffix}"
        stat = (Path(directory)/name).stat()
        stamps[name] = [stat.st_ino, stat.st_size, stat.st_mtime_ns]
    return stamps


def _candidate_binding_path(directory, n):
    return Path(directory)/f"lib{n}.atac_audit_inputs.json"


def _rna_audit_stamps(root, lib_num, check_headers=False, modes=("unconstrained", "constrained"), pending_ok=False):
    lib = f"lib{lib_num}"
    directory = Path(root) / lib
    if not pending_ok and (directory / ".rna_audit_publication.json").exists():
        raise ValueError(f"{lib}: RNA audit publication incomplete under {directory}")
    required_columns = {
        "assignments": (),
        "diagnostics.gz": ("barcode", "assignment", "min_margin", "selection_resolved", "candidate_identity"),
        "runner_ups.gz": ("barcode", "rank", "identity", "comparison_state", "selection_resolved"),
    }
    stamps = {}
    for mode in modes:
        for suffix, columns in required_columns.items():
            path = directory / f"{lib}_audit_{mode}.{suffix}"
            if not path.is_file():
                raise FileNotFoundError(f"Missing native RNA posthoc audit: {path}")
            if check_headers and columns:
                with gzip.open(path, "rt") as fh:
                    header = fh.readline().rstrip("\r\n").split("\t")
                missing = set(columns).difference(header)
                if missing:
                    raise ValueError(f"{path}: missing native RNA audit columns {sorted(missing)}")
            info = path.stat()
            stamps[path.name] = [str(path.resolve()), info.st_ino, info.st_size, info.st_mtime_ns]
    return stamps


def rna_native_audits_ready(audit_root, lib_num):
    try:
        _rna_audit_stamps(audit_root, lib_num, check_headers=True)
        return True
    except (OSError, ValueError, EOFError):
        return False


def rna_cached_audit_main():
    """Restore only missing native audit menus using existing RNA counts and production rosters."""
    import fcntl
    import subprocess
    import tempfile
    from swap_audit_prepare import prepare_audit_rosters, audit_demux_commands
    parser = argparse.ArgumentParser(description=rna_cached_audit_main.__doc__)
    parser.add_argument("--library", type=int, required=True)
    parser.add_argument("--audit-root", required=True)
    parser.add_argument("--counts-prefix", required=True)
    parser.add_argument("--expected-pool-metadata", required=True)
    parser.add_argument("--allowed-identities")
    parser.add_argument("--binary", default="demux_parallel")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    lib = f"lib{args.library}"
    directory = Path(args.audit_root) / lib
    directory.mkdir(parents=True, exist_ok=True)
    marker = directory / ".rna_audit_publication.json"
    with (directory / ".rna_audit_repair.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if rna_native_audits_ready(args.audit_root, args.library):
            print(f"Reusing both native RNA audit menus for {lib}")
            return 0
        modes = ("unconstrained", "constrained")
        missing = []
        if marker.exists():
            # Interrupted publication can leave a mixture of generations. Replay the affected menus.
            missing = json.loads(marker.read_text())
            if not missing or not set(missing) <= set(modes):
                raise ValueError(f"Invalid pending RNA audit publication: {marker}")
        for mode in modes:
            try:
                _rna_audit_stamps(args.audit_root, args.library, True, (mode,), pending_ok=True)
            except (OSError, ValueError, EOFError):
                if mode not in missing:
                    missing.append(mode)
        with tempfile.TemporaryDirectory(prefix=".rna-audit-", dir=directory) as work:
            stage = Path(work) / lib
            stage.mkdir()
            _, expected, broad, constrained, _ = prepare_audit_rosters(
                stage, args.counts_prefix + ".samples", args.expected_pool_metadata, args.allowed_identities)
            if not expected.get(lib):
                raise ValueError(f"Missing {lib} in expected pool metadata")
            commands = audit_demux_commands(stage, lib, broad, constrained, args.binary, args.threads)
            for mode, command in zip(modes, commands):
                if mode not in missing:
                    continue
                prefix = stage / f"{lib}_audit_{mode}"
                for suffix in (".counts", ".samples", ".condf"):
                    source = Path(args.counts_prefix + suffix)
                    if suffix != ".condf" or source.is_file():
                        Path(str(prefix) + suffix).symlink_to(source.resolve(strict=True))
                print(f"Rebuilding native RNA {mode} audit for {lib} from {args.counts_prefix}", flush=True)
                subprocess.run(command, check=True)
            _rna_audit_stamps(work, args.library, True, missing)
            for mode in missing:
                if not (stage / f"{lib}_audit_{mode}.summary").is_file():
                    raise ValueError(f"{lib}: missing native {mode} audit summary")
            json_dump_atomic(str(marker), missing)
            for mode in missing:
                for suffix in (".assignments", ".diagnostics.gz", ".runner_ups.gz", ".summary"):
                    name = f"{lib}_audit_{mode}{suffix}"
                    os.replace(stage / name, directory / name)
            marker.unlink()
        _rna_audit_stamps(args.audit_root, args.library, True)
    return 0


def candidate_atac_audits_current(candidate_dir, atac_root, lib_num, rna_audit_root=None):
    """Whether the published candidate products used the current native audits from both assays."""
    try:
        from atac_posthoc import verified_generation
        audit = verified_generation(Path(atac_root)/f"lib{lib_num}"/"posthoc", lib_num)
        with _candidate_binding_path(candidate_dir, lib_num).open() as fh:
            binding = json.load(fh)
        return (binding["schema"] == 3 and binding["audit_generation"] == str(audit)
                and binding["audit_receipt_sha256"] == sha256_file(str(audit/"complete.json"))
                and binding["rna_native_audits"] == _rna_audit_stamps(
                    rna_audit_root or binding["rna_audit_root"], lib_num)
                and binding["candidate_products"] == _audit_product_stamps(candidate_dir, f"lib{lib_num}"))
    except (KeyError, ValueError, TypeError, OSError, RuntimeError, IndexError):
        return False


def publish_candidate_audit_binding(source_dir, dest_dir, lib_num):
    """Called after the candidate publisher moves or reuses all four equivalent tables."""
    with _candidate_binding_path(source_dir, lib_num).open() as fh:
        binding = json.load(fh)
    binding["candidate_products"] = _audit_product_stamps(dest_dir, f"lib{lib_num}")
    json_dump_atomic(str(_candidate_binding_path(dest_dir, lib_num)), binding)


def _atac_audit_nominations(root, n, current, top_k, required):
    if not root:
        if required:
            raise ValueError("--require-atac-audits requires --atac-nominations-root")
        return {}, None
    lib = f"lib{n}"
    source = Path(root)/lib/"posthoc"
    if not required and not (source.exists() or source.is_symlink()):
        return {}, None
    from atac_posthoc import verified_generation
    directory = verified_generation(source, n)
    marker = directory/"complete.json"
    digest = sha256_file(str(marker))
    audits = {}
    for mode in ("unconstrained", "constrained"):
        prefix = str(directory/f"{lib}_audit_{mode}")
        winners = _align_assay_barcode_keys(read_assignments(prefix + ".assignments"), current)
        runners = _align_assay_barcode_keys(read_runnerups(prefix + ".runner_ups.gz", top_k), current)
        unresolved = _align_assay_barcode_keys(_unresolved_audit_candidates(prefix + ".diagnostics.gz"), current)
        audits[mode] = (winners, runners, unresolved)
    return audits, {"schema": 3, "audit_generation": str(directory), "audit_receipt_sha256": digest}


def discover_audit_assignment(libdir: str, lib: str, mode: str) -> str:
    patterns = [
        os.path.join(libdir, f"{lib}_audit_{mode}.assignments"),
        os.path.join(libdir, f"{lib}.audit_{mode}.assignments"),
        os.path.join(libdir, f"*audit_{mode}*.assignments"),
    ]
    for pat in patterns:
        hits = sorted(glob.glob(pat))
        if hits:
            return hits[0]
    return ""


def discover_audit_detail(libdir: str, lib: str, mode: str, suffix: str) -> str:
    patterns = [
        os.path.join(libdir, f"{lib}_audit_{mode}.{suffix}"),
        os.path.join(libdir, f"{lib}.audit_{mode}.{suffix}"),
        os.path.join(libdir, f"*audit_{mode}*.{suffix}"),
    ]
    for pat in patterns:
        hits = sorted(glob.glob(pat))
        if hits:
            return hits[0]
    return ""


def expected_metadata(metadata_root: str):
    rows = read_tsv(os.path.join(metadata_root, "library_expected_genotypes.tsv"))
    by_lib = defaultdict(dict)
    for row in rows:
        lib = clean(row.get("library")); g = canonical_genotype(row.get("canonical_genotype", ""))
        if lib and g:
            by_lib[lib][g] = row
    return by_lib


def project_biological_universe(metadata_root: str) -> Tuple[Set[str], Set[str]]:
    """Return exact biological lines and donor identities from 2025_LineMeta."""
    line_path = os.path.join(metadata_root, "global_biological_lines.tsv")
    donor_path = os.path.join(metadata_root, "global_donors.tsv")
    if not os.path.isfile(line_path) or not os.path.isfile(donor_path):
        raise RuntimeError(
            "identity metadata is missing global_biological_lines.tsv/global_donors.tsv; "
            "rerun IDENTITY_METADATA with the current code"
        )
    lines = {
        canonical_genotype(r.get("canonical_genotype", ""))
        for r in read_tsv(line_path)
        if canonical_genotype(r.get("canonical_genotype", ""))
    }
    donors = {
        clean(r.get("donor_id"))
        for r in read_tsv(donor_path)
        if clean(r.get("donor_id"))
    }
    return lines, donors


def candidate_biological_status(
    genotype: str, expected_here: Mapping[str, dict], global_lines: Set[str], global_donors: Set[str]
) -> Tuple[str, str]:
    """Classify an unconstrained hypothesis against global and library metadata."""
    genotype = canonical_genotype(genotype)
    comps = donor_components(genotype)
    if not comps:
        return "UNKNOWN", "NOT_BIOLOGICALLY_ADMISSIBLE"
    if len(comps) == 1:
        donor = comps[0]
        if donor not in global_donors:
            return "NOT_REAL_GLOBAL_DONOR", "NOT_BIOLOGICALLY_ADMISSIBLE"
        if genotype in expected_here:
            return "GLOBAL_REAL_DONOR_LIBRARY_EXPECTED", "SINGLET_IDENTITY_CANDIDATE"
        return "GLOBAL_REAL_DONOR_LIBRARY_UNEXPECTED", "SINGLET_IDENTITY_CANDIDATE"
    if len(comps) == 2:
        if genotype not in global_lines:
            return "NOT_REAL_GLOBAL_BIOLOGICAL_LINE", "TECHNICAL_MULTIPLET_ONLY"
        if genotype in expected_here:
            return "GLOBAL_REAL_LINE_LIBRARY_EXPECTED", "BIOLOGICAL_SINGLE_CELL_ALLOWED"
        return "GLOBAL_REAL_LINE_LIBRARY_UNEXPECTED", "BIOLOGICAL_SINGLE_CELL_ALLOWED"
    return "NOT_REAL_GLOBAL_BIOLOGICAL_LINE", "TECHNICAL_MULTIPLET_ONLY"


def swap_rows(path: str) -> Dict[str, dict]:
    out = {}
    for row in read_optional_tsv(path):
        bc = clean(row.get("barcode"))
        if bc: out[bc] = row
    return out


def swap_report(path: str) -> dict:
    rows = read_optional_tsv(path)
    return rows[0] if rows else {}


def replace_component(current: str, replacement: str) -> List[Tuple[str, str, str]]:
    """Return (candidate,replaced,preserved) partner-preserving alternatives."""
    comps = donor_components(current)
    repl = clean(replacement)
    if not repl:
        return []
    if len(comps) == 1:
        if comps[0] == repl: return []
        return [(canonical_genotype(repl), comps[0], "")]
    if len(comps) == 2:
        out = []
        for i, old in enumerate(comps):
            if old == repl: continue
            other = comps[1 - i]
            cand = canonical_genotype(f"{repl}+{other}")
            if cand != canonical_genotype(current):
                out.append((cand, old, other))
        return out
    return []


def ploidy_for(genotype: str, homotypic_requested: bool = False) -> str:
    comps = donor_components(genotype)
    if homotypic_requested or (len(comps) == 2 and len(set(comps)) == 1):
        return "TETRAPLOID"
    if len(comps) == 2:
        return "TETRAPLOID"
    return "DIPLOID"


def state_for(genotype: str, homotypic_requested: bool = False) -> str:
    comps = donor_components(genotype)
    if homotypic_requested and len(comps) == 1:
        return f"T[{comps[0]}+{comps[0]}]"
    return biological_state(genotype, "TETRAPLOID" if len(comps) == 2 else "DIPLOID")


def _measured_candidate_slots(path, lib):
    slots = defaultdict(dict)
    for row in iter_tsv(path):
        barcode, genotype, hypothesis = row["barcode"], row["donor_genotype"], row["hypothesis_id"]
        if row["library"] != lib or not (barcode and genotype and hypothesis):
            raise ValueError(f"{path}: invalid measured hypothesis for {lib}/{barcode}")
        menu = slots[barcode]
        if genotype in menu:
            raise ValueError(f"{path}: duplicate measured genotype for {lib}/{barcode}")
        menu[genotype] = hypothesis
    for barcode, menu in slots.items():
        if len(set(menu.values())) != len(menu):
            raise ValueError(f"{path}: duplicate measured hypothesis ID for {lib}/{barcode}")
    return slots


def _candidate_slots(lib, barcode, kept, reference):
    # Selection and biological priority come from the new nominations. Native
    # likelihood tie-breaking uses table order and hypothesis IDs independently.
    if reference and reference.keys() == set(kept):
        priorities = {g: rank for rank, g in enumerate(kept, 1)}
        for g, hypothesis in reference.items():
            yield g, hypothesis, priorities[g]
    else:
        for rank, g in enumerate(kept, 1):
            yield g, f"{lib}:{barcode}:H{rank:02d}", rank


def candidates_main():
    args = args_parser(); libs = parse_library_spec(args.libraries)
    meta = expected_metadata(args.metadata_root)
    global_lines, global_donors = project_biological_universe(args.metadata_root)
    out_root = Path(args.output_root); out_root.mkdir(parents=True, exist_ok=True)
    event_counts = defaultdict(int)

    for n in libs:
        lib = f"lib{n}"; prefix = demux_prefix(args.demux_root, n); libdir = os.path.join(args.audit_root, lib)
        measured_slots = (_measured_candidate_slots(
            Path(args.measured_candidate_root) / f"{lib}.identity_candidates.tsv.gz", lib)
            if args.measured_candidate_root else {})
        rna_stamps = _rna_audit_stamps(args.audit_root, n, check_headers=True) if args.require_atac_audits else None
        current = read_assignments(prefix + ".assignments")
        refined_path = os.path.join(args.refined_root, lib, f"{lib}.refined_assignments") if args.refined_root else ""
        refined = read_refined_assignments(refined_path)
        swaps = swap_rows(audit_path(args.audit_root, n, "swap_scores.tsv"))
        report = swap_report(audit_path(args.audit_root, n, "swap_report.tsv"))
        nn = nn_map(os.path.join(args.nn_root, f"{lib}.ploidy_calls_nn.tsv"), lib, current)
        uncon_path = discover_audit_assignment(libdir, lib, "unconstrained")
        con_path = discover_audit_assignment(libdir, lib, "constrained")
        uncon = read_assignments(uncon_path) if uncon_path else {}
        constrained = read_assignments(con_path) if con_path else {}
        if args.top_k < 0:
            raise ValueError("--top-k must be nonnegative")
        initial_rna_runners = read_runnerups(prefix + ".runner_ups.gz", args.top_k)
        uncon_ru = read_runnerups(discover_audit_detail(libdir, lib, "unconstrained", "runner_ups.gz"), args.top_k)
        con_ru = read_runnerups(discover_audit_detail(libdir, lib, "constrained", "runner_ups.gz"), args.top_k)
        uncon_unresolved = _unresolved_audit_candidates(discover_audit_detail(libdir, lib, "unconstrained", "diagnostics.gz"))
        con_unresolved = _unresolved_audit_candidates(discover_audit_detail(libdir, lib, "constrained", "diagnostics.gz"))
        atac_audits, audit_binding = _atac_audit_nominations(
            args.atac_nominations_root, n, current, args.top_k, args.require_atac_audits)
        atac_prefix = _atac_nomination_prefix(args.atac_nominations_root, n)
        atac_calls = _align_assay_barcode_keys(read_assignments(atac_prefix + ".assignments"), current) if atac_prefix else {}
        atac_runners = _align_assay_barcode_keys(read_runnerups(atac_prefix + ".runner_ups.gz", args.top_k), current) if atac_prefix else {}
        if args.require_atac_audits and not atac_prefix:
            raise ValueError(f"{lib}: missing expected-roster ATAC assignments under {args.atac_nominations_root}")
        if args.atac_nominations_root and not atac_prefix:
            print(f"WARNING: {lib}: independent ATAC nomination data unavailable under {args.atac_nominations_root}", file=sys.stderr)
        expected = meta.get(lib, {})
        event_donor = canonical_genotype(clean(report.get("top_unexpected_component_supported")))
        if "+" in event_donor:
            event_donor = ""  # event component must be one donor token

        rows = []
        candidate_audit_rows = []
        candidate_audit_by_key = {}
        technical_by_key: Dict[Tuple[str, str, str], dict] = {}
        universe: Set[str] = set()
        for bc, cur in current.items():
            demux_g = canonical_genotype(cur["assignment"])
            ref = refined.get(bc, {})
            refined_g = canonical_genotype(ref.get("refined_assignment", ""))
            # The refined call is the current production interpretation when present.
            # Original demux remains a candidate/audit field, not the state we silently revert to.
            cur_g = refined_g or demux_g
            sw = swaps.get(bc, {})
            u_g = canonical_genotype(uncon.get(bc, {}).get("assignment", "") or
                                     (sw.get("audit_unconstrained_best", "")
                                      if not args.require_atac_audits and bc not in uncon_unresolved else ""))
            c_g = canonical_genotype(constrained.get(bc, {}).get("assignment", "") or
                                     (sw.get("audit_constrained_best", "")
                                      if not args.require_atac_audits and bc not in con_unresolved else ""))
            origins: Dict[str, Set[str]] = defaultdict(set)
            raw_labels: Dict[str, Set[str]] = defaultdict(set)
            notes: Dict[str, List[str]] = defaultdict(list)
            partner_info: Dict[str, Tuple[str, str, str]] = {}

            filtered_global = 0

            def record_technical(g: str, origin: str, technical_class: str = "", additional_donor: str = "") -> None:
                g = canonical_genotype(g)
                comps = donor_components(g)
                if not g or not comps or any(x not in global_donors for x in comps):
                    return
                if not technical_class:
                    technical_class = "UNMADE_DONOR_PAIR" if len(comps) == 2 else "MULTI_DONOR_COMPOSITION"
                if technical_class == "KNOWN_TETRAPLOID_PLUS_EXTRA_DONOR":
                    hypothesis = f"M{{T[{cur_g}]|D[{additional_donor}]}}"
                else:
                    hypothesis = "M{" + "|".join(f"D[{x}]" for x in comps) + "}"
                key = (bc, g, technical_class)
                identification = "TECHNICAL_MULTIPLET_CANDIDATE"
                if (g == cur_g and clean(cur.get("type")).upper() == "D" and len(comps) == 2
                        and g not in global_lines):
                    identification = "GENOTYPE_IDENTIFIABLE_CURRENT_DOUBLET"
                row = technical_by_key.get(key)
                if row is None:
                    row = {
                        "library": lib, "barcode": bc, "technical_hypothesis": hypothesis,
                        "technical_class": technical_class, "donor_composition": g,
                        "current_donor_genotype": cur_g, "additional_donor": additional_donor,
                        "candidate_origin": origin, "global_biological_status": "NOT_REAL_GLOBAL_BIOLOGICAL_LINE",
                        "demux_type": clean(cur.get("type")),
                        "audit_delta_ll_best_vs_expected": clean(sw.get("delta_ll_best_vs_expected")),
                        "current_droplet_flag": clean(ref.get("droplet_flag")),
                        "quad_pattern_score": clean(ref.get("quad_pattern_score")),
                        "identification_status": identification, "schema_version": SCHEMA_VERSION,
                    }
                    technical_by_key[key] = row
                else:
                    have = set(x for x in clean(row.get("candidate_origin")).split(",") if x)
                    have.add(origin)
                    row["candidate_origin"] = ",".join(sorted(have))
                    if identification == "GENOTYPE_IDENTIFIABLE_CURRENT_DOUBLET":
                        row["identification_status"] = identification

            def add(g: str, origin: str, note: str = "") -> bool:
                nonlocal filtered_global
                raw = clean(g)
                g = canonical_genotype(g)
                if not g:
                    return False
                if len(donor_components(g)) > 4:
                    return False
                project_status, admissibility = candidate_biological_status(
                    g, expected, global_lines, global_donors
                )
                # Keep globally impossible combinations out of the biological score
                # manifest, but preserve real-donor compositions as a separate
                # technical-multiplet hypothesis.  The frozen H0 remains scoreable
                # even when it is an old demux doublet rather than a real cell line.
                if admissibility not in {
                    "SINGLET_IDENTITY_CANDIDATE", "BIOLOGICAL_SINGLE_CELL_ALLOWED"
                }:
                    record_technical(g, origin)
                    if g != cur_g:
                        filtered_global += 1
                        return False
                origins[g].add(origin)
                raw_labels[g].add(raw or g)
                if note:
                    notes[g].append(note)
                return True

            add(demux_g, "CURRENT_DEMUX")
            for g in initial_rna_runners.get(bc, {}):
                add(g, "RNA_EXPECTED_ROSTER_RUNNER")
            if refined_g: add(refined_g, "CURRENT_REFINED")
            if cur_g not in origins: add(cur_g, "CURRENT_REFINED" if refined_g else "CURRENT_DEMUX")
            native_audit = defaultdict(dict)
            def nominate_audit(source, winner, assignment, runners, unresolved):
                if winner and unresolved:
                    raise ValueError(f"{lib} {bc}: {source} has both a published call and an unresolved diagnostic")
                lead = canonical_genotype(unresolved.get("candidate_identity"))
                if lead:
                    add(lead, source + "_UNRESOLVED_CANDIDATE")
                    native_audit[lead][source] = dict(unresolved, role="unresolved_candidate")
                if winner:
                    add(winner, source + "_WINNER")
                    score = assignment.get("score", "")
                    if score:
                        native_audit[winner][source] = {"assignment_score": score, "role": "winner"}
                for g, evidence in runners.items():
                    add(g, source + "_TOP_RUNNER")
                    native_audit[g][source] = dict(evidence, role="runner")
            nominate_audit("AUDIT_UNCONSTRAINED", u_g, uncon.get(bc, {}), uncon_ru.get(bc, {}), uncon_unresolved.get(bc, {}))
            nominate_audit("AUDIT_CONSTRAINED", c_g, constrained.get(bc, {}), con_ru.get(bc, {}), con_unresolved.get(bc, {}))
            atac_winner = canonical_genotype(atac_calls.get(bc, {}).get("assignment", ""))
            if atac_winner:
                add(atac_winner, "ATAC_INDEPENDENT_WINNER")
            for g in atac_runners.get(bc, {}):
                add(g, "ATAC_INDEPENDENT_RUNNER")
            atac_audit_winners = []
            for mode, (winners, runners, unresolved) in atac_audits.items():
                assignment = winners.get(bc, {})
                winner = assignment.get("assignment", "")
                nominate_audit("ATAC_AUDIT_" + mode.upper(), winner, assignment, runners.get(bc, {}), unresolved.get(bc, {}))
                if winner:
                    atac_audit_winners.append(winner)

            # All expected identities remain in the screen. Both assays' credible
            # nominations are protected equally; caps may only trim other context.
            expected_sorted = sorted(expected)
            shared_expected = [g for g in expected_sorted if set(donor_components(g)) & set(donor_components(cur_g))]
            for g in dict.fromkeys(shared_expected + expected_sorted): add(g, "EXPECTED_LIBRARY_IDENTITY")

            unexpected = clean(sw.get("unexpected_components"))
            unexpected_tokens = [canonical_genotype(x) for x in unexpected.replace(";", ",").split(",") if clean(x)]
            nominated = unexpected_tokens[:]
            if event_donor and event_donor not in nominated: nominated.append(event_donor)
            for donor in nominated[:args.top_k]:
                for cand, replaced, preserved in replace_component(cur_g, donor):
                    if add(cand, "PARTNER_PRESERVING_REPLACEMENT"):
                        partner_info[cand] = (cur_g, replaced, donor)
                        if preserved:
                            notes[cand].append(f"preserved_partner={preserved}")
                        event_counts[(lib, donor, cur_g, replaced, preserved, "PARTNER_PRESERVING_REPLACEMENT")] += 1
                add(donor, "EVENT_NOMINATED_DONOR")
                # If the current refined state is an established biological
                # tetraploid and audit evidence nominates an additional real donor,
                # retain T[current]+D[donor] as a technical-multiplet hypothesis.
                # We do not invent a three-way nuclear likelihood: the current
                # two-donor scorer cannot score that state.
                cur_comps = donor_components(cur_g)
                if len(cur_comps) == 2 and cur_g in global_lines and donor in global_donors and donor not in cur_comps:
                    composition = canonical_genotype(cur_g + "+" + donor)
                    record_technical(composition, "KNOWN_TETRAPLOID_PLUS_EXTRA_DONOR",
                                     "KNOWN_TETRAPLOID_PLUS_EXTRA_DONOR", donor)

            for g, evidence in native_audit.items():
                key = (bc, g, "UNMADE_DONOR_PAIR")
                if key in technical_by_key:
                    technical_by_key[key]["native_audit_evidence"] = json.dumps(
                        evidence, sort_keys=True, separators=(",", ":"))

            nnrow = nn.get(bc, {})
            ptet = ffloat(nnrow.get("prob_tetraploid"))
            qc = clean(nnrow.get("qc_pass") or nnrow.get("QC_pass") or nnrow.get("status"))
            nn_good = (nn_pass(qc) and nn_call_agrees(nnrow.get("ploidy_call") or nnrow.get("predicted_ploidy"), ptet)
                       and ptet >= args.nn_homotypic_threshold)
            if nn_good and len(donor_components(cur_g)) == 1:
                homotypic_g = canonical_genotype(f"{cur_g}+{cur_g}")
                # NN can nominate A+A only when that exact homotet line exists in
                # the global 2025_LineMeta universe. It need not be expected in
                # this library because unexpected real lines are valid swap hypotheses.
                if homotypic_g in global_lines:
                    add(homotypic_g, "HOMOTYPIC_FROM_NN", "global_line_eligible_homotypic_state")

            # Sparse multiplet residual nomination: only when the existing refinement/audit already carries a trigger.
            droplet_flag = clean(ref.get("droplet_flag"))
            quad = ffloat(ref.get("quad_pattern_score"))
            trigger = droplet_flag.lower() not in {"", "none", "single", "single_cell", "0", "no"} or (math.isfinite(quad) and quad > 0)
            if trigger:
                component_pool = []
                for g in [cur_g, demux_g, refined_g, u_g, c_g] + atac_audit_winners + nominated:
                    for d in donor_components(g):
                        if d not in component_pool: component_pool.append(d)
                if 3 <= len(component_pool) <= 4:
                    add("+".join(sorted(component_pool)), "MULTIPLET_RESIDUAL_CANDIDATE", "existing_multiplet_trigger")

            # Determine candidate priority and cap while never dropping current/refined.
            priority_order = {
                "CURRENT_DEMUX": 0, "CURRENT_REFINED": 1, "PARTNER_PRESERVING_REPLACEMENT": 2,
                "AUDIT_UNCONSTRAINED_WINNER": 3, "AUDIT_CONSTRAINED_WINNER": 3,
                "ATAC_AUDIT_UNCONSTRAINED_WINNER": 3, "ATAC_AUDIT_CONSTRAINED_WINNER": 3,
                "AUDIT_UNCONSTRAINED_UNRESOLVED_CANDIDATE": 7, "AUDIT_CONSTRAINED_UNRESOLVED_CANDIDATE": 7,
                "ATAC_AUDIT_UNCONSTRAINED_UNRESOLVED_CANDIDATE": 7, "ATAC_AUDIT_CONSTRAINED_UNRESOLVED_CANDIDATE": 7,
                "ATAC_AUDIT_UNCONSTRAINED_TOP_RUNNER": 7, "ATAC_AUDIT_CONSTRAINED_TOP_RUNNER": 7,
                "AUDIT_CONSTRAINED_TOP_RUNNER": 7,
                "ATAC_INDEPENDENT_WINNER": 3, "ATAC_INDEPENDENT_RUNNER": 7,
                "RNA_EXPECTED_ROSTER_RUNNER": 7,
                "EVENT_NOMINATED_DONOR": 5, "HOMOTYPIC_FROM_NN": 6,
                "AUDIT_UNCONSTRAINED_TOP_RUNNER": 7, "EXPECTED_LIBRARY_IDENTITY": 8,
                "MULTIPLET_RESIDUAL_CANDIDATE": 9,
            }
            ordered = sorted(origins, key=lambda g: (min(priority_order.get(o, 99) for o in origins[g]), g))
            # Invalid global hypotheses were already removed by add().  Cap only
            # the biologically admissible set, and never drop the frozen H0.
            protected_sources = {"CURRENT_DEMUX", "CURRENT_REFINED",
                                 "AUDIT_UNCONSTRAINED_WINNER", "AUDIT_CONSTRAINED_WINNER",
                                 "AUDIT_UNCONSTRAINED_TOP_RUNNER", "AUDIT_CONSTRAINED_TOP_RUNNER",
                                 "AUDIT_UNCONSTRAINED_UNRESOLVED_CANDIDATE", "AUDIT_CONSTRAINED_UNRESOLVED_CANDIDATE",
                                 "ATAC_AUDIT_UNCONSTRAINED_UNRESOLVED_CANDIDATE", "ATAC_AUDIT_CONSTRAINED_UNRESOLVED_CANDIDATE",
                                 "RNA_EXPECTED_ROSTER_RUNNER", "ATAC_INDEPENDENT_WINNER", "ATAC_INDEPENDENT_RUNNER",
                                 "ATAC_AUDIT_UNCONSTRAINED_WINNER", "ATAC_AUDIT_CONSTRAINED_WINNER",
                                 "ATAC_AUDIT_UNCONSTRAINED_TOP_RUNNER", "ATAC_AUDIT_CONSTRAINED_TOP_RUNNER",
                                 "EXPECTED_LIBRARY_IDENTITY", "HOMOTYPIC_FROM_NN"}
            kept = [g for g in ordered if origins[g] & protected_sources]
            if cur_g in origins and cur_g not in kept:
                kept.insert(0, cur_g)
            limit = max(args.max_candidates, len(kept))
            for g in ordered:
                if g not in kept and len(kept) < limit:
                    kept.append(g)
            scope_complete = len(kept) == len(origins)

            current_state = state_for(cur_g)
            output_by_candidate = {}
            for g, hypothesis, rank in _candidate_slots(lib, bc, kept, measured_slots.pop(bc, None)):
                state = state_for(g, False)
                comps = donor_components(g)
                meta_row = expected.get(g, {})
                expected_status = "EXPECTED" if g in expected else "UNEXPECTED_OR_EVENT_NOMINATED"
                project_status, admissibility = candidate_biological_status(g, expected, global_lines, global_donors)
                source_identity, replaced, replacement = partner_info.get(g, ("", "", ""))
                preserved = ""
                if source_identity and len(donor_components(source_identity)) == 2 and replaced:
                    preserved = next((x for x in donor_components(source_identity) if x != replaced), "")
                if admissibility == "TECHNICAL_MULTIPLET_ONLY":
                    droplet_state = "TECHNICAL_MULTIPLET_CANDIDATE"
                    droplet_constituents = "|".join(f"D[{x}]" for x in comps)
                    biological_ploidy = "UNRESOLVED_MULTIPLET"
                    state = "M{" + "|".join(f"D[{x}]" for x in comps) + "}"
                else:
                    droplet_state = "SINGLE_CELL_CANDIDATE" if len(comps) <= 2 else "TECHNICAL_MULTIPLET_CANDIDATE"
                    droplet_constituents = "|".join(f"D[{x}]" for x in comps) if len(comps) >= 3 else ""
                    biological_ploidy = ploidy_for(g, False)
                candidate_output = {
                    "library": lib, "barcode": bc, "hypothesis_id": hypothesis,
                    "state_notation": state, "donor_genotype": g, "donor_components": ",".join(comps),
                    "biological_ploidy": biological_ploidy, "droplet_state": droplet_state,
                    "droplet_constituents": droplet_constituents,
                    "candidate_origin": ",".join(sorted(origins[g], key=lambda x: (priority_order.get(x, 99), x))),
                    "current_state_notation": current_state, "current_donor_genotype": cur_g,
                    "expected_genotype_status": expected_status,
                    "project_genotype_status": project_status,
                    "biological_admissibility": admissibility,
                    "physical_resolution_status": clean(meta_row.get("uid_resolution_status")) or "NO_LIBRARY_METADATA_MATCH",
                    "source_identity": source_identity, "replaced_component": replaced,
                    "replacement_component": replacement, "preserved_partner": preserved,
                    "candidate_priority": rank,
                    "candidate_generation_notes": ";".join(sorted(set(notes[g])))
                    + (";CANDIDATE_CAP_APPLIED" if len(origins) > len(kept) else "")
                    + (f";GLOBAL_UNIVERSE_FILTERED={filtered_global}" if filtered_global else ""),
                    "candidate_scope_complete": scope_complete,
                    "schema_version": SCHEMA_VERSION,
                }
                rows.append(candidate_output)
                output_by_candidate[g] = candidate_output
                if len(comps) <= 2: universe.add(g)

            source_rank = defaultdict(int)
            ranks_by_candidate = defaultdict(list)
            for g in ordered:
                for source in sorted(origins[g], key=lambda x: (priority_order.get(x, 99), x)):
                    source_rank[source] += 1
                    ranks_by_candidate[g].append(f"{source}:{source_rank[source]}")
            for material_rank, g in enumerate(ordered, 1):
                project_status, admissibility = candidate_biological_status(
                    g, expected, global_lines, global_donors
                )
                candidate_kind = (
                    "CURRENT_TECHNICAL_COMPOSITION"
                    if admissibility not in {
                        "SINGLET_IDENTITY_CANDIDATE",
                        "BIOLOGICAL_SINGLE_CELL_ALLOWED",
                    } else
                    "EXPECTED_LIBRARY_BIOLOGICAL_IDENTITY"
                    if g in expected else
                    "GLOBALLY_REAL_UNEXPECTED_BIOLOGICAL_IDENTITY"
                )
                evidence = dict(output_by_candidate.get(g, {}))
                if not evidence:
                    evidence.update({
                        "library": lib,
                        "barcode": bc,
                        "state_notation": state_for(g),
                        "donor_genotype": g,
                        "donor_components": ",".join(donor_components(g)),
                        "biological_ploidy": ploidy_for(g),
                        "droplet_state": "SINGLE_CELL_CANDIDATE",
                        "candidate_origin": ",".join(sorted(
                            origins[g], key=lambda x: (priority_order.get(x, 99), x))),
                        "current_state_notation": current_state,
                        "current_donor_genotype": cur_g,
                        "expected_genotype_status": (
                            "EXPECTED" if g in expected else
                            "UNEXPECTED_OR_EVENT_NOMINATED"),
                        "project_genotype_status": project_status,
                        "biological_admissibility": admissibility,
                        "candidate_priority": material_rank,
                        "candidate_generation_notes": ";".join(
                            sorted(set(notes[g]))),
                        "schema_version": SCHEMA_VERSION,
                    })
                evidence.update({
                    "library": lib,
                    "barcode": bc,
                    "event_id": "",
                    "candidate_raw": "|".join(sorted(raw_labels[g], key=natural_key)) or g,
                    "candidate_canonical": g,
                    "candidate_kind": candidate_kind,
                    "candidate_components": ",".join(donor_components(g)),
                    "candidate_source": ",".join(sorted(
                        origins[g], key=lambda x: (priority_order.get(x, 99), x))),
                    "candidate_tier": str(min(
                        priority_order.get(source, 99) for source in origins[g])),
                    "candidate_rank_within_source": ";".join(ranks_by_candidate[g]),
                    "native_audit_evidence": (json.dumps(native_audit[g], sort_keys=True, separators=(",", ":"))
                                              if g in native_audit else ""),
                    "candidate_eligibility": (
                        "SCOREABLE" if g in output_by_candidate else "SET_ASIDE"),
                    "candidate_set_aside_reason": (
                        "" if g in output_by_candidate else "MAX_CANDIDATES_CAP"),
                    "selected_as_proposal": False,
                    "selected_for_candidate_axis": False,
                    "axis_endpoint_role": "",
                    "lower_rank_considered_after_set_aside": False,
                })
                candidate_audit_rows.append(evidence)
                candidate_audit_by_key[(bc, g)] = evidence

        binding_path = _candidate_binding_path(out_root, n)
        binding_path.unlink(missing_ok=True)
        out_path = out_root / f"{lib}.identity_candidates.tsv.gz"
        write_tsv(str(out_path), rows, FIELDS)
        technical_rows = list(technical_by_key.values())
        write_tsv(str(out_root / f"{lib}.technical_multiplet_candidates.tsv.gz"),
                  technical_rows, TECHNICAL_MULTIPLET_FIELDS)
        technical_rank = Counter()
        for technical in sorted(
                technical_rows,
                key=lambda row: (
                    natural_key(clean(row.get("barcode"))),
                    natural_key(clean(row.get("donor_composition"))),
                    clean(row.get("technical_class")))):
            barcode = clean(technical.get("barcode"))
            technical_rank[barcode] += 1
            canonical = canonical_genotype(technical.get("donor_composition", ""))
            audit = dict(technical)
            audit.update({
                "library": lib,
                "barcode": barcode,
                "event_id": "",
                "candidate_raw": clean(technical.get("donor_composition")),
                "candidate_canonical": canonical,
                "candidate_kind": "TECHNICAL_MULTIPLET_HYPOTHESIS",
                "candidate_components": ",".join(donor_components(canonical)),
                "candidate_source": clean(technical.get("candidate_origin")),
                "candidate_tier": "TECHNICAL",
                "candidate_rank_within_source": (
                    f"TECHNICAL:{technical_rank[barcode]}"),
                "candidate_eligibility": "TECHNICAL_ONLY",
                "candidate_set_aside_reason": "NOT_A_BIOLOGICAL_SINGLE_CELL_LINE",
                "selected_as_proposal": False,
                "selected_for_candidate_axis": False,
                "axis_endpoint_role": "",
                "lower_rank_considered_after_set_aside": False,
            })
            existing = candidate_audit_by_key.get((barcode, canonical))
            if existing is None:
                candidate_audit_rows.append(audit)
                candidate_audit_by_key[(barcode, canonical)] = audit
            else:
                existing["candidate_raw"] = "|".join(sorted({
                    value for value in (
                        clean(existing.get("candidate_raw")),
                        clean(audit.get("candidate_raw")))
                    if value
                }, key=natural_key))
                existing["candidate_source"] = ",".join(sorted({
                    value
                    for source in (
                        clean(existing.get("candidate_source")),
                        clean(audit.get("candidate_source")))
                    for value in source.split(",") if value
                }, key=natural_key))
                existing["candidate_rank_within_source"] = ";".join(sorted({
                    value
                    for ranks in (
                        clean(existing.get("candidate_rank_within_source")),
                        clean(audit.get("candidate_rank_within_source")))
                    for value in ranks.split(";") if value
                }, key=natural_key))
                for field, value in technical.items():
                    if not clean(existing.get(field)) and clean(value):
                        existing[field] = value
        audit_keys = [
            (clean(row.get("barcode")),
             canonical_genotype(row.get("candidate_canonical", "")))
            for row in candidate_audit_rows
        ]
        if len(audit_keys) != len(set(audit_keys)):
            raise ValueError(f"{lib} candidate audit contains duplicate canonical candidates")
        write_tsv(
            str(out_root / f"{lib}.identity_candidate_audit.tsv.gz"),
            candidate_audit_rows, CANDIDATE_AUDIT_FIELDS,
        )
        (out_root / f"{lib}.target_identity_universe.txt").write_text("".join(g + "\n" for g in sorted(universe)))
        if audit_binding is not None and rna_stamps is not None:
            if _rna_audit_stamps(args.audit_root, n) != rna_stamps:
                raise ValueError(f"{lib}: native RNA audit products changed during nomination")
            audit_binding["rna_audit_root"] = os.path.abspath(args.audit_root)
            audit_binding["rna_native_audits"] = rna_stamps
            audit_binding["candidate_products"] = _audit_product_stamps(out_root, lib)
            json_dump_atomic(str(binding_path), audit_binding)
        print(f"{lib}: {len(rows)} biological candidate rows, {len(technical_rows)} technical-multiplet candidates, {len(universe)} scoreable identities")

    event_rows = []
    for (lib, donor, source, replaced, preserved, origin), count in sorted(event_counts.items()):
        event_rows.append({"library": lib, "unexpected_component": donor, "source_identity": source, "replaced_component": replaced, "preserved_partner": preserved, "n_cells_nominated": count, "candidate_origin": origin})
    import fcntl
    selected_libraries = {f"lib{number}" for number in libs}
    for library in sorted(selected_libraries, key=natural_key):
        write_tsv(str(out_root / f"{library}.identity_events_candidates.tsv"),
                  [row for row in event_rows if row["library"] == library], CANDIDATE_EVENT_FIELDS)
    with open(out_root / ".candidate_event_summary.lock", "a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        gathered = []
        for source in sorted(out_root.glob("lib*.identity_events_candidates.tsv")):
            gathered.extend(read_tsv(str(source)))
        write_tsv(str(out_root / "all_libraries.identity_events_candidates.tsv"),
                  gathered, CANDIDATE_EVENT_FIELDS)

    return 0


# -----------------------------------------------------------------------------
# doublet-context
# -----------------------------------------------------------------------------

def doublet_context_main():
    """Run Doublet Dragon on the diploid-resolvable subset only.

    Real biological two-donor lines from 2025_LineMeta are deliberately excluded
    from Doublet Dragon's D category.  This prevents true tetraploid/fusion lines
    from inflating the estimated technical-doublet rate.  The resulting rate is a
    population context diagnostic, never a per-cell identity decision.
    """
    import subprocess

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--libraries", nargs="+", required=True)
    p.add_argument("--metadata-root", required=True)
    p.add_argument("--demux-root", required=True)
    p.add_argument("--doublet-dragon", required=True)
    p.add_argument("--output-root", required=True)
    a = p.parse_args()

    libs = parse_library_spec(a.libraries)
    global_lines, global_donors = project_biological_universe(a.metadata_root)
    out_root = Path(a.output_root); out_root.mkdir(parents=True, exist_ok=True)

    for n in libs:
        lib = f"lib{n}"
        prefix = demux_prefix(a.demux_root, n)
        original = read_assignments(prefix + ".assignments")
        singlet_rows = []
        raw_doublets = []
        excluded_real_pair = 0
        excluded_unresolvable = 0

        for bc, row in original.items():
            g = canonical_genotype(row.get("assignment", ""))
            comps = donor_components(g)
            score = abs(ffloat(row.get("score"), 1.0))
            if not math.isfinite(score) or score <= 0:
                score = 1.0
            if len(comps) == 1 and comps[0] in global_donors:
                singlet_rows.append((bc, comps[0], "S", score))
            elif len(comps) == 2 and all(x in global_donors for x in comps):
                if g in global_lines:
                    excluded_real_pair += 1
                else:
                    raw_doublets.append((bc, canonical_genotype(g), "D", score))
            elif len(comps) >= 2:
                excluded_unresolvable += 1

        singlet_ids = {row[1] for row in singlet_rows}
        usable_doublets = []
        for row in raw_doublets:
            comps = donor_components(row[1])
            if len(comps) == 2 and all(x in singlet_ids for x in comps):
                usable_doublets.append(row)
            else:
                excluded_unresolvable += 1

        inp = out_root / f"{lib}.doublet_dragon_input.assignments"
        write_headerless_tsv(str(inp), singlet_rows + usable_doublets)
        dd_prefix = out_root / f"{lib}.doublet_dragon"
        dd_all = Path(str(dd_prefix) + ".dd.all")
        dd_indv = Path(str(dd_prefix) + ".dd.indv")
        for stale in (dd_all, dd_indv):
            if stale.exists():
                stale.unlink()

        summary = {
            "library": lib, "status": "INSUFFICIENT_DIPLOID_RESOLVABLE_INPUT",
            "eligible_singlet_cells": len(singlet_rows),
            "usable_doublet_cells": len(usable_doublets),
            "excluded_real_biological_pair_cells": excluded_real_pair,
            "excluded_unresolvable_doublet_cells": excluded_unresolvable,
            "doublet_rate": math.nan, "input_assignments": str(inp),
            "dd_all": str(dd_all), "dd_indv": str(dd_indv), "detail": "",
        }
        pair_rows = []

        if usable_doublets and len(singlet_ids) >= 1:
            if not (os.path.isfile(a.doublet_dragon) and os.access(a.doublet_dragon, os.X_OK)):
                summary["status"] = "DOUBLET_DRAGON_UNAVAILABLE"
                summary["detail"] = a.doublet_dragon
            else:
                result = subprocess.run(
                    [a.doublet_dragon, str(dd_prefix), str(inp)],
                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False,
                )
                if result.returncode != 0:
                    summary["status"] = "DOUBLET_DRAGON_FAILED"
                    summary["detail"] = (result.stderr.strip() or result.stdout.strip())[-2000:]
                elif not dd_all.is_file() or not dd_indv.is_file():
                    summary["status"] = "DOUBLET_DRAGON_MISSING_OUTPUT"
                    summary["detail"] = "doublet_dragon returned success without .dd.all/.dd.indv"
                else:
                    rate = math.nan
                    with open(dd_all) as fh:
                        for raw in fh:
                            f = raw.rstrip("\n").split("\t")
                            if len(f) >= 3 and f[0] == "all" and f[1] == "doublet_rate":
                                rate = ffloat(f[2])
                                break
                    with open(dd_indv) as fh:
                        for raw in fh:
                            f = raw.rstrip("\n").split("\t")
                            if len(f) < 6 or f[1] != "D":
                                continue
                            pair = canonical_genotype(f[2])
                            obs = fint(f[3]); exp = ffloat(f[4]); pv = ffloat(f[5])
                            ratio = obs / exp if math.isfinite(exp) and exp > 0 else math.nan
                            pair_rows.append({
                                "library": lib, "donor_pair": pair, "observed_count": obs,
                                "expected_count": exp, "binomial_p": pv,
                                "observed_expected_ratio": ratio, "doublet_rate": rate,
                            })
                    summary["status"] = "PASS"
                    summary["doublet_rate"] = rate

        write_tsv(str(out_root / f"{lib}.doublet_dragon_summary.tsv"), [summary], DOUBLET_SUMMARY_FIELDS)
        write_tsv(str(out_root / f"{lib}.doublet_dragon_pairs.tsv"), pair_rows, DOUBLET_PAIR_FIELDS)
        print(
            f"{lib}: Doublet Dragon context {summary['status']}; "
            f"singlets={len(singlet_rows)} usable_D={len(usable_doublets)} "
            f"real_fusion_D_excluded={excluded_real_pair}"
        )
    return 0


# -----------------------------------------------------------------------------
# reconcile
# -----------------------------------------------------------------------------

import argparse
import json
import math
import os
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from identity_reconciliation_common import (
    DEFAULT_IDENTITY_POLICY, DEFAULT_IDENTITY_POLICY_SHA256, POLICY_VERSION, SCHEMA_VERSION, biological_state, canonical_genotype, clean,
    classify_singlet_library_relationship, donor_components, expected_library_context, ffloat, fint, json_dump_atomic,
    has_explicit_multiplet_evidence, natural_key, pairwise_library_roster,
    nn_supported_ploidy, parse_library_spec, read_assignments, read_refined_assignments, read_tsv,
    sha256_file, write_headerless_tsv, write_tsv,
)

from occupancy_culture_composition import COMPOSITION_FIELDS
from occupancy_culture_source import resolve_culture_workbook
from occupancy_cultures import load_culture_context
from occupancy_reconcile_io import _merge_reconciled_ledgers, _write_reconciled_cells
from occupancy_cassette_support import ORIGIN_DECISION_FIELDS, require_origin_decision_manifest
from occupancy_diploid_origin import SOURCE_FIELDS, align_final_origin, annotate_decisions, origin_lookup
from occupancy_reconcile_io import protect_ledger_scope as _protect_broader_ledger

CELL_FIELDS = [
    "library", "barcode", "original_demux_assignment", "original_demux_type",
    "current_refined_assignment", "current_ploidy", "current_droplet_flag",
    "current_quad_pattern_score", "explicit_multiplet_evidence",
    "proposed_state", "proposed_donor_genotype", "proposed_biological_ploidy",
    "proposed_droplet_state", "proposed_droplet_constituents",
    "proposed_global_biological_status", "proposed_library_expected_status",
    "proposed_biological_admissibility", "singlet_library_relationship",
    "expected_composite_context", "library_exchange_evidence_eligible",
    "capture_ploidy_context", "capture_expected_genotypes", "occupancy_resolution_status", *OCCUPANCY_FIELDS, *CONTROL_SOURCE_FIELDS, "empirical_mt", "empirical_mt_pair_evidence", "empirical_parent_species",
    "callable_diploid_donors", "current_occupancy_status", *("current_" + field for field in OCCUPANCY_FIELDS),
    "current_physical_state", "proposed_physical_state", "competing_technical_state",
    "proposed_uid", "proposed_uid_candidate_count", "proposed_uid_candidates",
    "proposed_uid_resolution_status", "proposed_uid_resolution_basis", "proposed_uid_resolution_scope",
    "reconciled_state", "reconciled_donor_genotype", "reconciled_biological_ploidy",
    "reconciled_droplet_state", "original_uid", "reconciled_uid",
    "current_uid", "current_uid_candidates", "current_uid_candidate_count", "current_uid_resolution_status",
    "uid_candidate_count", "uid_candidates", "uid_resolution_status",
    "uid_resolution_basis", "uid_resolution_scope", "uid_member_details",
    "fz_batch_candidates", "corrected_fzgrp_candidates",
    "nuclear_current_ll", "nuclear_alternative_ll", "nuclear_delta_ll", "nuclear_rank",
    "rna_score_model", "rna_candidate_fit_status", "rna_raw_alternative_ll",
    "nuclear_informative_depth", "nuclear_dosage_concordance_current",
    "nuclear_dosage_concordance_alternative", "nuclear_residual_current",
    "nuclear_residual_alternative", "nuclear_fold_support_fraction", "nuclear_status",
    "nn_prob_tetraploid", "nn_ploidy_call", "nn_qc_pass",
    "species_current_status", "species_alternative_status", "species_relation",
    "mt_current_status", "mt_alternative_status", "mt_verification_mode", "mt_proposed_component", "mt_current_component",
    "mt_best_identity", "mt_second_identity", "mt_delta_ll", "mt_sites_used", "mt_molecules_used", "mt_haplotype_resolution", "mt_fit_status",
    "mt_score_schema_version", "mt_evidence_tier", "mt_comparison_scope",
    "mt_pairwise_evidence", "mt_unresolved_competitors", "mt_uncertainty_policy",
    "mt_consumer_reason",
    "atac_current_status", "atac_alternative_status", "atac_delta_ll", "atac_informative_depth", "atac_status",
    "source_identity", "replaced_component", "replacement_component", "preserved_partner",
    "event_id", "event_class", "event_confidence", "alternative_line_event_mass", "final_action", "decision_confidence",
    "reassignment_applied", "decision_reason_codes", "decision_reason", "policy_version", "schema_version",
]
RECONCILE_EVENT_FIELDS = [
    "event_id", "library", "event_scope", "unexpected_component", "n_implicated_cells", "fraction_library_implicated",
    "primary_source_identity", "primary_source_fraction", "source_identity_entropy", "primary_replaced_component",
    "fraction_primary_source_displaced", "n_primary_source_remaining", "fraction_event_from_primary_source",
    "partner_preservation_fraction", "transition_type_summary", "fraction_nn_diploid", "fraction_nn_high_tet",
    "median_nn_prob_tet", "fraction_mt_supports_alternative", "fraction_mt_supports_current", "fraction_mt_unresolved",
    "fraction_atac_supports_alternative", "fraction_atac_supports_current", "fraction_atac_unavailable",
    "fraction_site_fold_replicated", "median_depth_implicated", "median_depth_background",
    "fraction_low_information_implicated", "fraction_low_information_background", "species_consistency",
    "related_library_recurrence", "reciprocal_event_id", "nuclear_confusability_status",
    "reconciled_uid", "uid_candidate_count", "uid_candidates", "uid_resolution_status", "uid_resolution_basis",
    "uid_resolution_scope", "uid_member_details", "singlet_library_relationship", "expected_composite_context",
    "contributes_to_library_exchange_evidence", "event_class", "event_confidence", "event_reason",
]
LIBRARY_EXCHANGE_FIELDS = [
    "library_a", "library_b", "roster_relation", "pair_discriminability", "shared_donors",
    "a_specific_donors", "b_specific_donors", "n_shared_donors", "n_a_specific_donors", "n_b_specific_donors",
    "a_specific_detected_in_a", "a_specific_detected_in_b", "b_specific_detected_in_b", "b_specific_detected_in_a",
    "a_specific_cells_in_a", "a_specific_cells_in_b", "b_specific_cells_in_b", "b_specific_cells_in_a",
    "a_signature_coverage_in_b", "b_signature_coverage_in_a", "a_native_retention_fraction", "b_native_retention_fraction",
    "a_native_displacement_fraction", "b_native_displacement_fraction", "a_to_b_exchange_strength", "b_to_a_exchange_strength",
    "reciprocal_exchange_status", "exchange_interpretation", "exchange_confidence", "supporting_event_ids", "notes",
]
LIBRARY_EXCHANGE_DONOR_FIELDS = [
    "source_library", "target_library", "diagnostic_donor", "diagnostic_for_library",
    "present_in_source_expected_components", "present_in_target_expected_components", "shared_or_specific",
    "source_observed_robust_singlet_cells", "target_observed_robust_singlet_cells",
    "source_singlet_relationship", "target_singlet_relationship", "source_event_id", "target_event_id",
]
META_AMEND_FIELDS = [
    "library", "proposed_donor_genotype", "uid_resolution_scope", "reconciled_uid",
    "uid_candidate_count", "uid_candidates", "uid_resolution_status", "proposed_metadata_event",
    "supporting_libraries", "confidence", "reason",
]


def reconcile_parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=1, help="Concurrent libraries in each reconciliation pass")
    p.add_argument("--rebuild", action="store_true", help="Recompute all selected captures without using published decisions")
    p.add_argument("--nn-homotypic-threshold", type=float, help="Tetraploid cutoff from the selected NN model")
    p.add_argument("--mapping-input-root", default="")
    p.add_argument("--culture-workbook", default="", help="Fallback path to the capture-design workbook used to build metadata")
    p.add_argument("--libraries", nargs="+", required=True)
    p.add_argument("--metadata-root", required=True)
    p.add_argument("--candidate-root", required=True)
    p.add_argument("--doublet-context-root", default="")
    p.add_argument("--nuclear-root", required=True)
    p.add_argument("--mt-root", required=True)
    p.add_argument("--require-mt", action="store_true", help="Require complete native mitochondrial donor scores for the candidate menu")
    p.add_argument("--atac-root", default="")
    p.add_argument("--nn-root", required=True)
    p.add_argument("--refined-root", default="")
    p.add_argument("--refined-optional", action="store_true")
    p.add_argument("--audit-root", required=True)
    p.add_argument("--demux-root", required=True)
    p.add_argument("--panel-metadata", default="")
    p.add_argument("--panel-distinguishability", default="")
    p.add_argument("--output-root", required=True)
    p.add_argument("--reports-root", required=True)
    p.add_argument("--evidence-mode", choices=("rna", "rna-atac"), default="rna")
    p.add_argument("--write-reconciled-assignments", action="store_true")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--auto-apply", dest="auto_apply", action="store_true")
    mode.add_argument("--review-only", dest="auto_apply", action="store_false")
    p.set_defaults(auto_apply=None)
    p.add_argument("--identity-policy", default="", help="JSON overrides for explicit decision predicates; never calibration probabilities")
    return p.parse_args()


def score_map(path: str, expected_library=None) -> Dict[str, Dict[str, dict]]:
    rows = iter_tsv(path) if path and os.path.isfile(path) else ()
    return _score_rows(rows, path, expected_library)


def _score_rows(rows, path, expected_library=None):
    out = defaultdict(dict)
    for row in rows:
        if expected_library is not None:
            library = clean(row.get("library"))
            if library.isdigit():
                library = "lib" + library
            if library != expected_library:
                raise ValueError(f"Score library mismatch in {path}: {library} != {expected_library}")
        bc = clean(row.get("barcode")); hid = clean(row.get("hypothesis_id"))
        if bc and hid:
            if hid in out[bc]:
                raise ValueError(f"Duplicate score key in {path}: {bc}/{hid}")
            out[bc][hid] = row
    return out


def mt_donor_score_map(path: str) -> Dict[str, Dict[str, dict]]:
    """Best donor-level MT probe row per barcode/donor.

    The MT scorer emits only single-donor probes.  Some rows correspond to
    ordinary singlet hypotheses and others are synthetic MT_COMPONENT probes
    added solely so a nuclear-proposed real line can be orthogonally checked at
    its constituent-donor level.  Compound mitochondrial genotypes are never
    created or scored here.
    """
    rows = iter_tsv(path) if path and os.path.isfile(path) else ()
    return _mt_donor_score_rows(rows)


def _mt_donor_score_rows(rows):
    out = defaultdict(dict)
    for row in rows:
        bc = clean(row.get("barcode")); donor = canonical_genotype(row.get("donor_genotype", ""))
        if not bc or len(donor_components(donor)) != 1:
            continue
        prior = out[bc].get(donor)
        if prior is None:
            out[bc][donor] = row
            continue
        versions = {clean(r.get("schema_version")) for r in (prior, row)}
        if versions != {MT_LEGACY_SCORE_SCHEMA}:
            # v4 has no comparable per-donor scalar likelihood. Duplicate probes
            # must agree on their evidence rather than compete on that scalar.
            evidence_fields = ("schema_version", "mt_pairwise_evidence", "mt_uncertainty_policy")
            if versions != {MT_PAIRWISE_SCORE_SCHEMA} or any(
                prior.get(key) != row.get(key) for key in evidence_fields
            ):
                out[bc][donor] = dict(prior, _mt_consumer_error="INCONSISTENT_DUPLICATE_DONOR_ROWS")
            continue
        prior_ll = ffloat(prior.get("mt_log_likelihood"))
        row_ll = ffloat(row.get("mt_log_likelihood"))
        prior_pass = clean(prior.get("mt_fit_status")) in {"PASS", ""} and math.isfinite(prior_ll)
        row_pass = clean(row.get("mt_fit_status")) in {"PASS", ""} and math.isfinite(row_ll)
        if row_pass and not prior_pass:
            out[bc][donor] = row
    return out


MT_LEGACY_SCORE_SCHEMA = "mt_identity_scores_v3_donor_probe"
MT_PAIRWISE_SCORE_SCHEMA = "mt_identity_scores_v4_pairwise_uncertainty"


def _validated_mt_contrasts(rows):
    from mt_pairwise_contract import validated_pairs
    try:
        return validated_pairs(rows), ""
    except (ValueError, TypeError, KeyError, OverflowError) as exc:
        return {}, str(exc)


def mt_pairwise_verification(donor_rows, proposed_components, current_components,
                             mode, support_delta=4.0, *, parsed=None):
    """Verify MT evidence using v4 pair margins, never per-donor raw likelihoods.

    A singlet must beat every declared donor. A disjoint real line needs one
    component that beats every donor outside that line; ties within the same
    line do not prevent group-level corroboration. Each fallback edge must also
    meet its scorer-recorded minimum log Bayes factor. Missing, malformed, or
    incompatible comparisons cannot support either side.
    """
    proposed = set(proposed_components)
    current = set(current_components)
    donors = set(donor_rows)
    preferred = sorted(proposed & donors) or sorted(donors)
    row = dict(donor_rows[preferred[0]]) if preferred else {}
    result = {"row": row, "status": "NONDISCRIMINATING" if row else "MISSING",
              "delta": math.nan,
              "proposed_component": next(iter(proposed)) if mode == "SINGLET_IDENTITY" and len(proposed) == 1 else "",
              "current_component": next(iter(current)) if mode == "SINGLET_IDENTITY" and len(current) == 1 else ""}
    row.update(mt_best_identity="", mt_second_identity="",
               mt_haplotype_resolution="MT_HAPLOTYPE_UNRESOLVED",
               mt_evidence_tier="UNRESOLVED", mt_comparison_scope="ALL_DONORS",
               mt_consumer_reason="NO_ROBUST_PAIRWISE_WINNER")
    if not donor_rows:
        return result

    def reject(reason, status="MT_INVALID_PAIRWISE_EVIDENCE"):
        row.update(mt_fit_status=status, mt_consumer_reason=reason)
        return result

    if {clean(r.get("schema_version")) for r in donor_rows.values()} != {MT_PAIRWISE_SCORE_SCHEMA}:
        return reject("UNSUPPORTED_OR_MIXED_MT_SCORE_SCHEMA", "MT_SCHEMA_UNSUPPORTED")
    if mode not in {"SINGLET_IDENTITY", "DISJOINT_REAL_LINE_COMPONENT"}:
        return reject("UNSUPPORTED_MT_COMPARISON_SCOPE")
    if not proposed or not proposed.issubset(donors) or not current.issubset(donors):
        return reject("MISSING_DECLARED_COMPONENT", "MT_INSUFFICIENT")
    if len(donors) < 2:
        return reject("NO_COMPETING_DONOR", "MT_INSUFFICIENT")
    if not math.isfinite(support_delta) or support_delta < 0:
        return reject("INVALID_MT_SUPPORT_THRESHOLD")

    pairs, parsing_error = parsed if parsed is not None else _validated_mt_contrasts(donor_rows)
    if parsing_error:
        return reject("INVALID_PAIRWISE_EVIDENCE:" + parsing_error)

    def winners(group):
        supported = []
        for donor in sorted(group):
            comparisons = [pairs[donor][other] for other in sorted(donors - group)]
            if comparisons and all(
                pair["eligible"] and pair["delta"] > 0
                and pair["delta"] >= max(support_delta, pair["min_log_bf"])
                for pair in comparisons
            ):
                supported.append((donor, min(comparisons, key=lambda pair: (pair["delta"], pair["other"])), comparisons))
        return supported

    if mode == "SINGLET_IDENTITY":
        supported = [entry for donor in sorted(donors) for entry in winners({donor})]
        if len(supported) != 1:
            return result
        chosen = supported[0]
        winner = chosen[0]
        status = ("SUPPORTS_ALTERNATIVE" if winner in proposed else
                  "SUPPORTS_CURRENT" if len(current) == 1 and winner in current else "CONTRADICTS_ALTERNATIVE")
        scope = "ALL_DONORS"
    else:
        if not current or not proposed.isdisjoint(current):
            return reject("INVALID_DISJOINT_LINE_COMPONENTS")
        proposed_winners, current_winners = winners(proposed), winners(current)
        if bool(proposed_winners) == bool(current_winners):
            return result
        status = "SUPPORTS_ALTERNATIVE" if proposed_winners else "SUPPORTS_CURRENT"
        # Several components of one line may corroborate it. Choosing the first
        # is deterministic and does not claim they are distinguishable.
        chosen = (proposed_winners or current_winners)[0]
        scope = "OUTSIDE_PROPOSED_LINE" if proposed_winners else "OUTSIDE_CURRENT_LINE"

    winner, limiting, comparisons = chosen
    selected = dict(donor_rows[winner])
    tiers = {pair["tier"] for pair in comparisons}
    selected.update(mt_best_identity=winner, mt_second_identity=limiting["other"],
                    mt_fit_status="PASS", mt_haplotype_resolution=(
                        "MT_HAPLOTYPE_RESOLVED" if mode == "SINGLET_IDENTITY" else "MT_COMPONENT_GROUP_RESOLVED"),
                    mt_sites_used=min(pair["shared_sites"] if pair["tier"] == "DIRECT" else pair["model_sites"] for pair in comparisons),
                    mt_molecules_used=min(pair["shared_molecules"] if pair["tier"] == "DIRECT" else pair["model_molecules"] for pair in comparisons),
                    mt_evidence_tier=next(iter(tiers)) if len(tiers) == 1 else "MIXED",
                    mt_comparison_scope=scope, mt_consumer_reason="ALL_REQUIRED_PAIRWISE_MARGINS_PASS")
    result.update(row=selected, status=status,
                  delta=limiting["delta"] if status == "SUPPORTS_ALTERNATIVE" else -limiting["delta"],
                  proposed_component=winner if status == "SUPPORTS_ALTERNATIVE" else result["proposed_component"],
                  current_component=winner if status == "SUPPORTS_CURRENT" else result["current_component"])
    return result


def fold_map(path: str) -> Dict[Tuple[str, str], dict]:
    if not path or not os.path.isfile(path): return {}
    summary_fields = (
        "pair_comparison_status",
        "nearest_rival_hypothesis_id", "nearest_rival_donor_genotype",
        "nearest_pair_comparison_status", "nearest_pair_discriminating_sites",
        "nearest_pair_discriminating_depth", "nearest_pair_common_sites",
        "nearest_pair_common_depth", "nearest_fold_candidate_support_fraction",
        "nearest_fold_rival_support_fraction", "nearest_fold_tie_count",
        "nearest_fold_evaluable_count", "competition_scope", "competition_status",
        "competition_winner_hypothesis_id", "competition_winner_genotype",
        "competition_candidate_count", "competition_rival_count", "competition_evaluated_rival_count",
        "competition_min_discriminating_sites", "competition_min_discriminating_depth",
        "competition_min_fold_evaluable_count", "competition_min_fold_support_fraction",
        "competition_min_depth_normalized_delta", "competition_min_delta_ll",
        "winner_pair_discriminating_depth", "winner_pair_discriminating_sites",
        "winner_fold_evaluable_count", "winner_fold_support_fraction", "winner_pair_comparison_status")
    from operator import itemgetter
    from identity_reconciliation_common import open_text

    out = {}
    summaries = {}
    legacy_counts = {}
    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, ())
        columns = {field: i for i, field in enumerate(header)}
        if "barcode" not in columns or "hypothesis_id" not in columns:
            return out
        bc_col, hid_col = columns["barcode"], columns["hypothesis_id"]
        delta_col = columns.get("fold_delta_ll")
        status_col = columns.get("fold_status")
        near_delta_col = columns.get("nearest_fold_delta_ll")
        near_sites_col = columns.get("nearest_fold_discriminating_sites")
        present = [field for field in summary_fields if field in columns]
        indices = [columns[field] for field in present]
        # itemgetter extracts a wide native summary in C. Legacy schemas can
        # have just one summary column or none.
        read_summary = itemgetter(*indices) if len(indices) > 1 else None
        for row in reader:
            if not row:
                continue
            if len(row) < len(header):
                row.extend([None] * (len(header) - len(row)))
            key = (clean(row[bc_col]), clean(row[hid_col]))
            if not all(key):
                continue
            summary = read_summary(row) if read_summary else tuple(row[i] for i in indices)
            prior = summaries.get(key)
            if prior is None:
                summaries[key] = summary
                first = dict(zip(header, row))
                result = dict(zip(present, summary))
                result["pair_discriminating_sites"] = ffloat(first.get("pair_discriminating_sites"))
                result["pair_discriminating_depth"] = ffloat(first.get("pair_discriminating_depth"))
                out[key] = result
                if first.get("schema_version") in {"identity_site_fold_scores_v2", "identity_site_fold_scores_v3_nearest_rival"}:
                    evaluable = fint(first.get("fold_evaluable_count"), 0)
                    proposal_fraction = ffloat(first.get("fold_candidate_support_fraction"))
                    current_fraction = ffloat(first.get("fold_current_support_fraction"))
                    result.update(folds_evaluable=evaluable,
                                  folds_supporting_alternative=round(proposal_fraction * evaluable) if math.isfinite(proposal_fraction) else 0,
                                  folds_supporting_current=round(current_fraction * evaluable) if math.isfinite(current_fraction) else 0,
                                  fold_support_fraction=proposal_fraction, fold_current_support_fraction=current_fraction,
                                  folds_tied=fint(first.get("fold_tie_count"), 0))
                else:
                    legacy_counts[key] = [0, 0, 0, 0]
            elif prior != summary:
                # Whitespace and equivalent missing tokens compare equal under
                # the original schema. Normalize only differing values.
                for field, left, right in zip(present, prior, summary):
                    if left != right and clean(left) != clean(right):
                        raise ValueError(f"Inconsistent nearest-rival summary for {key}: {field}")
            # Native deltas compare both hypotheses on the same observations.
            # Aggregate only measured, discriminating folds; missing evidence
            # must stay missing instead of becoming a zero likelihood contrast.
            result = out[key]
            if status_col is not None and delta_col is not None and row[status_col] == "PASS":
                delta = ffloat(row[delta_col])
                if math.isfinite(delta):
                    result["pair_common_delta_ll"] = result.get("pair_common_delta_ll", 0.0) + delta
            if (near_sites_col is not None and near_delta_col is not None
                    and fint(row[near_sites_col], 0) > 0):
                delta = ffloat(row[near_delta_col])
                if math.isfinite(delta):
                    result["nearest_common_delta_ll"] = result.get("nearest_common_delta_ll", 0.0) + delta
            counts = legacy_counts.get(key)
            if counts is not None:
                legacy_row = dict(zip(header, row))
                status = clean(legacy_row.get("fold_status")).upper()
                depth = legacy_row.get("fold_informative_depth")
                if status not in {"NO_INFORMATIVE_SITES", "FAILED"} and (not clean(depth) or ffloat(depth, 0) > 0):
                    delta = ffloat(legacy_row.get("fold_delta_ll"))
                    if math.isfinite(delta):
                        counts[0] += 1
                        counts[1] += delta > 0
                        counts[2] += delta < 0
                        counts[3] += delta == 0
    for key, (evaluable, supporting, current, ties) in legacy_counts.items():
        out[key].update(folds_evaluable=evaluable, folds_supporting_alternative=supporting,
                        folds_supporting_current=current, folds_tied=ties,
                        fold_support_fraction=supporting / evaluable if evaluable else math.nan,
                        fold_current_support_fraction=current / evaluable if evaluable else math.nan)
    return out


def candidate_map(path: str):
    by = defaultdict(list)
    for row in iter_tsv(path):
        bc = clean(row.get("barcode"))
        if bc: by[bc].append(row)
    return by


def metadata_map(root: str):
    by = defaultdict(dict)
    for row in read_tsv(os.path.join(root, "library_expected_genotypes.tsv")):
        lib = clean(row.get("library")); g = canonical_genotype(row.get("canonical_genotype", ""))
        if lib and g: by[lib][g] = row
    return by


CAPTURE_RELEASE_FIELDS = ("capture_ploidy_context", "capture_expected_genotypes")
NN_RELEASE_FIELDS = ("nn_prob_tetraploid", "nn_qc_pass", "nn_ploidy_call", "release_nn_tetraploid_min")


def capture_roster(library, barcodes, local_meta):
    """The library roster identifies a physical capture only for a single known GEM group."""
    groups = {capture_barcode_key(b, library)[1] for b in barcodes}
    if len(groups) != 1 or None in groups or not local_meta:
        return "UNKNOWN", frozenset()
    genotypes = frozenset(local_meta)
    classes = {row.get("expected_ploidy_class") for row in local_meta.values()}
    if any(len(donor_components(g)) == 2 for g in genotypes):
        return "TETRAPLOID_POSSIBLE", genotypes
    if (classes == {"DIPLOID"} and all(len(donor_components(g)) == 1
            and row.get("source_sheets") == "LibUID" and fint(row.get("n_metadata_rows")) > 0
            and clean(row.get("uid_resolution_scope")) == f"library:{library.removeprefix('lib')}"
            for g, row in local_meta.items())):
        return "DIPLOID_ONLY", genotypes
    return "UNKNOWN", genotypes


def _validated_nn_threshold(value):
    if not 0.5 < value <= 1:
        raise ValueError("NN tetraploid cutoff must be in (0.5, 1]")
    return value


def capture_release_fields(roster):
    context, genotypes = roster
    return {"capture_ploidy_context": context, "capture_expected_genotypes": "|".join(sorted(genotypes))}


def global_metadata_map(root: str):
    """Global physical-line metadata keyed by canonical genotype.

    This is deliberately separate from the per-library roster.  It is used to
    describe a proposed unexpected identity without pretending that the line
    was expected in the current library.
    """
    out = {}
    for row in read_tsv(os.path.join(root, "global_biological_lines.tsv")):
        g = canonical_genotype(row.get("canonical_genotype", ""))
        if g:
            out[g] = row
    return out


def proposed_uid_metadata(lib: str, genotype: str, library_meta: Mapping[str, Mapping[str, str]], global_meta: Mapping[str, Mapping[str, str]]):
    """Resolve the proposed identity first in-library, then globally.

    Library-exact resolution remains the strongest scope.  A globally real but
    library-unexpected line keeps its global UID candidates and an explicit
    global scope instead of inheriting the UID of the current assignment.
    Real donor components without a standalone diploid line remain resolved as
    donor identities but have no physical-line UID.
    """
    g = canonical_genotype(genotype)
    local = library_meta.get(lib, {}).get(g, {})
    if local:
        return {
            "uid": clean(local.get("reconciled_uid")),
            "uid_candidate_count": fint(local.get("uid_candidate_count")),
            "uid_candidates": clean(local.get("uid_candidates")),
            "uid_resolution_status": clean(local.get("uid_resolution_status")) or "NO_LIBRARY_METADATA_MATCH",
            "uid_resolution_basis": clean(local.get("uid_resolution_basis")) or "library_metadata",
            "uid_resolution_scope": clean(local.get("uid_resolution_scope")) or lib,
        }
    glob = global_meta.get(g, {})
    if glob:
        uids = clean(glob.get("uid_candidates"))
        nuid = len([x for x in uids.split("|") if x])
        return {
            "uid": uids if nuid == 1 else "",
            "uid_candidate_count": nuid,
            "uid_candidates": uids,
            "uid_resolution_status": "EXACT_GLOBAL_METADATA_MATCH" if nuid == 1 else ("MULTIPLE_GLOBAL_UIDS_SAME_GENOTYPE" if nuid > 1 else "GLOBAL_LINE_MISSING_UID"),
            "uid_resolution_basis": "global_2025_LineMeta",
            "uid_resolution_scope": "global:2025_LineMeta",
        }
    return {
        "uid": "",
        "uid_candidate_count": 0,
        "uid_candidates": "",
        "uid_resolution_status": "GLOBAL_DONOR_NO_STANDALONE_LINE_UID",
        "uid_resolution_basis": "global_donor_universe",
        "uid_resolution_scope": "global:donor",
    }


def nn_map(path: str, library=None, canonical_barcodes=None):
    """Align measured NN rows without guessing which GEM supplied an old stripped stem."""
    if not os.path.isfile(path):
        return {}
    targets = _assay_barcode_index(canonical_barcodes, library) if canonical_barcodes is not None else None
    by_stem = defaultdict(list)
    for (stem, group), target in (targets or {}).items():
        if group is not None:
            by_stem[stem].append(target)
    measured, bare, ambiguous = {}, {}, set()
    for row in iter_tsv(path):
        bc = clean(row.get("barcode") or row.get("cell") or row.get("Barcode"))
        if not bc:
            continue
        stated = clean(row.get("library"))
        if library and stated and stated.removeprefix("lib") != str(library).removeprefix("lib"):
            raise ValueError(f"{path}: cross-library NN observation {stated}/{bc}")
        stem, group = capture_barcode_key(bc, library)
        physical = clean(row.get("capture_barcode"))
        if physical and capture_barcode_key(physical, library) != (stem, group):
            raise ValueError(f"{path}: incompatible NN capture key {physical} for {bc}")
        if not physical and bc == stem and group == 1:
            # The previous writer stripped GEM suffixes. Repeated bare rows or
            # a shared target stem cannot be assigned to a physical capture.
            if stem in bare or len(by_stem[stem]) > 1:
                ambiguous.add(stem)
            bare[stem] = row
            continue
        target = targets.get((stem, group)) if targets is not None else bc
        if target is not None:
            if target in measured:
                raise ValueError(f"{path}: duplicate NN observation {target}")
            measured[target] = row
    for stem, row in bare.items():
        target = targets.get((stem, 1)) if targets is not None else stem
        if target in measured:
            ambiguous.add(stem)
        if stem in ambiguous:
            for key in by_stem[stem] or ([stem] if targets is None else []):
                measured.setdefault(key, {"nn_capture_limitation": "NN_CAPTURE_KEY_AMBIGUOUS"})
        elif target is not None:
            measured[target] = row
    return measured


def call_qc_map(path: str):
    out = {}
    if not os.path.isfile(path): return out
    for row in iter_tsv(path):
        bc = clean(row.get("barcode"))
        if bc: out[bc] = row
    return out


def panel_species(path: str) -> Dict[str, str]:
    if not path or not os.path.isfile(path): return {}
    rows = read_tsv(path)
    out = {}
    for row in rows:
        donor = clean(row.get("indiv_id") or row.get("VCF_ID") or row.get("sample"))
        sp = clean(row.get("species") or row.get("Species"))
        if donor and sp: out[donor] = sp
    return out


def panel_distinguishability(path: str) -> Dict[frozenset, dict]:
    out = {}
    if not path or not os.path.isfile(path):
        return out
    for row in read_tsv(path):
        a = clean(row.get("donor1")); b = clean(row.get("donor2"))
        if a and b:
            out[frozenset((a, b))] = row
    return out


def transition_confusability(current: str, alternative: str, lookup: Mapping[frozenset, dict]) -> str:
    if not current or not alternative or current == alternative:
        return "NOT_APPLICABLE"
    cur = Counter(donor_components(current)); alt = Counter(donor_components(alternative))
    common = cur & alt
    cur -= common; alt -= common
    removed = list(cur.elements()); added = list(alt.elements())
    if not removed or not added:
        return "NOT_APPLICABLE"
    statuses = []
    for a in removed:
        for b in added:
            if a == b:
                continue
            row = lookup.get(frozenset((a, b)))
            statuses.append(clean(row.get("confusability_status")) if row else "NOT_EVALUATED")
    if not statuses:
        return "NOT_APPLICABLE"
    if "INDISTINGUISHABLE_ON_PANEL" in statuses:
        return "INDISTINGUISHABLE_ON_PANEL"
    if all(x == "DISTINGUISHABLE_ON_PANEL" for x in statuses):
        return "DISTINGUISHABLE_ON_PANEL"
    if "NO_JOINT_CALLABLE_SITES" in statuses:
        return "NO_JOINT_CALLABLE_SITES"
    return "MIXED_OR_NOT_EVALUATED"


def species_set(genotype: str, panel: Mapping[str, str]) -> set:
    out = set()
    for donor in donor_components(genotype):
        sp = panel.get(donor, "")
        if sp in {"Hy", "Chinobo", "Chinobo-mCherry"} or "chinobo" in sp.lower() or "chinobo" in donor.lower():
            out.update(["B", "C"])
        elif sp:
            out.add(sp)
    return out


def observed_species_set(qc: Mapping[str, str]) -> set:
    raw = clean(qc.get("species_best_identity") or qc.get("observed_species_best") or qc.get("species_audit_best"))
    return set(x for x in raw.replace(";", "+").split("+") if x and x != "NA")


def species_status(genotype: str, qc: Mapping[str, str], panel: Mapping[str, str]) -> str:
    expected = species_set(genotype, panel)
    observed = observed_species_set(qc)
    if not expected or not observed: return "UNINFORMATIVE"
    if expected == observed: return "SUPPORTS"
    if expected & observed: return "PARTIAL"
    return "CONTRADICTS"


def entropy(counts: Counter) -> float:
    total = sum(counts.values())
    if total <= 0: return math.nan
    e = 0.0
    for n in counts.values():
        if n:
            p = n / total; e -= p * math.log(p)
    return e


def frac(items: Sequence[object], pred) -> float:
    return sum(1 for x in items if pred(x)) / len(items) if items else math.nan


def med(vals: Iterable[float]) -> float:
    xs = [x for x in vals if math.isfinite(x)]
    return median(xs) if xs else math.nan


CELL_FIELDS += ["donor_challenger_status", "rna_identity_evidence_state", "atac_identity_evidence_state",
                "rna_best_identity", "atac_best_identity", "assay_nominated_identities",
                "candidate_selection_policy", "assay_nomination_conflict", "assay_candidate_ambiguity", "application_mode", *SOURCE_FIELDS]


def robust_nuclear_support(delta: float, norm_delta: float, depth: float, fold_fraction: float, folds_evaluable: int, policy: Mapping[str, object]) -> bool:
    return (
        math.isfinite(delta)
        and delta >= float(policy.get("nuclear_strong_delta_ll", 100.0))
        and math.isfinite(norm_delta)
        and norm_delta >= float(policy.get("nuclear_strong_depth_normalized_delta", 0.01))
        and depth >= float(policy.get("nuclear_min_informative_depth", 5000))
        and math.isfinite(fold_fraction)
        and fold_fraction >= float(policy.get("site_fold_support_fraction", 0.80))
        and folds_evaluable >= int(policy.get("site_fold_min_evaluable", 4))
    )


def classify_event(n_cells: int, n_lib: int, source_frac: float, displaced: float, partner_frac: float, recurrence: bool, policy: Mapping[str, object]) -> Tuple[str, str, str]:
    fraction = n_cells / n_lib if n_lib else 0.0
    min_cells = int(policy.get("event_min_cells", 10))
    if n_cells < min_cells:
        return "BELOW_EVENT_MASS_THRESHOLD", "INSUFFICIENT", f"{n_cells} implicated cells is below event_min_cells={min_cells}"
    full = float(policy.get("full_replacement_fraction", 0.90))
    partial = float(policy.get("partial_replacement_fraction", 0.20))
    carry = float(policy.get("foreign_carryover_max_fraction", 0.10))
    if displaced >= full and source_frac >= float(policy.get("event_primary_source_fraction", 0.60)):
        return "LIKELY_COMPLETE_REPLACEMENT", "DECISIVE" if recurrence else "STRONG", "primary source is nearly completely displaced"
    if displaced >= partial and source_frac >= 0.5:
        return "LIKELY_PARTIAL_REPLACEMENT", "STRONG" if recurrence else "SUGGESTIVE", "substantial fraction of one source population is displaced"
    if fraction <= carry and source_frac < 0.5:
        return "LIKELY_FOREIGN_INTACT_CELL_CROSS_CONTAMINATION", "SUGGESTIVE", "coherent low-frequency foreign-cell population without dominant source displacement"
    if partner_frac >= float(policy.get("event_partner_preservation_fraction", 0.60)):
        return "LIKELY_WRONG_FUSION_COMPONENT_IN_METADATA", "STRONG" if recurrence else "SUGGESTIVE", "repeated partner-preserving component replacement"
    return "UNRESOLVED_EVENT", "SUGGESTIVE", "event structure does not meet a calibrated replacement class"


def directional_exchange_strength(n_detected: int, n_diagnostic: int) -> str:
    if n_diagnostic <= 0 or n_detected <= 0:
        return "NONE"
    coverage = n_detected / n_diagnostic
    if n_detected == 1:
        return "WEAK"
    if n_detected >= 3 and coverage >= 0.75:
        return "STRONG"
    return "MODERATE"


def classify_library_exchange(
    roster_relation: str,
    pair_discriminability: str,
    a_to_b_strength: str,
    b_to_a_strength: str,
    a_native_retention: float,
    b_native_retention: float,
) -> Tuple[str, str, str]:
    if roster_relation == "ROSTER_EQUIVALENT_NONDISCRIMINATING":
        return "NONDISCRIMINATING", "ROSTER_EQUIVALENT_NONDISCRIMINATING", "NONDISCRIMINATING"

    a_to_b = a_to_b_strength != "NONE"
    b_to_a = b_to_a_strength != "NONE"
    if not a_to_b and not b_to_a:
        return "NONE", "NO_LIBRARY_EXCHANGE_SIGNAL", "NONE"

    if a_to_b and b_to_a:
        reciprocal = "RECIPROCAL"
        a_displacement = 1.0 - a_native_retention if math.isfinite(a_native_retention) else 0.0
        b_displacement = 1.0 - b_native_retention if math.isfinite(b_native_retention) else 0.0
        strong_reciprocal_signature = (
            pair_discriminability in {"MODERATE", "STRONG"}
            and "STRONG" in {a_to_b_strength, b_to_a_strength}
        )
        if strong_reciprocal_signature and a_displacement >= 0.75 and b_displacement >= 0.75:
            interpretation = "LIKELY_RECIPROCAL_LIBRARY_SWAP"
        else:
            interpretation = "RECIPROCAL_LIBRARY_MIXING"
        if pair_discriminability == "WEAK":
            confidence = "SUGGESTIVE"
        elif interpretation == "LIKELY_RECIPROCAL_LIBRARY_SWAP" and pair_discriminability == "STRONG":
            confidence = "STRONG"
        elif a_to_b_strength == "STRONG" and b_to_a_strength == "STRONG":
            confidence = "STRONG"
        else:
            confidence = "MODERATE"
        return reciprocal, interpretation, confidence

    if a_to_b:
        reciprocal = "ONE_WAY_A_TO_B"
        strength = a_to_b_strength
        target_retention = b_native_retention
    else:
        reciprocal = "ONE_WAY_B_TO_A"
        strength = b_to_a_strength
        target_retention = a_native_retention

    target_displacement = 1.0 - target_retention if math.isfinite(target_retention) else 0.0
    if strength in {"MODERATE", "STRONG"} and target_displacement >= 0.50:
        interpretation = "LIKELY_PARTIAL_LIBRARY_REPLACEMENT"
    elif strength in {"MODERATE", "STRONG"} and math.isfinite(target_retention) and target_retention >= 0.75:
        interpretation = "LIKELY_CROSS_CONTAMINATION"
    else:
        interpretation = "ONE_WAY_FOREIGN_SIGNATURE"

    if pair_discriminability == "WEAK" or strength == "WEAK":
        confidence = "SUGGESTIVE"
    elif strength == "STRONG":
        confidence = "STRONG"
    else:
        confidence = "MODERATE"
    return reciprocal, interpretation, confidence


def decision_for_cell(cell: dict, policy: Mapping[str, object], auto_apply: bool):
    """Conservative adjudication of one already-nominated alternative.

    Audit/unconstrained results are hypotheses, never sufficient authority for a
    final identity.  Biological admissibility, robust nuclear support and the
    channel-specific rules below are required before a change can even be called
    DECISIVE.  Auto-application is separately controlled and defaults off.
    """
    reasons = []
    evidence = derive_assay_adjudication(cell, cell.get("evidence_mode", "rna"))
    if evidence["reason"] in {"ASSAYS_PREFER_DIFFERENT_CANDIDATES", "ASSAY_CANDIDATES_TIED"}:
        return "KEEP_CURRENT_CONFLICTED", "CONFLICTED", False, [evidence["reason"]]
    current = cell["current_donor"]
    alternative = cell["best_alt"]
    if not alternative or alternative == current:
        if evidence["supported_assignment"] == "CURRENT":
            return "KEEP", "DECISIVE", False, [evidence["reason"]]
        if cell.get("donor_challenger_status") in {"CONFLICT", "INSUFFICIENT"}:
            return "UNRESOLVED_INSUFFICIENT_EVIDENCE", "INSUFFICIENT", False, [evidence["reason"]]
        return "KEEP", "INSUFFICIENT", False, ["NO_SUPPORTED_ALTERNATIVE"]

    alt_comps = donor_components(alternative)
    cur_comps = donor_components(current)
    cand = cell.get("candidate", {})
    admissibility = clean(cand.get("biological_admissibility"))
    project_status = clean(cand.get("project_genotype_status"))

    diploid_only = cell.get("capture_ploidy_context") == "DIPLOID_ONLY"
    # A measured co-capture is an exclusion from single-cell products even
    # when that donor pair does not exist as a fused biological line.
    if diploid_only and measured_doublet_proposal(current, alternative, cell.get("occupancy_resolution_status"),
                                 cell.get("proposed_physical_state"), evidence):
        return EMPIRICAL_DOUBLET_ACTION, "DECISIVE", False, [evidence["reason"], "EMPIRICAL_PAIR_IS_TECHNICAL_COCAPTURE"]

    # A two-donor combination that was never made anywhere in the project is not
    # a biological tetraploid line.  It may be evidence for a technical D+D
    # doublet, but this first-version reconciler does not pretend to resolve that
    # occupancy question from a pair likelihood alone.
    if admissibility == "TECHNICAL_MULTIPLET_ONLY" or project_status == "NOT_REAL_GLOBAL_BIOLOGICAL_LINE":
        return (
            "KEEP_CURRENT_CONFLICTED", "CONFLICTED", False,
            ["UNMADE_DONOR_PAIR_NOT_BIOLOGICAL_SINGLE_CELL", "TECHNICAL_MULTIPLET_REQUIRES_OCCUPANCY_ADJUDICATION"],
        )
    if len(alt_comps) >= 3:
        return "KEEP_CURRENT_CONFLICTED", "CONFLICTED", False, ["MULTI_DONOR_SIGNAL_REQUIRES_TECHNICAL_MULTIPLET_MODEL"]

    if admissibility not in {"SINGLET_IDENTITY_CANDIDATE", "BIOLOGICAL_SINGLE_CELL_ALLOWED"}:
        return (
            "KEEP_CURRENT_CONFLICTED", "CONFLICTED", False,
            ["CANDIDATE_BIOLOGICAL_ADMISSIBILITY_UNAVAILABLE_OR_INVALID"],
        )

    # A and A+A have the same nuclear donor composition. A low tetraploid
    # score supplies no evidence for demoting an existing homotet assignment.
    reverse_homotypic = (len(cur_comps) == 2 and len(set(cur_comps)) == 1
                        and len(alt_comps) == 1 and alt_comps[0] == cur_comps[0])
    if reverse_homotypic:
        return "KEEP", "STRONG_NOT_AUTOAPPLIED", False, ["HOMOTYPIC_PLOIDY_NOT_SUFFICIENTLY_SUPPORTED"]

    # Nuclear assays identify A equally in A and A+A. The local roster and a
    # qualified high NN score discriminate ploidy for that specific donor.
    if len(cur_comps) == 1 and alt_comps == cur_comps * 2:
        documented = (cell.get("capture_ploidy_context") == "TETRAPLOID_POSSIBLE" and
                      alternative in clean(cell.get("capture_expected_genotypes")).split("|"))
        high_nn = nn_supported_ploidy({
            "nn_qc_pass": cell.get("nn_qc"), "nn_prob_tetraploid": cell.get("nn_prob"),
            "nn_ploidy_call": cell.get("nnrow", {}).get("ploidy_call") or cell.get("nnrow", {}).get("predicted_ploidy"),
        }, float(policy["nn_homotypic_prob_tet"])) == "TETRAPLOID"
        if (documented and high_nn and admissibility == "BIOLOGICAL_SINGLE_CELL_ALLOWED"
                and evidence["supported_assignment"] in {"CURRENT", "PROPOSAL"}):
            return "RECLASSIFY_PLOIDY", "DECISIVE", auto_apply, ["EXPECTED_CAPTURE_HOMOTET", "NN_HIGH_TETRAPLOID_SUPPORT"]
        return "KEEP", "STRONG_NOT_AUTOAPPLIED", False, ["HOMOTYPIC_PLOIDY_NOT_SUFFICIENTLY_SUPPORTED"]

    reasons.append(evidence["reason"])
    if evidence["status"] != "SUPPORTED":
        return "KEEP_CURRENT_CONFLICTED", "CONFLICTED", False, reasons
    if evidence["supported_assignment"] == "CURRENT":
        return "KEEP", "DECISIVE", False, reasons
    if evidence["supported_assignment"] != "PROPOSAL":
        return "UNRESOLVED_INSUFFICIENT_EVIDENCE", "INSUFFICIENT", False, reasons
    # Missing or low-information RNA cannot impose a species veto on strong
    # ATAC evidence. An informative species contradiction remains visible.
    if cell.get("species_alt") == "CONTRADICTS" and cell.get("rna_identity_evidence_state") not in {"INSUFFICIENT", "MISSING", "NOT_REQUESTED"}:
        return "KEEP_CURRENT_CONFLICTED", "CONFLICTED", False, reasons + ["SPECIES_CONTRADICTS_ALTERNATIVE"]
    if len(alt_comps) == 1 and clean(cell.get("mt_alt")).upper() in {
            "SUPPORTS_CURRENT", "CONTRADICTS", "CONTRADICTS_ALTERNATIVE",
            "MITO_SUPPORTS_CURRENT", "MITO_CONTRADICTS"}:
        return "KEEP_CURRENT_CONFLICTED", "CONFLICTED", False, reasons + ["MITOCHONDRIAL_SINGLET_CONFLICT"]
    # Preserve the documented population policy, counting support from either
    # assay through the same adjudicator, never RNA-only robust counts.
    unexpected = (clean(cell.get("singlet_library_relationship")) == "UNEXPECTED_SINGLET"
                  if len(alt_comps) == 1 else clean(cand.get("expected_genotype_status")) != "EXPECTED")
    mass = int(cell.get("alternative_line_event_mass", 0))
    if unexpected and mass < int(policy.get("event_min_cells", 10)):
        return "REVIEW_UNEXPECTED_IDENTITY", "STRONG_NOT_AUTOAPPLIED", False, reasons + ["ALTERNATIVE_LINE_BELOW_EVENT_MASS_THRESHOLD"]
    if unexpected and mass < int(policy.get("unexpected_line_autoapply_min_cells", 100)):
        return "REVIEW_UNEXPECTED_IDENTITY", "STRONG_NOT_AUTOAPPLIED", False, reasons + ["ALTERNATIVE_LINE_BELOW_AUTOAPPLY_MASS_THRESHOLD"]
    # Donor composition is distinct from physical occupancy. Existing explicit
    # multiplet restrictions are carried to release eligibility, not erased or
    # reinterpreted as a negative donor-identity result.
    explicit_multiplet = nn_pass(cell.get("explicit_multiplet_evidence"))
    if explicit_multiplet:
        reasons.append("DONOR_IDENTITY_SUPPORTED_TECHNICAL_EXCLUSION_PRESERVED")
    occupancy = cell.get("occupancy_resolution_status")
    if occupancy in HELD_STATUSES:
        reasons.append("CELLULAR_OCCUPANCY_REMAINS_UNRESOLVED")
    # A supported donor substitution is separable from the physical state.
    # The decision writer carries the proposed endpoint's occupancy and ploidy.
    # Historical rows without exact donor adjudication keep their former gate.
    if not diploid_only:
        return "REASSIGN_GENOTYPE", "DECISIVE", auto_apply, reasons
    physical = cell.get("proposed_physical_state")
    if explicit_multiplet or physical == "TECHNICAL_MULTIPLET":
        return "REVIEW_CELLULAR_ORIGIN", "CONFLICTED", False, reasons + ["TECHNICAL_EXCLUSION_PRESERVED"]
    if (len(alt_comps) == 2 and alt_comps[0] != alt_comps[1]
            and cell.get("donor_challenger_status") != "PROPOSAL_SUPPORTED"
            and (occupancy in HELD_STATUSES or physical == "CELLULAR_ORIGIN_UNRESOLVED")):
        if occupancy not in HELD_STATUSES and not explicit_multiplet:
            reasons.append("HETEROTYPIC_QUERY_PLOIDY_UNRESOLVED")
        return "REVIEW_CELLULAR_ORIGIN", "CONFLICTED", False, reasons
    if len(alt_comps) == 2 and alt_comps[0] == alt_comps[1] and (
            explicit_multiplet or occupancy in HELD_STATUSES
            or cell.get("proposed_physical_state") in {"CELLULAR_ORIGIN_UNRESOLVED", "TECHNICAL_MULTIPLET"}):
        return "REVIEW_HOMOTET_OCCUPANCY", "CONFLICTED", False, reasons
    return "REASSIGN_GENOTYPE", "DECISIVE", auto_apply, reasons


def reconcile_main():
    args = reconcile_parse_args()
    from final_identity_assessment import owned_lock
    with owned_lock(args.output_root, "reconcile"):
        return _reconcile_main(args)


def _demux_donor_anchors(prefix, assignments):
    path = prefix + ".diagnostics.gz"
    if not os.path.isfile(path):
        return {}
    result = {}
    seen = set()
    for row in iter_tsv(path):
        barcode = clean(row.get("barcode"))
        original = assignments.get(barcode)
        if original is None:
            continue
        if barcode in seen:
            raise ValueError(f"Duplicate demux diagnostic for {barcode} in {path}")
        seen.add(barcode)
        anchor = upstream_donor_anchor(original["assignment"], original, row)
        if anchor:
            result[barcode] = anchor
    return result


def _capture_assay_tables(lib, original, candidate_root, nuclear_root, atac_root, evidence_mode):
    candidates = candidate_map(os.path.join(candidate_root, f"{lib}.identity_candidates.tsv.gz"))
    nuclear = score_map(os.path.join(nuclear_root, f"{lib}.identity_hypothesis_scores.tsv.gz"), expected_library=lib)
    fit_path = os.path.join(nuclear_root, f"{lib}.ambient_candidate_fits.tsv")
    if os.path.isfile(fit_path):
        fits = score_map(fit_path, expected_library=lib)
        for barcode, scores in nuclear.items():
            for hypothesis, score in scores.items():
                fitted = fits.get(barcode, {}).get(hypothesis, {})
                if fitted and canonical_genotype(fitted.get("donor_genotype")) != canonical_genotype(score.get("donor_genotype")):
                    raise ValueError(f"Native RNA fit identity differs from scored hypothesis: {lib}/{barcode}/{hypothesis}")
                score["raw_nuclear_log_likelihood"] = score.get("log_likelihood", score.get("nuclear_log_likelihood", "NA"))
                score["rna_score_model"] = fitted.get("model_version", "NATIVE_CANDIDATE_FIT_MISSING")
                score["rna_candidate_fit_status"] = fitted.get("fit_status", "MODEL_FAILED")
                score["fit_status"] = fitted.get("fit_status", "MODEL_FAILED")
                score["log_likelihood"] = fitted.get("log_likelihood", "NA")
                score["rna_log_likelihood"] = score["log_likelihood"]
                score["delta_ll_vs_current"] = "NA"
                score["contamination_fraction"] = fitted.get("contamination_fraction", "NA")
                score["selected_ambient_profile"] = fitted.get("profile_id", "NA")
        del fits
    folds = fold_map(os.path.join(nuclear_root, f"{lib}.identity_site_fold_scores.tsv.gz"))
    folds_by_barcode = defaultdict(dict)
    for (fold_barcode, fold_hid), fold_value in folds.items():
        folds_by_barcode[fold_barcode][fold_hid] = fold_value
    atac = (
        score_map(os.path.join(
            atac_root, f"{lib}.atac_identity_scores.tsv.gz"), expected_library=lib)
        if evidence_mode == "rna-atac" else defaultdict(dict)
    )
    atac = _align_assay_barcode_keys(atac, candidates if original is None else original, lib)
    return candidates, nuclear, folds_by_barcode, atac


def _replay_decision_sources(args):
    """Use the locations and numeric policy of the actual published decisions."""
    from identity_release_receipts import assay_evidence_roots
    from reconcile_run_reuse import require_decision_sources
    from identity_assay_evidence import release_vote_policy

    root = Path(args.decisions_root)
    manifest = json.loads((root / "reconciliation_manifest.json").read_text())
    measurements = (manifest["input_generations"]["measurements"] if _saved_replay()
                    else require_decision_sources(root)["measurements"])
    paths = [Path(name) for name in measurements]

    def source(name):
        matches = [path for path in paths if path.name == name]
        if len(matches) != 1:
            raise ValueError(f"Expected one measured {name} for donor replay, found {matches}")
        return matches[0]

    policy = release_vote_policy(manifest, measurements)
    roots = assay_evidence_roots(root)
    roots["metadata"] = source("library_expected_genotypes.tsv").parent
    first = f"lib{int(manifest['libraries'][0])}"
    roots["audit"] = source(first + ".call_qc.tsv.gz").parent.parent
    metadata_index = roots["metadata"] / "metadata_manifest.json"
    metadata_manifest = ({} if _saved_replay() and not metadata_index.is_file()
                         else json.loads(metadata_index.read_text()))
    panel = manifest.get("panel_metadata")
    if panel is None:
        recorded_panel = metadata_manifest.get("panel_metadata")
        panel = recorded_panel if recorded_panel and Path(recorded_panel).absolute() in paths else ""
    if panel and Path(panel).absolute() not in paths and not _saved_replay():
        raise ValueError(f"Panel is not part of the authenticated decision inputs: {panel}")
    roots["panel"] = panel
    confidence = getattr(args, "nn_homotypic_threshold", None)
    roots["nn_confidence"] = (float(_replay_policy()["nn_homotypic_prob_tet"])
                              if confidence is None and _saved_replay() else
                              published_nn_confidence(manifest) if confidence is None else _validated_nn_threshold(confidence))
    policy["nn_homotypic_prob_tet"] = roots["nn_confidence"]
    return roots, policy, measurements


def _capture_callable_controls(candidates, current, original, original_type, sources, folds, policy):
    # Callability measures the native assays' ability to distinguish donors.
    # CapturePopulations determines which observations qualify as controls.
    if clean(original_type).upper() == "S" and current == original:
        return callable_diploid_donors(candidates, current, sources, folds, policy)
    return ""


def _capture_atac_status(row, policy, evidence_mode):
    if evidence_mode == "rna":
        return "ATAC_NOT_REQUESTED"
    if clean(row.get("atac_status")):
        return clean(row["atac_status"])
    delta = ffloat(row.get("atac_delta_ll_vs_current") or row.get("delta_ll_vs_current"))
    threshold = float(policy.get("atac_support_delta_ll", 8.0))
    if math.isfinite(delta) and abs(delta) >= threshold:
        return "ATAC_SUPPORTS_ALTERNATIVE" if delta >= 0 else "ATAC_SUPPORTS_CURRENT"
    return "ATAC_NONDISCRIMINATING" if row else "ATAC_UNAVAILABLE"


def _replay_capture_evidence(lib, args, sources, *, pinned=None):
    """Reapply the scientific decision to the recorded assay tables; never re-fit them."""
    from identity_replay_proposals import prepare_replay_proposals
    roots, policy, measurements = sources
    decision_path = Path(args.decisions_root) / f"{lib}.reconciled_cells.tsv.gz"
    decisions = {}
    for row in iter_tsv(str(decision_path)):
        barcode = clean(row["barcode"])
        if clean(row["library"]) != lib or not barcode or barcode in decisions:
            raise ValueError(f"Invalid decision key for {lib}: {barcode}")
        decisions[barcode] = row
    paths = [Path(args.candidate_root) / f"{lib}.identity_candidates.tsv.gz",
             roots["nuclear"] / f"{lib}.identity_hypothesis_scores.tsv.gz",
             roots["nuclear"] / f"{lib}.identity_site_fold_scores.tsv.gz",
             roots["nuclear"] / f"{lib}.ambient_candidate_fits.tsv"]
    if args.evidence_mode == "rna-atac":
        paths.append(roots["atac"] / f"{lib}.atac_identity_scores.tsv.gz")
    if not _saved_replay() and any(str(p.absolute()) not in measurements for p in paths):
        raise ValueError(f"{lib}: cached score paths differ from the published decision inputs")
    candidates, rna, folds, atac = _capture_assay_tables(
        lib, decisions, args.candidate_root, roots["nuclear"], roots["atac"], args.evidence_mode)
    demux = demux_prefix(args.demux_root, int(lib[3:]))
    anchors = _demux_donor_anchors(demux, read_assignments(demux + ".assignments"))
    selections = {}
    for barcode, row in decisions.items():
        original = canonical_genotype(row["original_demux_assignment"])
        current = canonical_genotype(row.get("current_refined_assignment")) or original
        menu = candidates.get(barcode, ())
        rna_scores, atac_scores, fold_scores = rna.get(barcode, {}), atac.get(barcode, {}), folds.get(barcode, {})
        reviewed = (pinned or {}).get(barcode)
        selected = choose_alternative(menu, current, rna_scores, atac_scores, fold_scores, policy,
            args.evidence_mode, baseline_anchor=anchors.get(barcode), prior_proposal=reviewed)
        if reviewed and (canonical_genotype(selected.get("genotype")) or current) != reviewed:
            raise ValueError(f"{lib}/{barcode}: reviewed endpoint {reviewed} is absent from the source candidates")
        selected["atac_score"] = atac_scores.get(clean(selected["candidate"].get("hypothesis_id")), {})
        assay_scores = {"rna":rna_scores, **({"atac":atac_scores} if args.evidence_mode == "rna-atac" else {})}
        selected["callable_diploid_donors"] = _capture_callable_controls(menu, current, original,
            row.get("original_demux_type"), assay_scores, fold_scores, policy)
        selections[barcode] = selected
    del candidates, rna, folds, atac
    corrections = prepare_replay_proposals(lib, decisions, selections,
        candidate_root=args.candidate_root, mt_root=roots["mt"], metadata_root=roots["metadata"],
        audit_root=roots["audit"], panel_metadata=roots["panel"], policy=policy, evidence_mode=args.evidence_mode)
    results = {}
    for bc, row in decisions.items():
        current = canonical_genotype(row.get("current_refined_assignment")) or canonical_genotype(row["original_demux_assignment"])
        previous = canonical_genotype(row["proposed_donor_genotype"]) or current
        patch = corrections[bc]
        if _saved_replay():
            # These are decision outputs, and therefore must be refreshed even
            # when the archived decision table already has nomination columns.
            patch["assay_nominated_identities"] = selections[bc].get("assay_nominated_identities", "")
            patch["candidate_selection_policy"] = selections[bc].get("candidate_selection_policy", "")
        patch["nn_supported_ploidy"] = nn_supported_ploidy(row, roots["nn_confidence"])
        results[bc] = current, previous, patch
    return results


def _release_replay_challengers(args, prepared=None, *, prior_nominations=None, ledger=None):
    """Bind every overlay to the original decisions and its published predecessor."""
    from identity_reconciliation_common import _review_dispositions
    library = None
    results = {}
    sources = None
    signed = None

    def read(row):
        nonlocal library, results, sources, signed
        lib, barcode = _final_library(row["library"]), clean(row["barcode"])
        if lib != library:
            results.clear()
            if prepared is not None:
                with (prepared / f"{lib}.pkl").open("rb") as f:
                    results = pickle.load(f)
            else:
                if sources is None:
                    sources = _replay_decision_sources(args)
                print(f"Checking saved donor and occupancy evidence for {lib}", flush=True)
                results = _replay_capture_evidence(lib, args, sources)
            library = lib
        current, previous, evidence = results[barcode]
        old = canonical_genotype(row["nominated_proposal"]) or current
        prior = prior_nominations.pop((lib,barcode),None) if prior_nominations is not None else None
        if not _saved_replay() and prior and canonical_genotype(prior["previous_proposal"]) != previous:
            raise ValueError(f"{lib}/{barcode}: published endpoint attestation differs from the original nomination")
        if not _saved_replay() and (current != canonical_genotype(row["comparison_current_assignment"]) or old != (
                canonical_genotype(prior["nominated_proposal"]) if prior else previous)):
            raise ValueError(f"{lib}/{barcode}: saved donor endpoints differ from their validated source")
        if (_review_dispositions(row)[0] in FINAL_REVIEW_DISPOSITIONS and
                canonical_genotype(evidence["nominated_proposal"]) != old):
            # An explicit cell decision signs one named comparison. During a policy
            # migration only, index those sparse pins if an actual re-nomination
            # would otherwise move one. The usual unsigned run needs no extra scan.
            if signed is None:
                signed = defaultdict(dict)
                if ledger is not None:
                    for record in iter_tsv(str(ledger)):
                        if _review_dispositions(record)[0] in FINAL_REVIEW_DISPOSITIONS:
                            signed[_final_library(record["library"])][clean(record["barcode"])] = (
                                canonical_genotype(record["nominated_proposal"]) or canonical_genotype(record["comparison_current_assignment"]))
                else:
                    for (capture, target), record in _final_review_input(getattr(args, "review_input", "")).items():
                        signed[capture][target] = record["proposal"] or record["current"]
            if signed[lib].get(barcode) != old:
                raise ValueError(f"{lib}/{barcode}: signed endpoint does not match its source")
            if sources is None:
                sources = _replay_decision_sources(args)
            pinned = _replay_capture_evidence(lib,args,sources,pinned=signed[lib])
            for target in signed[lib].keys() & results.keys():
                results[target] = pinned[target]
            evidence = results[barcode][2]
        return evidence
    return read


def _prepare_replay_capture(number, *, args, sources, directory):
    lib = f"lib{number}"
    result = _replay_capture_evidence(lib, args, sources)
    with (directory / f"{lib}.pkl").open("wb") as f:
        pickle.dump(result, f, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"Re-evaluated donor and occupancy evidence for {len(result):,} barcodes in {lib}", flush=True)


def _capture_mt_for_endpoint(cur_g, best_alt, hid, hypothesis_rows, donor_rows, global_lines, policy, *, pair_evidence=None):
    """Evaluate the saved mitochondrial measurements on the exact selected nuclear endpoint."""
    alt_comps = donor_components(best_alt or "")
    cur_comps_mt = donor_components(cur_g)
    mt_verification_mode = "NOT_APPLICABLE"
    mt_proposed_component = ""
    mt_current_component = ""

    # MT has two deliberately narrow roles:
    #   1) verify a nuclear-proposed singlet donor; or
    #   2) after nuclear evidence independently proposes an exact real
    #      two-donor biological line that shares ZERO donors with the
    #      current call, ask whether the best resolved mitochondrial
    #      donor belongs uniquely to the proposed or current identity.
    # MT never constructs, nominates, or scores a compound genotype.
    mt_versions = {
        clean(row.get("schema_version"))
        for row in chain(hypothesis_rows.values(), donor_rows.values())
    }
    if any(row.get("_mt_consumer_error") for row in donor_rows.values()):
        mt_versions.add("MT_INCONSISTENT_DUPLICATE_ROWS")
    mt_singlet_scope = len(alt_comps) == 1 and bool(hid)
    mt_disjoint_scope = (
        len(alt_comps) == 2
        and canonical_genotype(best_alt or "") in global_lines
        and cur_comps_mt
        and set(alt_comps).isdisjoint(set(cur_comps_mt))
    )
    # Identity verification and both occupancy endpoints share one validated
    # donor-by-donor comparison matrix. Its lifetime ends with this barcode.
    native_mt = None
    if mt_versions == {MT_PAIRWISE_SCORE_SCHEMA} and (mt_singlet_scope or mt_disjoint_scope
            or len(set(cur_comps_mt)) == 2 or len(set(alt_comps)) == 2):
        native_mt = _validated_mt_contrasts(donor_rows)
    if mt_versions and mt_versions != {MT_LEGACY_SCORE_SCHEMA} and (mt_singlet_scope or mt_disjoint_scope):
        mt_verification_mode = "SINGLET_IDENTITY" if mt_singlet_scope else "DISJOINT_REAL_LINE_COMPONENT"
        checked = mt_pairwise_verification(
            donor_rows, alt_comps, cur_comps_mt,
            mt_verification_mode, float(policy.get("mt_support_delta_ll", 4.0)), parsed=native_mt,
        )
        mtrow, mt_status, mt_delta = checked["row"], checked["status"], checked["delta"]
        mt_proposed_component = checked["proposed_component"]
        mt_current_component = checked["current_component"]
        if mt_versions != {MT_PAIRWISE_SCORE_SCHEMA}:
            # Never reinterpret future/mixed schemas as legacy scalar
            # scores, even if an unsupported row was not a donor probe.
            mtrow.update(schema_version=";".join(sorted(mt_versions)),
                         mt_fit_status="MT_SCHEMA_UNSUPPORTED",
                         mt_haplotype_resolution="MT_HAPLOTYPE_UNRESOLVED",
                         mt_best_identity="", mt_second_identity="",
                         mt_evidence_tier="UNRESOLVED",
                         mt_consumer_reason="UNSUPPORTED_OR_MIXED_MT_SCORE_SCHEMA")
            mt_status, mt_delta = "NONDISCRIMINATING", math.nan
            mt_proposed_component = mt_current_component = ""
    elif len(alt_comps) == 1 and hid:
        mt_verification_mode = "SINGLET_IDENTITY"
        mt_proposed_component = alt_comps[0]
        mt_current_component = cur_comps_mt[0] if len(cur_comps_mt) == 1 else ""
        mtrow = hypothesis_rows.get(hid, {})
        mt_delta = ffloat(mtrow.get("mt_delta_vs_best_other_singlet") or mtrow.get("mt_delta_hypothesis_vs_current") or mtrow.get("mt_delta_ll_vs_current"))
        mt_resolution = clean(mtrow.get("mt_haplotype_resolution"))
        mt_best = canonical_genotype(mtrow.get("mt_best_identity", ""))
        mt_fit = clean(mtrow.get("mt_fit_status"))
        if mt_resolution == "MT_HAPLOTYPE_UNRESOLVED":
            mt_status = "NONDISCRIMINATING"
        elif mt_fit not in {"PASS", ""}:
            mt_status = "MISSING" if not mtrow else "NONDISCRIMINATING"
        elif math.isfinite(mt_delta) and mt_delta >= float(policy.get("mt_support_delta_ll", 4.0)) and mt_best == best_alt:
            mt_status = "SUPPORTS_ALTERNATIVE"
        elif math.isfinite(mt_delta) and mt_delta >= float(policy.get("mt_support_delta_ll", 4.0)) and mt_best:
            mt_status = "SUPPORTS_CURRENT" if len(cur_comps_mt) == 1 and mt_best == cur_g else "CONTRADICTS_ALTERNATIVE"
        elif mtrow:
            mt_status = "NONDISCRIMINATING"
        else:
            mt_status = "MISSING"
    elif (
        len(alt_comps) == 2
        and canonical_genotype(best_alt or "") in global_lines
        and cur_comps_mt
        and set(alt_comps).isdisjoint(set(cur_comps_mt))
    ):
        mt_verification_mode = "DISJOINT_REAL_LINE_COMPONENT"

        def mt_usable_component(donor):
            row = donor_rows.get(donor, {})
            ll = ffloat(row.get("mt_log_likelihood"))
            fit = clean(row.get("mt_fit_status"))
            if row and fit in {"PASS", ""} and math.isfinite(ll):
                return (donor, row, ll)
            return None

        proposed_scored = [x for x in (mt_usable_component(d) for d in sorted(set(alt_comps))) if x]
        current_scored = [x for x in (mt_usable_component(d) for d in sorted(set(cur_comps_mt))) if x]
        all_scored = [x for x in (mt_usable_component(d) for d in sorted(donor_rows)) if x]
        if proposed_scored and current_scored and all_scored:
            best_proposed = max(proposed_scored, key=lambda x: x[2])
            best_current_mt = max(current_scored, key=lambda x: x[2])
            best_global_mt = max(all_scored, key=lambda x: x[2])
            mt_proposed_component = best_proposed[0]
            mt_current_component = best_current_mt[0]
            mt_delta = best_proposed[2] - best_current_mt[2]
            mtrow = best_global_mt[1]
            mt_resolution = clean(mtrow.get("mt_haplotype_resolution"))
            threshold = float(policy.get("mt_support_delta_ll", 4.0))
            if mt_resolution == "MT_HAPLOTYPE_UNRESOLVED":
                mt_status = "NONDISCRIMINATING"
            elif best_global_mt[0] in set(alt_comps) and mt_delta >= threshold:
                mt_status = "SUPPORTS_ALTERNATIVE"
                mt_proposed_component = best_global_mt[0]
            elif best_global_mt[0] in set(cur_comps_mt) and mt_delta <= -threshold:
                mt_status = "SUPPORTS_CURRENT"
                mt_current_component = best_global_mt[0]
            else:
                # A third donor may be the best MT haplotype, or the
                # proposed/current groups may be too close.  Neither is
                # allowed to steer a multi-donor identity decision.
                mt_status = "NONDISCRIMINATING"
        else:
            mtrow = {}
            mt_delta = math.nan
            mt_status = "MISSING"
    else:
        mtrow = {}
        mt_delta = math.nan
        mt_status = "NOT_APPLICABLE_NON_SINGLET"

    mt_contrasts = {}
    for endpoint in dict.fromkeys((cur_g, best_alt)):
        if native_mt is not None and not native_mt[1] and endpoint and len(set(donor_components(endpoint))) == 2:
            lookup = empirical_mt_contrast(donor_rows, endpoint, parsed=native_mt[0])
            if lookup is not None:
                mt_contrasts[endpoint] = lookup
            if pair_evidence is not None:
                from occupancy_empirical import empirical_mt_pair_evidence
                measured = empirical_mt_pair_evidence(donor_rows, endpoint, parsed=native_mt[0],
                    minimum_log_bf=float(policy.get("mt_support_delta_ll", 4.0)))
                if measured is not None:
                    pair_evidence[endpoint] = measured
    return (mtrow, mt_status, mt_delta, mt_verification_mode, mt_proposed_component,
            mt_current_component, mt_contrasts)


def _freeze_capture(task, *, args, policy, expected, panel, global_donors, global_lines, meta, panel_confusability):
    """Read and select assay evidence for one capture, returning compact recurrence counts."""
    n, fd = task
    started = monotonic()
    explicit_expected_singlets, expected_donor_components, expected_composites_by_component = expected
    print(f"RECONCILE lib{n} freeze started", flush=True)
    lib = f"lib{n}"; demux = os.path.join(args.demux_root, f"Tet_2025_Multiome-RNA_{n}", "demux_nomito", f"{lib}_demuxed")
    original = read_assignments(demux + ".assignments")
    anchors = _demux_donor_anchors(demux, original)
    roster = capture_release_fields(capture_roster(lib, original, meta.get(lib, {})))
    refined = read_refined_assignments(os.path.join(args.refined_root, lib, f"{lib}.refined_assignments")) if args.refined_root else {}
    candidates, nuclear, folds_by_barcode, atac = _capture_assay_tables(
        lib, original, args.candidate_root, args.nuclear_root, args.atac_root, args.evidence_mode)
    assay_seconds = monotonic() - started
    mt_path = os.path.join(args.mt_root, f"{lib}.mt_identity_scores.tsv.gz")
    if getattr(args, "require_mt", False):
        from mt_pairwise_contract import mt_scores_cover_candidates
        if not mt_scores_cover_candidates(Path(args.candidate_root) / f"{lib}.identity_candidates.tsv.gz",
                                          mt_path, require_native=True, record=True, require_capture_keys=True):
            raise ValueError(f"{lib}: required native MT scores are missing, structurally invalid, incomplete, or from an optional placeholder; refresh MT identity scoring")
    mt_rows, mt_donor_rows = tee(iter_tsv(mt_path) if os.path.isfile(mt_path) else ())
    mt = _score_rows(mt_rows, mt_path, expected_library=lib)
    mt_donors = _mt_donor_score_rows(mt_donor_rows)
    del mt_rows, mt_donor_rows
    nn = nn_map(os.path.join(args.nn_root, f"{lib}.ploidy_calls_nn.tsv"), lib, original)
    qc = call_qc_map(os.path.join(args.audit_root, lib, f"{lib}.call_qc.tsv.gz"))
    dd_summary_rows = read_optional_tsv(os.path.join(args.doublet_context_root, f"{lib}.doublet_dragon_summary.tsv")) if args.doublet_context_root else []
    dd_summary = dd_summary_rows[0] if dd_summary_rows else {}
    dd_pairs = {
        canonical_genotype(r.get("donor_pair", "")): r
        for r in (read_optional_tsv(os.path.join(args.doublet_context_root, f"{lib}.doublet_dragon_pairs.tsv")) if args.doublet_context_root else [])
        if canonical_genotype(r.get("donor_pair", ""))
    }
    print(f"RECONCILE {lib} inputs ready: assay tables={assay_seconds:.1f}s "
          f"MT/QC={monotonic()-started-assay_seconds:.1f}s", flush=True)
    cells = []
    for bc, orig in original.items():
        demux_g = canonical_genotype(orig["assignment"])
        ref = refined.get(bc, {})
        ref_g = canonical_genotype(ref.get("refined_assignment", ""))
        cur_g = ref_g or demux_g
        cand_rows = candidates.get(bc, [])
        nuc_rows = nuclear.get(bc, {})
        selection = choose_alternative(
            cand_rows, cur_g, nuc_rows, atac.get(bc, {}),
            folds_by_barcode.get(bc, {}),
            policy, args.evidence_mode, baseline_anchor=anchors.get(bc))
        current_score = selection["current_score"]
        best_alt = selection["genotype"]
        selected_candidate = selection["candidate"]
        selected_score = selection["rna_score"]
        best_alt_score = ffloat(selected_score.get("log_likelihood") or selected_score.get("nuclear_log_likelihood"))
        best_alt_row = (selected_candidate, selected_score) if best_alt else None
        cur_ll = ffloat(current_score.get("log_likelihood") or current_score.get("nuclear_log_likelihood")) if current_score else math.nan
        alt_ll = best_alt_score if best_alt_score is not None else math.nan
        delta = alt_ll - cur_ll if math.isfinite(alt_ll) and math.isfinite(cur_ll) else (ffloat(best_alt_row[1].get("delta_ll_vs_current")) if best_alt_row else math.nan)
        cand = best_alt_row[0] if best_alt_row else {}
        sc = best_alt_row[1] if best_alt_row else {}
        fold = folds_by_barcode.get(bc, {}).get(clean(cand.get("hypothesis_id")), {})
        nnrow = nn.get(bc, {})
        # All reference gates operate at the precision carried by the decision ledger.
        ptet = ffloat(format_value(ffloat(nnrow.get("prob_tetraploid"))))
        qctxt = clean(nnrow.get("qc_pass") or nnrow.get("status"))
        nn_qc = nn_pass(qctxt)

        qcrow = qc.get(bc, {})
        sp_cur = species_status(cur_g, qcrow, panel); sp_alt = species_status(best_alt or cur_g, qcrow, panel)

        hid = clean(cand.get("hypothesis_id"))
        mt_pair_evidence = {}
        (mtrow, mt_status, mt_delta, mt_verification_mode, mt_proposed_component,
         mt_current_component, mt_contrasts) = _capture_mt_for_endpoint(
             cur_g, best_alt, hid, mt.get(bc, {}), mt_donors.get(bc, {}), global_lines, policy, pair_evidence=mt_pair_evidence)
        if args.evidence_mode == "rna":
            atacrow = {}; atac_status = "ATAC_NOT_REQUESTED"; atac_delta = math.nan
        else:
            atacrow = atac.get(bc, {}).get(hid, {}) if hid else {}
            atac_delta = ffloat(atacrow.get("atac_delta_ll_vs_current") or atacrow.get("delta_ll_vs_current"))
            atac_status = _capture_atac_status(atacrow, policy, args.evidence_mode)
        comps = donor_components(best_alt or cur_g)
        multiplet_trigger = len(comps) >= 3 or clean(cand.get("candidate_origin")).find("MULTIPLET_RESIDUAL_CANDIDATE") >= 0
        droplet_flag = clean(ref.get("droplet_flag"))
        quad = ffloat(ref.get("quad_pattern_score"))
        # tetra_refine's POSSIBLE_DOUBLET / LIKELY_DOUBLET flags and
        # quad-pattern scores are genotype-pattern warnings. Preserve
        # them for review and candidate nomination, but neither alone
        # establishes that multiple cells occupied the droplet.
        explicit_multiplet_evidence = has_explicit_multiplet_evidence(droplet_flag)
        singlet_relationship, singlet_composite_context = classify_singlet_library_relationship(
            best_alt or cur_g,
            explicit_expected_singlets.get(lib, set()),
            expected_donor_components.get(lib, set()),
            expected_composites_by_component.get(lib, {}),
            globally_valid=(len(donor_components(best_alt or cur_g)) != 1 or (donor_components(best_alt or cur_g)[0] in global_donors)),
        )
        reference_assays = {"rna": nuc_rows}
        if args.evidence_mode == "rna-atac":
            reference_assays["atac"] = atac.get(bc, {})
        callable_donors = _capture_callable_controls(cand_rows, cur_g, demux_g, orig.get("type"),
            reference_assays, folds_by_barcode.get(bc, {}), policy)
        endpoint_donors = {donor for genotype in (cur_g, best_alt) if genotype for donor in donor_components(genotype)}
        parent_species = {donor: panel[donor] for donor in endpoint_donors if donor in panel}
        cells.append({
            **roster,
            "empirical_parent_species": json.dumps(parent_species, sort_keys=True, separators=(",", ":")) if parent_species else "",
            "empirical_mt_pair_evidence": json.dumps(mt_pair_evidence, sort_keys=True, separators=(",", ":")) if mt_pair_evidence else "",
            "empirical_mt": json.dumps(mt_contrasts, sort_keys=True, separators=(",", ":")) if mt_contrasts else "",
            "library": lib, "barcode": bc, "orig": orig, "ref": ref, "original_demux": demux_g, "current_donor": cur_g,
            "callable_diploid_donors": callable_donors,
            "best_alt": best_alt, "candidate": cand, "score": sc, "current_score": current_score or {},
            "donor_challenger_status": selection["donor_challenger_status"],
            "rna_identity_evidence_state": selection["rna_identity_evidence_state"],
            "atac_identity_evidence_state": selection["atac_identity_evidence_state"],
            "rna_best_identity": selection["rna_best_identity"],
            "atac_best_identity": selection["atac_best_identity"],
            "assay_nominated_identities": selection["assay_nominated_identities"],
            "candidate_selection_policy": selection["candidate_selection_policy"],
            "assay_nomination_conflict": selection["assay_nomination_conflict"],
            "assay_candidate_ambiguity": selection.get("assay_candidate_ambiguity", "FALSE"),
            "evidence_mode": args.evidence_mode,
            "nuclear_current_ll": cur_ll, "nuclear_alt_ll": alt_ll, "nuclear_delta": delta,
            "nuclear_depth": ffloat(sc.get("nuclear_informative_depth") or sc.get("informative_depth"), 0.0),
            "nuclear_norm_delta": ffloat(sc.get("nuclear_depth_normalized_delta") or sc.get("depth_normalized_delta")),
            "fold_fraction": ffloat(fold.get("fold_support_fraction")), "folds_evaluable": fint(fold.get("folds_evaluable")),
            "nn_prob": ptet, "nn_qc": nn_qc, "nnrow": nnrow, "qc": qcrow,
            "species_cur": sp_cur, "species_alt": sp_alt, "mtrow": mtrow, "mt_alt": mt_status,
            "mt_delta": mt_delta, "mt_verification_mode": mt_verification_mode,
            "mt_proposed_component": mt_proposed_component, "mt_current_component": mt_current_component,
            "atacrow": atacrow, "atac_status": atac_status, "atac_delta": atac_delta,
            "multiplet_trigger": multiplet_trigger,
            "explicit_multiplet_evidence": explicit_multiplet_evidence,
            "current_identified_technical_multiplet": (
                clean(orig.get("type")).upper() == "D" and len(donor_components(cur_g)) == 2 and cur_g not in global_lines
            ),
            "dd_summary": dd_summary, "dd_pair": dd_pairs.get(cur_g, {}),
            "source_identity": clean(cand.get("source_identity")), "replaced_component": clean(cand.get("replaced_component")),
            "replacement_component": clean(cand.get("replacement_component")), "preserved_partner": clean(cand.get("preserved_partner")),
            "nuclear_confusability_status": transition_confusability(cur_g, best_alt or cur_g, panel_confusability),
            "singlet_library_relationship": singlet_relationship,
            "expected_composite_context": singlet_composite_context,
        })

    # Physical co-captures do not establish recurrence of intact unexpected
    # lines. Resolve capture-local occupancy before freezing event counts.
    min_event_cells = int(policy.get("event_min_cells", 10))
    origin_confidence = float(policy["nn_homotypic_prob_tet"])
    evidence_rows = [frozen_evidence(cell) for cell in cells]
    populations = CapturePopulations(evidence_rows, args.evidence_mode, min_event_cells, origin_confidence, meta.get(lib, {}))
    empirical = EmpiricalOccupancy(evidence_rows, populations, global_lines, meta.get(lib, {}), args.evidence_mode)
    for c, evidence_row in zip(cells, evidence_rows):
        current = c["current_donor"]
        proposed = canonical_genotype(c.get("best_alt") or current)
        endpoints = adjudicate_endpoints(populations, empirical, evidence_row, global_lines=global_lines,
                                         tetraploid_min=origin_confidence)
        current_occ, current_counts, c["current_physical_state"] = endpoints[current]
        status, counts, c["proposed_physical_state"] = endpoints[proposed]
        c.update(counts)
        c.update({"current_" + name: value for name, value in current_counts.items()})
        c["current_occupancy_status"] = current_occ
        c["occupancy_resolution_status"] = status
        c["competing_technical_state"] = (
            "M{" + "|".join(f"D[{d}]" for d in donor_components(proposed)) + "}"
            if status in {PAIR_CONFOUND, HOMOTET_CONFOUND, EMPIRICAL_DOUBLET} else "")

    del evidence_rows, populations, empirical
    component_counts, line_counts = Counter(), Counter()
    for c in cells:
        replacement = c["replacement_component"] or (donor_components(c["best_alt"])[0] if c["best_alt"] else "")
        evidence = derive_assay_adjudication(c, args.evidence_mode)
        c["measured_technical_proposal"] = c["capture_ploidy_context"] == "DIPLOID_ONLY" and measured_doublet_proposal(c["current_donor"], c["best_alt"],
            c["occupancy_resolution_status"], c["proposed_physical_state"], evidence)
        robust = evidence["supported_assignment"] == "PROPOSAL" and not c["measured_technical_proposal"]
        c["supports_line_event"] = robust
        if robust and c["best_alt"]:
            line_counts[canonical_genotype(c["best_alt"])] += 1
        if (
            replacement
            and robust
            and c.get("singlet_library_relationship") != "EXPECTED_COMPOSITE_COMPONENT_SINGLET"
        ):
            component_counts[replacement] += 1

    # The parent owns the anonymous file for the lifetime of both passes. The
    # descriptor goes to this capture alone, never through a shared pathname.
    with os.fdopen(fd, "wb", closefd=False) as frozen:
        pickle.dump(cells, frozen, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"RECONCILE {lib} frozen cells={len(cells)} seconds={monotonic()-started:.1f}", flush=True)
    return lib, component_counts, line_counts


def _decide_capture(task, *, args, policy, expected, global_donors, meta,
                    global_meta, capture_cultures, out_root, rep_root, auto_apply,
                    component_libraries, line_libraries):
    """Apply cohort recurrence and capture-level evidence, then release the capture memory."""
    n, fd, line_counts = task
    lib = f"lib{n}"
    started = monotonic()
    print(f"RECONCILE {lib} decisions started", flush=True)
    with os.fdopen(fd, "rb", closefd=False) as frozen:
        frozen.seek(0)
        cells = pickle.load(frozen)
    # After the only reader has loaded this capture, release its scratch space.
    os.ftruncate(fd, 0)
    explicit_expected_singlets, expected_donor_components, expected_composites_by_component = expected
    min_event_cells = int(policy.get("event_min_cells", 10))
    origin_confidence = float(policy["nn_homotypic_prob_tet"])
    current_donor_counts = Counter(c["current_donor"] for c in cells)
    event_context, line_event_context = {}, {}
    amendments, event_rows = [], []
    nlib = len(cells); by_component = defaultdict(list); source_counts = defaultdict(Counter)
    background_depth = [c["nuclear_depth"] for c in cells]
    for c in cells:
        replacement = c["replacement_component"] or (next((d for d in donor_components(c["best_alt"] or "") if d not in donor_components(c["current_donor"])), ""))
        robust = c["supports_line_event"]
        if not replacement or not c["best_alt"] or not robust:
            continue
        if c.get("singlet_library_relationship") == "EXPECTED_COMPOSITE_COMPONENT_SINGLET":
            continue
        by_component[replacement].append(c); source_counts[replacement][c["source_identity"] or c["current_donor"]] += 1
    for component, implicated in by_component.items():
        scount = source_counts[component]; primary, pn = scount.most_common(1)[0]; source_frac = pn / len(implicated)
        source_total = current_donor_counts[primary]
        source_implicated = pn
        displaced = source_implicated / source_total if source_total else 0.0
        preserved = frac(implicated, lambda c: bool(c["preserved_partner"]))
        recurrence = len(component_libraries[component]) > 1
        event_class, conf, reason = classify_event(len(implicated), nlib, source_frac, displaced, preserved, recurrence, policy)
        eid = f"{lib}:{component}"
        event_context[(lib, component)] = {
            "event_id": eid, "event_scope": "COMPONENT", "event_class": event_class, "event_confidence": conf, "event_reason": reason,
            "unexpected_component": component, "n_implicated": len(implicated), "nlib": nlib,
            "primary_source": primary, "source_frac": source_frac, "source_entropy": entropy(scount),
            "source_total": source_total, "source_implicated": source_implicated, "displaced": displaced,
            "preserved": preserved, "recurrence": recurrence, "implicated": implicated, "background_depth": background_depth,
        }


    # Exact-identity events take precedence over component events.
    nlib = len(cells)
    background_depth = [c["nuclear_depth"] for c in cells]
    by_line = defaultdict(list)
    for c in cells:
        g = canonical_genotype(c.get("best_alt") or "")
        if not g or clean(c.get("candidate", {}).get("expected_genotype_status")) == "EXPECTED":
            continue
        if clean(c.get("candidate", {}).get("biological_admissibility")) not in {"SINGLET_IDENTITY_CANDIDATE", "BIOLOGICAL_SINGLE_CELL_ALLOWED"}:
            continue
        if c["supports_line_event"]:
            by_line[g].append(c)
    for genotype, implicated in by_line.items():
        n = len(implicated)
        comps = donor_components(genotype)
        singlet_relationship, singlet_composite_context = classify_singlet_library_relationship(
            genotype,
            explicit_expected_singlets.get(lib, set()),
            expected_donor_components.get(lib, set()),
            expected_composites_by_component.get(lib, {}),
            globally_valid=(len(comps) != 1 or comps[0] in global_donors),
        )
        scount = Counter(c["source_identity"] or c["current_donor"] for c in implicated)
        primary, pn = scount.most_common(1)[0]
        source_frac = pn / n if n else 0.0
        source_total = current_donor_counts[primary]
        source_implicated = pn
        displaced = source_implicated / source_total if source_total else 0.0
        preserved = frac(implicated, lambda c: bool(c["preserved_partner"]))
        recurrence = len(line_libraries[genotype]) > 1
        mt_line_support = sum(
            c.get("mt_verification_mode") == "DISJOINT_REAL_LINE_COMPONENT" and c.get("mt_alt") == "SUPPORTS_ALTERNATIVE"
            for c in implicated
        )
        mt_line_current = sum(
            c.get("mt_verification_mode") == "DISJOINT_REAL_LINE_COMPONENT" and c.get("mt_alt") == "SUPPORTS_CURRENT"
            for c in implicated
        )
        if n < min_event_cells:
            event_class = "BELOW_EVENT_MASS_THRESHOLD"
            conf = "INSUFFICIENT"
            if singlet_relationship == "EXPECTED_COMPOSITE_COMPONENT_SINGLET":
                reason = (
                    f"{n} robust cells support residual component singlet {genotype}, explained by "
                    f"library-expected composite genotype(s) {singlet_composite_context}; below event_min_cells={min_event_cells}"
                )
            else:
                reason = f"{n} robust cells support exact unexpected identity {genotype}; below event_min_cells={min_event_cells}"
        elif len(comps) == 2:
            occupancy_unresolved = any(
                c.get("occupancy_resolution_status") == "DONOR_PAIR_CELLULAR_ORIGIN_UNRESOLVED"
                for c in implicated
            )
            same_donor_unresolved = any(
                c.get("occupancy_resolution_status") == HOMOTET_CONFOUND for c in implicated)
            population_unmeasured = any(
                c.get("occupancy_resolution_status") == UNMEASURED for c in implicated)
            if population_unmeasured:
                event_class = UNMEASURED
                conf = "INSUFFICIENT"
                reason = (f"{n} cells support donor composition {genotype}; independent "
                          "barcode-level nuclear and ploidy observations are insufficient "
                          "to evaluate local diploid populations")
            elif same_donor_unresolved:
                event_class = HOMOTET_CONFOUND
                conf = "SUGGESTIVE"
                reason = (f"{n} cells support the donor in {genotype}; a same-donor diploid "
                          "population was independently observed in this capture")
            elif occupancy_unresolved:
                event_class = "DONOR_PAIR_CELLULAR_ORIGIN_UNRESOLVED"
                conf = "STRONG" if recurrence else "SUGGESTIVE"
                reason = (
                    f"{n} robust cells support donor composition {genotype}, but both donor singlets "
                    "are independently present in this library; intact T[A+B] and technical "
                    "M{D[A]|D[B]} occupancy are not distinguished by the available evidence"
                )
            else:
                event_class = "LIKELY_UNEXPECTED_INTACT_BIOLOGICAL_LINE"
                conf = "DECISIVE" if recurrence else "STRONG"
                reason = f"{n} robust cells converge on the same globally real, library-unexpected biological line without a local two-singlet occupancy confound"
            if mt_line_support or mt_line_current:
                reason += f"; donor-level MT supports a proposed-unique component in {mt_line_support}/{n} cells and a current-unique component in {mt_line_current}/{n} cells"
        elif singlet_relationship == "EXPECTED_COMPOSITE_COMPONENT_SINGLET":
            event_class = "EXPECTED_COMPOSITE_COMPONENT_SINGLET_POPULATION"
            conf = "STRONG"
            reason = (
                f"{n} robust cells converge on donor {genotype}, which is not explicitly expected as a singlet "
                f"but is a component of library-expected composite genotype(s): {singlet_composite_context}"
            )
        else:
            event_class = "LIKELY_UNEXPECTED_SINGLET_POPULATION"
            conf = "DECISIVE" if recurrence else "STRONG"
            reason = f"{n} robust cells converge on the same globally real donor identity absent from the library expected donor-component universe"
        line_event_context[(lib, genotype)] = {
            "event_id": f"{lib}:identity:{genotype}", "event_scope": "EXACT_IDENTITY",
            "event_class": event_class, "event_confidence": conf, "event_reason": reason,
            "unexpected_component": genotype, "n_implicated": n, "nlib": nlib,
            "primary_source": primary, "source_frac": source_frac, "source_entropy": entropy(scount),
            "source_total": source_total, "source_implicated": source_implicated, "displaced": displaced,
            "preserved": preserved, "recurrence": recurrence, "implicated": implicated, "background_depth": background_depth,
            "singlet_library_relationship": singlet_relationship,
            "expected_composite_context": singlet_composite_context,
            "contributes_to_library_exchange_evidence": (
                singlet_relationship == "UNEXPECTED_SINGLET" and n >= min_event_cells
            ),
        }

    lib_rows = []
    for c in cells:
        replacement = c["replacement_component"] or (next((d for d in donor_components(c["best_alt"] or "") if d not in donor_components(c["current_donor"])), ""))
        exact_g = canonical_genotype(c.get("best_alt") or "")
        ev = line_event_context.get((lib, exact_g))
        if ev is None:
            ev = event_context.get((lib, replacement), {"event_id": "", "event_scope": "NONE", "event_class": "NO_METADATA_PROBLEM", "event_confidence": "INSUFFICIENT"})
        if c["measured_technical_proposal"]:
            ev = {}
        c["event_class"] = ev.get("event_class", "NO_METADATA_PROBLEM"); c["event_confidence"] = ev.get("event_confidence", "INSUFFICIENT")
        c["alternative_line_event_mass"] = line_counts.get(exact_g, 0)
        action, confidence, applied, reasons = decision_for_cell(c, policy, auto_apply)
        if c["nnrow"].get("nn_capture_limitation"):
            reasons.append(c["nnrow"]["nn_capture_limitation"])
        proposed_g = c["best_alt"] or c["current_donor"]
        cand_ploidy = clean(c["candidate"].get("biological_ploidy"))
        cand_state = clean(c["candidate"].get("state_notation"))
        cand_droplet = clean(c["candidate"].get("droplet_state"))
        current_ploidy = clean(c["ref"].get("ploidy"))
        current_identified_multiplet = bool(c.get("current_identified_technical_multiplet"))
        if current_identified_multiplet:
            comps_now = donor_components(c["current_donor"])
            current_ploidy = "UNRESOLVED_MULTIPLET"
            current_state = "M{" + "|".join(f"D[{x}]" for x in comps_now) + "}"
        else:
            if not current_ploidy:
                current_ploidy = "TETRAPLOID" if len(donor_components(c["current_donor"])) == 2 else "DIPLOID"
            current_state = biological_state(c["current_donor"], current_ploidy)
        reconciled_g = proposed_g if applied and action in {"REASSIGN_GENOTYPE", "RECLASSIFY_PLOIDY"} else c["current_donor"]
        if applied and action == "REASSIGN_GENOTYPE":
            reconciled_ploidy = cand_ploidy if cand_ploidy in {"DIPLOID", "TETRAPLOID"} else current_ploidy
            reconciled_state = cand_state or biological_state(reconciled_g, reconciled_ploidy)
        elif action == "RECLASSIFY_PLOIDY" and applied:
            reconciled_ploidy = "TETRAPLOID" if len(donor_components(reconciled_g)) == 2 else "DIPLOID"
            reconciled_state = biological_state(reconciled_g, reconciled_ploidy)
        else:
            reconciled_state = current_state
            reconciled_ploidy = current_ploidy
        # An applied biological-identity correction must not inherit the
        # old unmade-pair label. Held proposals still use the retained
        # current genotype; independent occupancy evidence is preserved.
        from identity_reconciliation_common import released_physical_state
        endpoint_row = dict(c, comparison_current_assignment=c["current_donor"], nominated_proposal=proposed_g,
            final_action=action, nn_supported_ploidy=nn_supported_ploidy({
                "nn_qc_pass": c["nn_qc"], "nn_prob_tetraploid": c["nn_prob"],
                "nn_ploidy_call": c["nnrow"].get("ploidy_call") or c["nnrow"].get("predicted_ploidy"),
            }, origin_confidence))
        measured_pair = confirmed_doublet_proposal(endpoint_row, args.evidence_mode)
        droplet_state = released_physical_state(endpoint_row, measured_pair or reconciled_g, args.evidence_mode)
        if droplet_state == "TECHNICAL_MULTIPLET":
            reconciled_ploidy = "UNRESOLVED_MULTIPLET"
            reconciled_state = "M{" + "|".join(f"D[{d}]" for d in donor_components(measured_pair)) + "}"
        elif droplet_state != "SINGLE_CELL":
            from identity_reconciliation_common import released_biological_ploidy
            support = derive_assay_adjudication(endpoint_row, args.evidence_mode)["supported_assignment"]
            supported = ((support == "CURRENT" and reconciled_g == c["current_donor"]) or
                         (support == "PROPOSAL" and reconciled_g == proposed_g) or
                         (action == "RECLASSIFY_PLOIDY" and applied))
            endpoint_row["donor_release_basis"] = "SUPPORTED_ENDPOINT" if supported else ""
            reconciled_ploidy = released_biological_ploidy(endpoint_row, reconciled_g, droplet_state, "READY")
            reconciled_state = (biological_state(reconciled_g, reconciled_ploidy)
                                if reconciled_ploidy == "TETRAPLOID" else "UNRESOLVED")
        current_uid_meta = proposed_uid_metadata(lib, c["current_donor"], meta, global_meta)
        original_uid_meta = proposed_uid_metadata(lib, c["original_demux"], meta, global_meta)
        proposed_uid_meta = proposed_uid_metadata(lib, proposed_g, meta, global_meta)
        reconciled_uid_meta = proposed_uid_metadata(lib, reconciled_g, meta, global_meta)
        if droplet_state in {"TECHNICAL_MULTIPLET", "CELLULAR_ORIGIN_UNRESOLVED", "UNKNOWN"}:
            reconciled_uid_meta = {
                "uid_resolution_status": ("TECHNICAL_MULTIPLET_NO_SINGLE_UID" if droplet_state == "TECHNICAL_MULTIPLET"
                                          else "UNRESOLVED_CELLULAR_ORIGIN"),
                "uid_resolution_basis": "SINGLE_CELL_SOURCE_UNRESOLVED",
            }
        uid_status = clean(reconciled_uid_meta.get("uid_resolution_status")) or "NO_LIBRARY_METADATA_MATCH"
        uid = clean(reconciled_uid_meta.get("uid"))
        proposed_uid_status = clean(proposed_uid_meta.get("uid_resolution_status"))
        if proposed_uid_status == "EXACT_LIBRARY_METADATA_MATCH": reasons.append("UID_EXACT_LIBRARY_METADATA_MATCH")
        elif proposed_uid_status == "MULTIPLE_EXPECTED_UIDS_SAME_GENOTYPE": reasons.append("UID_SET_FROM_COLOADED_EQUIVALENT_LINES")
        elif proposed_uid_status == "EXACT_GLOBAL_METADATA_MATCH": reasons.append("UID_EXACT_GLOBAL_METADATA_MATCH")
        elif proposed_uid_status == "MULTIPLE_GLOBAL_UIDS_SAME_GENOTYPE": reasons.append("UID_GLOBAL_SET_FOR_UNEXPECTED_LINE")
        else: reasons.append("UID_NOT_FOUND_FOR_PROPOSED_IDENTITY")
        singlet_relationship, singlet_composite_context = classify_singlet_library_relationship(
            proposed_g,
            explicit_expected_singlets.get(lib, set()),
            expected_donor_components.get(lib, set()),
            expected_composites_by_component.get(lib, {}),
            globally_valid=(len(donor_components(proposed_g)) != 1 or donor_components(proposed_g)[0] in global_donors),
        )
        if singlet_relationship == "EXPECTED_COMPOSITE_COMPONENT_SINGLET":
            reasons.append("SINGLET_IS_COMPONENT_OF_LIBRARY_EXPECTED_COMPOSITE")
        exchange_eligible = bool(
            ev.get("contributes_to_library_exchange_evidence")
            and exact_g == proposed_g
            and c["supports_line_event"]
        )
        meta_row = meta.get(lib, {}).get(reconciled_g, {})
        global_row = global_meta.get(reconciled_g, {})
        score = c["score"]; current_score = c["current_score"]; q = c["qc"]; mtrow = c["mtrow"]; atacrow = c["atacrow"]
        row = {
            "library": lib, "barcode": c["barcode"], "original_demux_assignment": c["original_demux"],
            "donor_challenger_status": c["donor_challenger_status"],
            "rna_identity_evidence_state": c["rna_identity_evidence_state"],
            "atac_identity_evidence_state": c["atac_identity_evidence_state"],
            "rna_best_identity": c["rna_best_identity"], "atac_best_identity": c["atac_best_identity"],
            "assay_nominated_identities": c["assay_nominated_identities"],
            "candidate_selection_policy": c["candidate_selection_policy"],
            "assay_nomination_conflict": c["assay_nomination_conflict"],
            "assay_candidate_ambiguity": c.get("assay_candidate_ambiguity", "FALSE"),
            "application_mode": "AUTO_APPLY" if auto_apply else "REVIEW_ONLY",
            "original_demux_type": c["orig"].get("type", ""), "current_refined_assignment": canonical_genotype(c["ref"].get("refined_assignment", "")),
            "current_ploidy": clean(c["ref"].get("ploidy")), "current_droplet_flag": clean(c["ref"].get("droplet_flag")),
            "current_quad_pattern_score": clean(c["ref"].get("quad_pattern_score")),
            "explicit_multiplet_evidence": bool(c.get("explicit_multiplet_evidence")),
            "proposed_state": cand_state or biological_state(proposed_g, cand_ploidy),
            "proposed_donor_genotype": proposed_g, "proposed_biological_ploidy": cand_ploidy or "UNRESOLVED",
            "proposed_droplet_state": "TECHNICAL_MULTIPLET_CANDIDATE" if cand_droplet == "TECHNICAL_MULTIPLET_CANDIDATE" else "SINGLE_CELL",
            "proposed_droplet_constituents": clean(c["candidate"].get("droplet_constituents")),
            "proposed_global_biological_status": clean(c["candidate"].get("project_genotype_status")) or "CURRENT_STATE",
            "proposed_library_expected_status": clean(c["candidate"].get("expected_genotype_status")) or "CURRENT_STATE",
            "proposed_biological_admissibility": clean(c["candidate"].get("biological_admissibility")) or "CURRENT_STATE",
            "singlet_library_relationship": singlet_relationship,
            "expected_composite_context": singlet_composite_context,
            "library_exchange_evidence_eligible": exchange_eligible,
            **{field: c[field] for field in CAPTURE_RELEASE_FIELDS},
            "occupancy_resolution_status": c.get("occupancy_resolution_status", "NOT_APPLICABLE"),
            "callable_diploid_donors": c["callable_diploid_donors"],
            "current_occupancy_status": c["current_occupancy_status"],
            **{key: c["nnrow"].get(key, "") for key in CONTROL_SOURCE_FIELDS},
            "empirical_mt": c.get("empirical_mt", ""),
            "empirical_mt_pair_evidence": c.get("empirical_mt_pair_evidence", ""),
            "empirical_parent_species": c.get("empirical_parent_species", ""),
            "current_physical_state": c["current_physical_state"],
            "proposed_physical_state": c["proposed_physical_state"],
            **{"current_" + field: c.get("current_" + field, "") for field in OCCUPANCY_FIELDS},
            "competing_technical_state": c.get("competing_technical_state", ""),
            **{field: c.get(field, "") for field in OCCUPANCY_FIELDS},
            "proposed_uid": proposed_uid_meta.get("uid", ""),
            "proposed_uid_candidate_count": proposed_uid_meta.get("uid_candidate_count", 0),
            "proposed_uid_candidates": proposed_uid_meta.get("uid_candidates", ""),
            "proposed_uid_resolution_status": proposed_uid_meta.get("uid_resolution_status", ""),
            "proposed_uid_resolution_basis": proposed_uid_meta.get("uid_resolution_basis", ""),
            "proposed_uid_resolution_scope": proposed_uid_meta.get("uid_resolution_scope", ""),
            "reconciled_state": reconciled_state, "reconciled_donor_genotype": reconciled_g,
            "reconciled_biological_ploidy": reconciled_ploidy, "reconciled_droplet_state": droplet_state,
            "current_uid": current_uid_meta.get("uid", ""),
            "current_uid_candidates": current_uid_meta.get("uid_candidates", ""),
            "current_uid_candidate_count": current_uid_meta.get("uid_candidate_count", 0),
            "current_uid_resolution_status": current_uid_meta.get("uid_resolution_status", "UNAVAILABLE"),
            "original_uid": original_uid_meta.get("uid", ""), "reconciled_uid": uid, "uid_candidate_count": reconciled_uid_meta.get("uid_candidate_count", 0),
            "uid_candidates": reconciled_uid_meta.get("uid_candidates", ""), "uid_resolution_status": uid_status,
            "uid_resolution_basis": reconciled_uid_meta.get("uid_resolution_basis", ""), "uid_resolution_scope": reconciled_uid_meta.get("uid_resolution_scope", ""),
            "uid_member_details": meta_row.get("uid_member_details", ""),
            "fz_batch_candidates": meta_row.get("fz_batches", global_row.get("fz_batches", "")),
            "corrected_fzgrp_candidates": meta_row.get("corrected_fzgrps", global_row.get("corrected_fzgrps", "")),
            "rna_score_model": c["score"].get("rna_score_model", "RAW_NUCLEAR_LIKELIHOOD"),
            "rna_candidate_fit_status": c["score"].get("rna_candidate_fit_status", "NOT_REQUESTED"),
            "rna_raw_alternative_ll": c["score"].get("raw_nuclear_log_likelihood", "NA"),
            "nuclear_current_ll": c["nuclear_current_ll"], "nuclear_alternative_ll": c["nuclear_alt_ll"], "nuclear_delta_ll": c["nuclear_delta"],
            "nuclear_rank": score.get("rank_within_candidates", ""), "nuclear_informative_depth": c["nuclear_depth"],
            "nuclear_dosage_concordance_current": current_score.get("dosage_concordance", ""), "nuclear_dosage_concordance_alternative": score.get("dosage_concordance", ""),
            "nuclear_residual_current": current_score.get("residual_mismatch", ""), "nuclear_residual_alternative": score.get("residual_mismatch", ""),
            "nuclear_fold_support_fraction": c["fold_fraction"], "nuclear_status": score.get("score_status", "MISSING") if score else "MISSING",
            "nn_prob_tetraploid": c["nn_prob"], "nn_ploidy_call": c["nnrow"].get("ploidy_call", c["nnrow"].get("predicted_ploidy", "")), "nn_qc_pass": c["nn_qc"],
            "species_current_status": c["species_cur"], "species_alternative_status": c["species_alt"], "species_relation": q.get("species_relation", ""),
            "mt_current_status": "SUPPORTS_CURRENT" if c["mt_alt"] == "SUPPORTS_CURRENT" else "", "mt_alternative_status": c["mt_alt"],
            "mt_verification_mode": c.get("mt_verification_mode", "NOT_APPLICABLE"),
            "mt_proposed_component": c.get("mt_proposed_component", ""), "mt_current_component": c.get("mt_current_component", ""),
            "mt_best_identity": mtrow.get("mt_best_identity", ""), "mt_second_identity": mtrow.get("mt_second_identity", ""), "mt_delta_ll": c["mt_delta"],
            "mt_sites_used": mtrow.get("mt_sites_used", ""), "mt_molecules_used": mtrow.get("mt_molecules_used", ""),
            "mt_haplotype_resolution": mtrow.get("mt_haplotype_resolution", ""), "mt_fit_status": mtrow.get("mt_fit_status", ""),
            "mt_score_schema_version": mtrow.get("schema_version", ""),
            "mt_evidence_tier": mtrow.get("mt_evidence_tier", ""),
            "mt_comparison_scope": mtrow.get("mt_comparison_scope", ""),
            "mt_pairwise_evidence": mtrow.get("mt_pairwise_evidence", ""),
            "mt_unresolved_competitors": mtrow.get("mt_unresolved_competitors", ""),
            "mt_uncertainty_policy": mtrow.get("mt_uncertainty_policy", ""),
            "mt_consumer_reason": mtrow.get("mt_consumer_reason", ""),
            "atac_current_status": "ATAC_SUPPORTS_CURRENT" if c["atac_status"] == "ATAC_SUPPORTS_CURRENT" else "",
            "atac_alternative_status": c["atac_status"], "atac_delta_ll": c["atac_delta"],
            "atac_informative_depth": atacrow.get("atac_informative_depth", atacrow.get("informative_depth", "")), "atac_status": c["atac_status"],
            "source_identity": c["source_identity"], "replaced_component": c["replaced_component"], "replacement_component": replacement,
            "preserved_partner": c["preserved_partner"], "event_id": ev.get("event_id", ""), "event_class": ev.get("event_class", "NO_METADATA_PROBLEM"),
            "event_confidence": ev.get("event_confidence", "INSUFFICIENT"), "alternative_line_event_mass": c.get("alternative_line_event_mass", 0), "final_action": action, "decision_confidence": confidence,
            "reassignment_applied": applied, "decision_reason_codes": ",".join(sorted(set(reasons))),
            "decision_reason": "; ".join(r.replace("_", " ").lower() for r in reasons), "policy_version": clean(policy.get("policy_version")) or POLICY_VERSION,
            "schema_version": SCHEMA_VERSION,
        }
        lib_rows.append(row)
        if (
            applied
            and reconciled_g != c["current_donor"]
            and singlet_relationship != "EXPECTED_COMPOSITE_COMPONENT_SINGLET"
            and uid_status in {"NO_LIBRARY_METADATA_MATCH", "METADATA_CONFLICT", "MISSING_UID_MAPPING"}
        ):
            amendments.append({
                "library": lib, "proposed_donor_genotype": reconciled_g, "uid_resolution_scope": row["uid_resolution_scope"],
                "reconciled_uid": uid, "uid_candidate_count": row["uid_candidate_count"], "uid_candidates": row["uid_candidates"],
                "uid_resolution_status": uid_status,
                "proposed_metadata_event": row["event_class"],
                "supporting_libraries": lib, "confidence": confidence, "reason": row["decision_reason"],
            })

    before_origin = monotonic()
    print(f"RECONCILE {lib} measuring diploid origin and cassette expression", flush=True)
    markers = None
    if getattr(args, "saved_marker_decisions", None):
        from refresh_identity_ploidy import stored_markers
        markers = stored_markers(args.saved_marker_decisions, lib, lib_rows)
    origin_rows, culture_rows = annotate_decisions(
        lib_rows, lib, capture_cultures, getattr(args, "mapping_input_root", ""),
        origin_confidence, args.evidence_mode, markers=markers, population_min_cells=min_event_cells)
    print(f"RECONCILE {lib} origin evidence={monotonic()-before_origin:.1f}s; writing decisions", flush=True)
    lib_dir = out_root
    _write_reconciled_cells(str(lib_dir / f"{lib}.reconciled_cells.tsv.gz"), lib_rows, CELL_FIELDS)
    _write_reconciled_cells(str(lib_dir / f"{lib}.changed_cells.tsv.gz"), [r for r in lib_rows if r["reassignment_applied"]], CELL_FIELDS)
    _write_reconciled_cells(str(lib_dir / f"{lib}.technical_multiplets.tsv.gz"), [r for r in lib_rows if r["reconciled_droplet_state"] == "TECHNICAL_MULTIPLET"], CELL_FIELDS)
    _write_reconciled_cells(str(lib_dir / f"{lib}.review_queue.tsv.gz"), [r for r in lib_rows if (not r["reassignment_applied"]) and r["final_action"] != "KEEP"], CELL_FIELDS)
    if args.write_reconciled_assignments:
        simple = []
        for r in lib_rows:
            if r["reconciled_droplet_state"] != "SINGLE_CELL" or not clean(r["reconciled_donor_genotype"]): continue
            comps = donor_components(r["reconciled_donor_genotype"])
            typ = "D" if clean(r["reconciled_biological_ploidy"]).upper() == "TETRAPLOID" else "S"
            score = r["nuclear_delta_ll"] if r["reassignment_applied"] else "NA"
            simple.append((r["barcode"], r["reconciled_donor_genotype"], typ, score))
        write_headerless_tsv(str(lib_dir / f"{lib}.reconciled_single_cell.assignments"), simple)
    # concise per-library report
    changed = sum(bool(r["reassignment_applied"]) for r in lib_rows)
    decisive_proposed = sum(r["decision_confidence"] == "DECISIVE" and not r["reassignment_applied"] and r["final_action"] != "KEEP" for r in lib_rows)
    below_event_mass_review = sum(
        r["final_action"] == "REVIEW_UNEXPECTED_IDENTITY"
        and r.get("singlet_library_relationship") != "EXPECTED_COMPOSITE_COMPONENT_SINGLET"
        and "ALTERNATIVE_LINE_BELOW_EVENT_MASS_THRESHOLD" in r["decision_reason_codes"]
        for r in lib_rows
    )
    below_autoapply_mass_review = sum(
        r["final_action"] == "REVIEW_UNEXPECTED_IDENTITY"
        and r.get("singlet_library_relationship") != "EXPECTED_COMPOSITE_COMPONENT_SINGLET"
        and "ALTERNATIVE_LINE_BELOW_AUTOAPPLY_MASS_THRESHOLD" in r["decision_reason_codes"]
        for r in lib_rows
    )
    exact_events_clearing_mass = sum(
        1 for (elib, _), e in line_event_context.items()
        if elib == lib and e.get("event_confidence") in {"STRONG", "DECISIVE"}
    )
    residual_component_singlet_events = sum(
        1 for (elib, _), e in line_event_context.items()
        if elib == lib and e.get("event_class") == "EXPECTED_COMPOSITE_COMPONENT_SINGLET_POPULATION"
    )
    unexpected_singlet_events = sum(
        1 for (elib, _), e in line_event_context.items()
        if elib == lib and e.get("event_class") == "LIKELY_UNEXPECTED_SINGLET_POPULATION"
    )
    multip = sum(r["reconciled_droplet_state"] == "TECHNICAL_MULTIPLET" for r in lib_rows)
    pair_origin_reviews = sum(r["final_action"] == "REVIEW_CELLULAR_ORIGIN" for r in lib_rows)
    homotet_origin_reviews = sum(r["final_action"] == "REVIEW_HOMOTET_OCCUPANCY" for r in lib_rows)
    tech_candidates_path = os.path.join(args.candidate_root, f"{lib}.technical_multiplet_candidates.tsv.gz")
    tech_candidates_n = len(read_optional_tsv(tech_candidates_path))
    dd = cells[0].get("dd_summary", {}) if cells else {}
    dd_status = clean(dd.get("status")) or "NOT_RUN"
    dd_rate = clean(dd.get("doublet_rate")) or "NA"
    mt_disjoint_support = sum(
        c.get("mt_verification_mode") == "DISJOINT_REAL_LINE_COMPONENT" and c.get("mt_alt") == "SUPPORTS_ALTERNATIVE"
        for c in cells
    )
    reference_counts, pair_reasons = Counter(), Counter()
    for row in lib_rows:
        count_reference_coverage(reference_counts, row, pair_reasons)
    (rep_root / f"{lib}.md").write_text(
        f"# {lib} identity reconciliation\n\nCells: {len(lib_rows)}  \nApplied changes: {changed}  \nDecisive proposals held for review: {decisive_proposed}  \nExpected singlets in library metadata: {len(explicit_expected_singlets.get(lib, set()))}  \nResidual expected-composite component singlet populations: {residual_component_singlet_events}  \nGenuinely unexpected singlet populations: {unexpected_singlet_events}  \nDonor-pair cellular-origin ambiguities held: {pair_origin_reviews}  \nHomotet/same-donor-doublet ambiguities held: {homotet_origin_reviews}  \nUnexpected-identity observations below event mass (<{int(policy.get('event_min_cells', 10))}): {below_event_mass_review}  \nCoherent unexpected identities held below auto-apply mass (<{int(policy.get('unexpected_line_autoapply_min_cells', 100))}): {below_autoapply_mass_review}  \nExact identity events clearing event mass: {exact_events_clearing_mass}  \nDisjoint-line MT corroborations: {mt_disjoint_support}  \nGenotype-identifiable current technical multiplets: {multip}  \nAdditional technical-multiplet candidates: {tech_candidates_n}  \nDoublet Dragon context: {dd_status} (diploid-resolvable rate={dd_rate})  \nEvidence mode: {args.evidence_mode}  \nAuto-apply enabled: {'yes' if auto_apply else 'no'}  \nAmbient RNA evaluated: no\n\n{reference_coverage_text(reference_counts, pair_reasons)}\n\nResidual parental/component singlets are donors not explicitly expected as singlets but represented in an expected composite genotype in this library.  \nUnexpected singlets are globally real donors absent from the library expected donor-component universe.\n\n"
    )

    # Event rows after decisions. Exact-identity events are emitted separately
    # from component events so downstream review can distinguish the two scopes.
    combined_events = list(event_context.items()) + list(line_event_context.items())
    for (lib, component), ev in sorted(combined_events, key=lambda x: (x[0][0], x[1].get("event_scope", ""), x[0][1])):
        imp = ev["implicated"]; n = len(imp)
        event_identity = canonical_genotype(ev.get("unexpected_component") or component)
        uid_meta = proposed_uid_metadata(lib, event_identity, meta, global_meta)
        event_rows.append({
            "event_id": ev["event_id"], "library": lib, "event_scope": ev.get("event_scope", "COMPONENT"), "unexpected_component": event_identity, "n_implicated_cells": n,
            "fraction_library_implicated": n / ev["nlib"] if ev["nlib"] else math.nan,
            "primary_source_identity": ev["primary_source"], "primary_source_fraction": ev["source_frac"], "source_identity_entropy": ev["source_entropy"],
            "primary_replaced_component": Counter(c["replaced_component"] for c in imp if c["replaced_component"]).most_common(1)[0][0] if any(c["replaced_component"] for c in imp) else "",
            "fraction_primary_source_displaced": ev["displaced"], "n_primary_source_remaining": max(0, ev["source_total"] - ev["source_implicated"]),
            "fraction_event_from_primary_source": ev["source_frac"], "partner_preservation_fraction": ev["preserved"],
            "transition_type_summary": ",".join(f"{k}:{v}" for k,v in Counter((c["source_identity"] or c["current_donor"]) + "->" + (c["best_alt"] or "") for c in imp).most_common()),
            "fraction_nn_diploid": math.nan,  # The NN supplies no diploid-specific evidence.
            "fraction_nn_high_tet": frac(imp, lambda c: c["nn_qc"] and nn_call_agrees(c["nnrow"].get("ploidy_call") or c["nnrow"].get("predicted_ploidy"), c["nn_prob"]) and c["nn_prob"] >= origin_confidence),
            "median_nn_prob_tet": med(c["nn_prob"] for c in imp),
            "fraction_mt_supports_alternative": frac(imp, lambda c: c["mt_alt"] == "SUPPORTS_ALTERNATIVE"),
            "fraction_mt_supports_current": frac(imp, lambda c: c["mt_alt"] == "SUPPORTS_CURRENT"),
            "fraction_mt_unresolved": frac(imp, lambda c: c["mt_alt"] in {"MISSING", "NONDISCRIMINATING"}),
            "fraction_atac_supports_alternative": frac(imp, lambda c: c["atac_status"] == "ATAC_SUPPORTS_ALTERNATIVE"),
            "fraction_atac_supports_current": frac(imp, lambda c: c["atac_status"] == "ATAC_SUPPORTS_CURRENT"),
            "fraction_atac_unavailable": frac(imp, lambda c: c["atac_status"] in {"ATAC_NOT_REQUESTED", "ATAC_UNAVAILABLE", "ATAC_INSUFFICIENT"}),
            "fraction_site_fold_replicated": frac(imp, lambda c: math.isfinite(c["fold_fraction"]) and c["fold_fraction"] >= float(policy.get("site_fold_support_fraction", 0.6))),
            "median_depth_implicated": med(c["nuclear_depth"] for c in imp), "median_depth_background": med(ev["background_depth"]),
            "fraction_low_information_implicated": frac(imp, lambda c: c["nuclear_depth"] < float(policy.get("nuclear_low_information_depth", 10))),
            "fraction_low_information_background": frac(ev["background_depth"], lambda d: d < float(policy.get("nuclear_low_information_depth", 10))),
            "species_consistency": frac(imp, lambda c: c["species_alt"] != "CONTRADICTS"),
            "related_library_recurrence": "YES" if ev.get("recurrence") else "NO", "reciprocal_event_id": "",
            "nuclear_confusability_status": (
                "INDISTINGUISHABLE_ON_PANEL" if any(c.get("nuclear_confusability_status") == "INDISTINGUISHABLE_ON_PANEL" for c in imp)
                else "DISTINGUISHABLE_ON_PANEL" if imp and all(c.get("nuclear_confusability_status") in {"DISTINGUISHABLE_ON_PANEL", "NOT_APPLICABLE"} for c in imp)
                else "MIXED_OR_NOT_EVALUATED"
            ), "reconciled_uid": uid_meta.get("uid", ""),
            "uid_candidate_count": uid_meta.get("uid_candidate_count", 0), "uid_candidates": uid_meta.get("uid_candidates", ""),
            "uid_resolution_status": uid_meta.get("uid_resolution_status", "NO_LIBRARY_METADATA_MATCH"), "uid_resolution_basis": uid_meta.get("uid_resolution_basis", ""),
            "uid_resolution_scope": uid_meta.get("uid_resolution_scope", ""), "uid_member_details": "",
            "singlet_library_relationship": ev.get("singlet_library_relationship", "NOT_SINGLET"),
            "expected_composite_context": ev.get("expected_composite_context", ""),
            "contributes_to_library_exchange_evidence": bool(ev.get("contributes_to_library_exchange_evidence", False)),
            "event_class": ev["event_class"], "event_confidence": ev["event_confidence"], "event_reason": ev["event_reason"],
        })


    # Each barcode has exactly one final genotype and occurs once in its
    # capture. A genotype histogram suffices for all donor-union coverages.
    single_cell_genotypes = Counter(
        tuple(donor_components(canonical_genotype(row["reconciled_donor_genotype"])))
        for row in lib_rows if row["reconciled_droplet_state"] == "SINGLE_CELL"
    )
    print(f"RECONCILE {lib} decisions complete cells={len(lib_rows)} seconds={monotonic()-started:.1f}", flush=True)
    # Transient MEX/workbook read failures are explicitly recorded as missing
    # evidence in this run. Give a later invocation an opportunity to recover.
    reusable = not (capture_cultures.source and capture_cultures.problem) and not any(
        str(row.get("marker_assay_status", "")).startswith("INVALID_FILTERED_MEX") for row in lib_rows)
    return (lib, len(lib_rows), changed, single_cell_genotypes,
            event_rows, amendments, origin_rows, culture_rows, reusable)


def _reconcile_main(args):
    from reconcile_run_reuse import PublishedCaptureReuse
    out_root, rep_root = Path(args.output_root), Path(args.reports_root)
    out_root.mkdir(parents=True, exist_ok=True)
    rep_root.mkdir(parents=True, exist_ok=True)
    libs = parse_library_spec(args.libraries)
    if not libs or getattr(args, "workers", 1) < 1:
        raise ValueError("--workers must be positive and at least one library must be selected")
    reuse = PublishedCaptureReuse(args, libs, __file__)
    if reuse.unchanged():
        print(f"RECONCILE reused completed decisions for all {len(libs)} libraries", flush=True)
        return 0
    selected = {f"lib{n}" for n in libs}
    scope_start = monotonic()
    print("RECONCILE checking scope of previous decision and final ledgers", flush=True)
    _protect_broader_ledger(out_root / "all_libraries.reconciled_cells.tsv.gz", selected)
    _protect_broader_ledger(out_root.parent / "aggregate" / "identity_reconciliation_final_cells.tsv.gz", selected)
    print(f"RECONCILE previous ledger scope checked in {monotonic()-scope_start:.1f}s", flush=True)
    with TemporaryDirectory(prefix=".reconcile.", dir=out_root) as decisions, \
            TemporaryDirectory(prefix=".reconcile.", dir=rep_root) as reports:
        staged_decisions, staged_reports = Path(decisions), Path(reports)
        _run_reconcile(args, staged_decisions, staged_reports, reuse)
        reuse.verify_inputs()
        # Readers use this manifest as the commit marker. An interruption during
        # publication must never leave a previous manifest certifying new tables.
        manifest = "reconciliation_manifest.json"
        (out_root / manifest).unlink(missing_ok=True)
        for product in staged_decisions.iterdir():
            if product.name != manifest:
                os.replace(product, out_root / product.name)
        for product in staged_reports.iterdir():
            os.replace(product, rep_root / product.name)
        os.replace(staged_decisions / manifest, out_root / manifest)
        reuse.publish()
    return 0


def _run_capture_tasks(pool, operation, tasks):
    """Observe errors as soon as a capture finishes, gather successful results in roster order."""
    if pool is None:
        return [operation(task) for task in tasks]
    futures = {pool.submit(operation, task): index for index, task in enumerate(tasks)}
    results = [None] * len(tasks)
    try:
        for future in as_completed(futures):
            results[futures[future]] = future.result()
    except BaseException:
        for future in futures:
            future.cancel()
        raise
    return results


def _run_reconcile(args, out_root, rep_root, reuse):
    from reconcile_run_reuse import recurrence_signature
    libs = parse_library_spec(args.libraries)
    if args.evidence_mode == "rna-atac" and not args.atac_root:
        raise SystemExit("--atac-root is required only for rna-atac evidence mode")
    policy = dict(DEFAULT_IDENTITY_POLICY); policy_hash = DEFAULT_IDENTITY_POLICY_SHA256
    if args.identity_policy:
        with open(args.identity_policy, encoding="utf-8") as handle:
            overrides = json.load(handle)
        if not isinstance(overrides, dict):
            raise ValueError("--identity-policy must contain a JSON object")
        policy.update(overrides)
    if getattr(args, "nn_homotypic_threshold", None) is not None:
        policy["nn_homotypic_prob_tet"] = _validated_nn_threshold(args.nn_homotypic_threshold)
    # A threshold override cannot relabel the implemented decision algorithm
    # as an older policy. The full parameter hash still records every override.
    policy["policy_version"] = POLICY_VERSION
    import hashlib
    policy_hash = hashlib.sha256(json.dumps(policy, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    auto_apply = bool(policy.get("auto_apply_decisive", True)) if args.auto_apply is None else args.auto_apply
    meta = metadata_map(args.metadata_root); panel = panel_species(args.panel_metadata)
    explicit_expected_singlets, expected_donor_components, expected_composites_by_component = expected_library_context(meta)
    global_meta = global_metadata_map(args.metadata_root)
    global_lines, global_donors = project_biological_universe(args.metadata_root)
    panel_confusability = panel_distinguishability(args.panel_distinguishability)
    expected = (explicit_expected_singlets, expected_donor_components, expected_composites_by_component)
    culture_workbook, culture_source_status = resolve_culture_workbook(
        args.metadata_root, getattr(args, "culture_workbook", ""))
    capture_cultures = load_culture_context(culture_workbook, libs)
    if culture_workbook and capture_cultures.problem:
        raise ValueError(f"Cannot read verified capture allocation workbook {culture_workbook}: {capture_cultures.problem}")
    origin_confidence = float(policy["nn_homotypic_prob_tet"])
    min_event_cells = int(policy.get("event_min_cells", 10))
    workers = min(len(libs), getattr(args, "workers", 1))
    if workers < 1:
        raise ValueError("--workers must be positive and at least one library must be selected")
    print(f"RECONCILE libraries={len(libs)} workers={workers}", flush=True)
    with ExitStack() as resources:
        # Anonymous files have no stale-checkpoint path. The kernel reclaims
        # their bytes and the job lock on process exit, including Slurm cancellation.
        scratch = os.environ.get("SLURM_TMPDIR") or out_root
        tasks = [(n, resources.enter_context(TemporaryFile(dir=scratch)).fileno()) for n in libs]
        pool = None
        if workers > 1:
            # The Linux Slurm workers inherit the already-open scratch descriptors.
            pool = resources.enter_context(ProcessPoolExecutor(
                max_workers=workers, mp_context=multiprocessing.get_context("fork")))
        freeze = partial(_freeze_capture, args=args, policy=policy, expected=expected,
                         panel=panel, global_donors=global_donors, global_lines=global_lines,
                         meta=meta, panel_confusability=panel_confusability)
        robust_component_counts = {f"lib{n}": r["component"] for n, r in reuse.hits.items()}
        robust_line_counts = {f"lib{n}": r["line"] for n, r in reuse.hits.items()}
        fresh_tasks = [(n, fd) for n, fd in tasks if n not in reuse.hits]
        for lib, component_counts, line_counts in _run_capture_tasks(pool, freeze, fresh_tasks):
            robust_component_counts[lib] = component_counts
            robust_line_counts[lib] = line_counts

        component_libraries, line_libraries = defaultdict(set), defaultdict(set)
        for lib, counts in robust_component_counts.items():
            for component, count in counts.items():
                if count >= min_event_cells:
                    component_libraries[component].add(lib)
        for lib, counts in robust_line_counts.items():
            for genotype, count in counts.items():
                if count >= min_event_cells:
                    comps = donor_components(genotype)
                    if len(comps) == 1:
                        relationship, _ = classify_singlet_library_relationship(
                            genotype,
                            explicit_expected_singlets.get(lib, set()),
                            expected_donor_components.get(lib, set()),
                            expected_composites_by_component.get(lib, {}),
                            globally_valid=(comps[0] in global_donors),
                        )
                        if relationship != "UNEXPECTED_SINGLET":
                            continue
                    line_libraries[genotype].add(lib)

        recurrence = recurrence_signature(component_libraries, line_libraries)
        retained = {n for n, record in reuse.hits.items() if record["recurrence"] == recurrence}
        # A local score change can alter the decision in an otherwise unchanged
        # capture. Rebuild its frozen evidence before adjudicating with the new cohort.
        changed_context = [(n, fd) for n, fd in tasks if n in reuse.hits and n not in retained]
        for lib, components, lines in _run_capture_tasks(pool, freeze, changed_context):
            if components != robust_component_counts[lib] or lines != robust_line_counts[lib]:
                raise RuntimeError(f"{lib}: the recomputed recurrence differs from the published evidence")
        print(f"RECONCILE reusing {len(retained)} of {len(libs)} published capture decisions", flush=True)
        decide = partial(_decide_capture, args=args, policy=policy, expected=expected,
                         global_donors=global_donors, meta=meta,
                         global_meta=global_meta, capture_cultures=capture_cultures,
                         out_root=out_root, rep_root=rep_root, auto_apply=auto_apply,
                         component_libraries=component_libraries, line_libraries=line_libraries)
        decision_tasks = [(n, fd, robust_line_counts[f"lib{n}"]) for n, fd in tasks if n not in retained]
        computed = {r[0]: r for r in _run_capture_tasks(pool, decide, decision_tasks)}
        cell_count, n_changed = 0, 0
        origin_summaries, culture_compositions, amendments, event_rows = [], [], [], []
        single_cell_genotypes = {}
        for n in libs:
            lib = f"lib{n}"
            if n in retained:
                result = reuse.restore(n, rep_root)
            else:
                *result, reusable = computed[lib]
                reuse.record(n, recurrence, robust_component_counts[lib], robust_line_counts[lib], result, rep_root, reusable)
            _, count, changed, genotypes, events, updates, origins, cultures = result
            cell_count += count
            n_changed += changed
            single_cell_genotypes[lib] = genotypes
            event_rows.extend(events)
            amendments.extend(updates)
            origin_summaries.extend(origins)
            culture_compositions.extend(cultures)
    print(f"RECONCILE writing cohort products for {cell_count} cells", flush=True)
    # Per-capture event order is fixed by scope and component above. The
    # original cohort output sorted library names lexically, including lib10.
    event_rows.sort(key=lambda row: row["library"])
    component_counts_by_lib = defaultdict(Counter)
    singlet_cell_counts = defaultdict(Counter)
    for lib, genotypes in single_cell_genotypes.items():
        for genotype, count in genotypes.items():
            for donor in set(genotype):
                component_counts_by_lib[lib][donor] += count
            if len(genotype) == 1:
                singlet_cell_counts[lib][genotype[0]] += count

    foreign_event_cells = defaultdict(Counter)
    foreign_event_ids = defaultdict(dict)
    for ev in event_rows:
        if clean(ev.get("event_scope")) != "EXACT_IDENTITY":
            continue
        if clean(ev.get("singlet_library_relationship")) != "UNEXPECTED_SINGLET":
            continue
        if clean(ev.get("contributes_to_library_exchange_evidence")).upper() != "TRUE" and ev.get("contributes_to_library_exchange_evidence") is not True:
            continue
        donor = canonical_genotype(ev.get("unexpected_component", ""))
        if len(donor_components(donor)) != 1:
            continue
        lib = clean(ev.get("library"))
        n_cells = fint(ev.get("n_implicated_cells"))
        if n_cells < min_event_cells:
            continue
        foreign_event_cells[lib][donor] = max(foreign_event_cells[lib][donor], n_cells)
        foreign_event_ids[lib][donor] = clean(ev.get("event_id"))

    def joined(values):
        return ";".join(sorted(set(values), key=natural_key))

    def coverage(numerator: int, denominator: int) -> float:
        return numerator / denominator if denominator else math.nan

    def native_support(lib: str, donors: set):
        detected = {d for d in donors if component_counts_by_lib[lib][d] >= min_event_cells}
        cells = sum(count for genes, count in single_cell_genotypes[lib].items() if donors.intersection(genes))
        return detected, cells

    exchange_rows = []
    exchange_donor_rows = []
    lib_names = [f"lib{n}" for n in libs]
    for i, library_a in enumerate(lib_names):
        for library_b in lib_names[i + 1:]:
            roster = pairwise_library_roster(library_a, library_b, expected_donor_components)
            shared = set(roster["shared"])
            a_specific = set(roster["a_specific"])
            b_specific = set(roster["b_specific"])

            a_native_detected, a_native_cells = native_support(library_a, a_specific)
            b_native_detected, b_native_cells = native_support(library_b, b_specific)
            a_foreign_in_b = {d for d in a_specific if foreign_event_cells[library_b].get(d, 0) >= min_event_cells}
            b_foreign_in_a = {d for d in b_specific if foreign_event_cells[library_a].get(d, 0) >= min_event_cells}
            a_foreign_cells_in_b = sum(foreign_event_cells[library_b].get(d, 0) for d in a_foreign_in_b)
            b_foreign_cells_in_a = sum(foreign_event_cells[library_a].get(d, 0) for d in b_foreign_in_a)

            a_cov_in_b = coverage(len(a_foreign_in_b), len(a_specific))
            b_cov_in_a = coverage(len(b_foreign_in_a), len(b_specific))
            a_native_retention = coverage(len(a_native_detected), len(a_specific))
            b_native_retention = coverage(len(b_native_detected), len(b_specific))
            a_native_displacement = 1.0 - a_native_retention if math.isfinite(a_native_retention) else math.nan
            b_native_displacement = 1.0 - b_native_retention if math.isfinite(b_native_retention) else math.nan
            a_to_b_strength = directional_exchange_strength(len(a_foreign_in_b), len(a_specific))
            b_to_a_strength = directional_exchange_strength(len(b_foreign_in_a), len(b_specific))
            reciprocal, interpretation, confidence = classify_library_exchange(
                str(roster["roster_relation"]), str(roster["pair_discriminability"]),
                a_to_b_strength, b_to_a_strength, a_native_retention, b_native_retention,
            )
            supporting_ids = {
                foreign_event_ids[library_b].get(d, "") for d in a_foreign_in_b
            } | {
                foreign_event_ids[library_a].get(d, "") for d in b_foreign_in_a
            }
            supporting_ids.discard("")
            notes = "Shared donors are excluded from library-exchange evidence."
            if (not a_specific or not b_specific) and roster["roster_relation"] != "ROSTER_EQUIVALENT_NONDISCRIMINATING":
                notes += " Only one directional donor fingerprint is identifiable for this nested roster pair."

            exchange_rows.append({
                "library_a": library_a, "library_b": library_b,
                "roster_relation": roster["roster_relation"], "pair_discriminability": roster["pair_discriminability"],
                "shared_donors": joined(shared), "a_specific_donors": joined(a_specific), "b_specific_donors": joined(b_specific),
                "n_shared_donors": len(shared), "n_a_specific_donors": len(a_specific), "n_b_specific_donors": len(b_specific),
                "a_specific_detected_in_a": len(a_native_detected), "a_specific_detected_in_b": len(a_foreign_in_b),
                "b_specific_detected_in_b": len(b_native_detected), "b_specific_detected_in_a": len(b_foreign_in_a),
                "a_specific_cells_in_a": a_native_cells, "a_specific_cells_in_b": a_foreign_cells_in_b,
                "b_specific_cells_in_b": b_native_cells, "b_specific_cells_in_a": b_foreign_cells_in_a,
                "a_signature_coverage_in_b": a_cov_in_b, "b_signature_coverage_in_a": b_cov_in_a,
                "a_native_retention_fraction": a_native_retention, "b_native_retention_fraction": b_native_retention,
                "a_native_displacement_fraction": a_native_displacement, "b_native_displacement_fraction": b_native_displacement,
                "a_to_b_exchange_strength": a_to_b_strength, "b_to_a_exchange_strength": b_to_a_strength,
                "reciprocal_exchange_status": reciprocal, "exchange_interpretation": interpretation,
                "exchange_confidence": confidence, "supporting_event_ids": joined(supporting_ids), "notes": notes,
            })

            for source_library, target_library, donors in (
                (library_a, library_b, a_specific),
                (library_b, library_a, b_specific),
            ):
                for donor in sorted(donors, key=natural_key):
                    source_relationship, _ = classify_singlet_library_relationship(
                        donor,
                        explicit_expected_singlets.get(source_library, set()),
                        expected_donor_components.get(source_library, set()),
                        expected_composites_by_component.get(source_library, {}),
                        globally_valid=(donor in global_donors),
                    )
                    target_relationship, _ = classify_singlet_library_relationship(
                        donor,
                        explicit_expected_singlets.get(target_library, set()),
                        expected_donor_components.get(target_library, set()),
                        expected_composites_by_component.get(target_library, {}),
                        globally_valid=(donor in global_donors),
                    )
                    source_singlet_cells = singlet_cell_counts[source_library].get(donor, 0)
                    if source_singlet_cells < min_event_cells:
                        source_singlet_cells = 0
                    target_singlet_cells = foreign_event_cells[target_library].get(donor, 0)
                    exchange_donor_rows.append({
                        "source_library": source_library, "target_library": target_library,
                        "diagnostic_donor": donor, "diagnostic_for_library": source_library,
                        "present_in_source_expected_components": True, "present_in_target_expected_components": False,
                        "shared_or_specific": "SPECIFIC",
                        "source_observed_robust_singlet_cells": source_singlet_cells,
                        "target_observed_robust_singlet_cells": target_singlet_cells,
                        "source_singlet_relationship": source_relationship, "target_singlet_relationship": target_relationship,
                        "source_event_id": foreign_event_ids[source_library].get(donor, ""),
                        "target_event_id": foreign_event_ids[target_library].get(donor, ""),
                    })

    exchange_candidates_by_lib = Counter()
    for row in exchange_rows:
        if row["exchange_interpretation"] in {"NO_LIBRARY_EXCHANGE_SIGNAL", "ROSTER_EQUIVALENT_NONDISCRIMINATING"}:
            continue
        exchange_candidates_by_lib[row["library_a"]] += 1
        exchange_candidates_by_lib[row["library_b"]] += 1
    for lib in lib_names:
        report_path = rep_root / f"{lib}.md"
        with open(report_path, "a") as fh:
            fh.write(f"\nLibrary-exchange candidate pairs: {exchange_candidates_by_lib.get(lib, 0)}  \n")

    for product in ("reconciled_cells.tsv.gz", "changed_cells.tsv.gz"):
        _merge_reconciled_ledgers(out_root / f"all_libraries.{product}",
                                 [(reuse.decisions if n in retained else out_root) / f"lib{n}.{product}"
                                  for n in libs], CELL_FIELDS)
    write_tsv(str(out_root / "all_libraries.identity_events.tsv"), event_rows, RECONCILE_EVENT_FIELDS)
    write_tsv(str(out_root / "all_libraries.library_exchange_events.tsv"), exchange_rows, LIBRARY_EXCHANGE_FIELDS)
    write_tsv(str(out_root / "all_libraries.library_exchange_donor_evidence.tsv"), exchange_donor_rows, LIBRARY_EXCHANGE_DONOR_FIELDS)
    write_tsv(str(out_root / "all_libraries.metadata_amendments_proposed.tsv"), amendments, META_AMEND_FIELDS)
    origin_fields = list(origin_summaries[0]) if origin_summaries else ["library", "donor", "culture_origin_context", "observed_diploid_barcodes"]
    write_tsv(str(out_root / "diploid_origin_summary.tsv"), origin_summaries, origin_fields)
    write_tsv(str(out_root / "fusion_culture_composition.tsv"), culture_compositions, COMPOSITION_FIELDS)
    json_dump_atomic(str(out_root / "reconciliation_manifest.json"), {
        "input_generations": reuse.sources,
        "schema_version": SCHEMA_VERSION, "policy_version": clean(policy.get("policy_version")) or POLICY_VERSION,
        "policy_sha256": policy_hash, "evidence_mode": args.evidence_mode, "libraries": libs,
        "ambient_rna_evaluated": False, "contam_dependency": False, "empty_drops_dependency": False,
        "tetra_refine_rerun_dependency": False, "atac_requested": args.evidence_mode == "rna-atac",
        "auto_apply_enabled": bool(auto_apply),
        "global_biological_line_source": "2025_LineMeta",
        "doublet_dragon_context_used": bool(args.doublet_context_root),
        "doublet_dragon_role": "population_context_only_diploid_resolvable_subset",
        "event_min_cells": int(policy.get("event_min_cells", 10)),
        "unexpected_line_autoapply_min_cells": int(policy.get("unexpected_line_autoapply_min_cells", 100)),
        "occupancy_aware_reconciliation": True,
        "occupancy_veto_capture_scope": "DIPLOID_ONLY",
        "final_donor_occupancy_method": FINAL_SCHEMA_VERSION,
        "required_native_mt": bool(getattr(args, "require_mt", False)),
        "capture_workbook_status": culture_source_status,
        "capture_workbook_parse": capture_cultures.problem or "OK",
        **ORIGIN_DECISION_FIELDS,
        "decision_thresholds": policy, "panel_metadata": str(Path(args.panel_metadata).absolute()) if args.panel_metadata else "",
        "assay_evidence_roots": {source: str(Path(value).absolute()) for source, value in (
            ("nuclear", args.nuclear_root), ("mt", args.mt_root), ("atac", args.atac_root)) if value},
        "origin_nn_reference_confidence": origin_confidence,
        "diploid_population_definition": "observed_capture_diploids_leave_one_out",
        "local_diploid_population_rule": POPULATION_RULE,
        "occupancy_reference_policy": REFERENCE_POLICY,
        "local_diploid_population_min_cells": max(2, min_event_cells),
        "heterotypic_pair_occupancy_guard": bool(policy.get("heterotypic_pair_occupancy_guard", True)),
        "unexpected_homotet_occupancy_guard": bool(policy.get("unexpected_homotet_occupancy_guard", True)),
        "explicit_multiplet_evidence_source": clean(policy.get("explicit_multiplet_evidence_source")) or DEFAULT_IDENTITY_POLICY["explicit_multiplet_evidence_source"],
        "component_singlet_classification": True,
        "library_exchange_inference": True,
        "library_exchange_evidence_source": "robust_unexpected_singlet_populations_unique_to_source_roster",
        "library_exchange_shared_donors_excluded": True,
    })
    n_residual_component_events = sum(r["event_class"] == "EXPECTED_COMPOSITE_COMPONENT_SINGLET_POPULATION" for r in event_rows)
    n_unexpected_singlet_events = sum(r["event_class"] == "LIKELY_UNEXPECTED_SINGLET_POPULATION" for r in event_rows)
    n_exchange_candidates = sum(
        r["exchange_interpretation"] not in {"NO_LIBRARY_EXCHANGE_SIGNAL", "ROSTER_EQUIVALENT_NONDISCRIMINATING"}
        for r in exchange_rows
    )
    summary = (
        "# Identity reconciliation summary\n\n"
        f"Libraries: {len(libs)}  \nCells: {cell_count}  \nApplied changes: {n_changed}  \n"
        f"Events: {len(event_rows)}  \nExpected singlet definitions: {sum(len(v) for v in explicit_expected_singlets.values())}  \n"
        f"Residual expected-composite component singlet populations: {n_residual_component_events}  \n"
        f"Genuinely unexpected singlet populations: {n_unexpected_singlet_events}  \n"
        f"Library-exchange candidate pairs: {n_exchange_candidates}  \nEvidence mode: {args.evidence_mode}  \n"
        "Ambient RNA evaluated: no  \nOriginal assignments modified: no\n\n"
        "Residual parental/component singlets are donors not explicitly expected as singlets but represented in an expected composite genotype in the same library.  \n"
        "Unexpected singlets are globally real donors absent from the library's complete expected donor-component universe.\n"
    )
    (rep_root / "summary.md").write_text(summary)
    print(f"Wrote {cell_count} reconciled cell rows; {n_changed} applied changes")
    return 0



# -----------------------------------------------------------------------------
# atac-barcode-map
# -----------------------------------------------------------------------------
import argparse, gzip, hashlib
from pathlib import Path


def atac_open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def atac_barcode_map_main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rna-whitelist", required=True); p.add_argument("--atac-whitelist", required=True); p.add_argument("--output", required=True)
    a=p.parse_args()
    with atac_open_text(a.rna_whitelist) as r: rna=[x.strip().split()[0] for x in r if x.strip()]
    with atac_open_text(a.atac_whitelist) as r: atac=[x.strip().split()[0] for x in r if x.strip()]
    if len(rna)!=len(atac): raise SystemExit(f"whitelist lengths differ: RNA={len(rna)} ATAC={len(atac)}")
    if len(set(rna))!=len(rna) or len(set(atac))!=len(atac): raise SystemExit("whitelist contains duplicate barcodes")
    out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True)
    with open(out,"w") as fh:
        fh.write("atac_barcode\trna_barcode\n")
        for x,y in zip(atac,rna): fh.write(f"{x}\t{y}\n")
    print(f"Wrote {len(rna)} barcode pairs to {out}")
    return 0

# -----------------------------------------------------------------------------
# atac-finalize
# -----------------------------------------------------------------------------
import argparse, math
from pathlib import Path
from identity_reconciliation_common import clean, ffloat, read_tsv, sha256_file, write_tsv


def atac_finalize_main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scores', required=True); p.add_argument('--qc', required=True); p.add_argument('--output', required=True)
    p.add_argument('--barcode-map', default=''); p.add_argument('--support-delta-ll', type=float, default=8.0); p.add_argument('--min-depth', type=float, default=20.0)
    a=p.parse_args(); rows=read_tsv(a.scores); qrows=read_tsv(a.qc); qc=qrows[0] if qrows else {}
    qc_map=clean(qc.get('atac_barcode_map_path'))
    map_path=qc_map if qc_map not in {'', 'NA', '.'} else ''
    map_hash=sha256_file(map_path) if map_path and Path(map_path).is_file() else 'NA'
    out=[]
    for r in rows:
        delta=ffloat(r.get('atac_delta_ll_vs_current')); depth=ffloat(r.get('atac_informative_depth'),0.0); base=clean(r.get('atac_score_status'))
        if base not in {'PASS',''} or depth < a.min_depth: status='ATAC_INSUFFICIENT'
        elif math.isfinite(delta) and delta >= a.support_delta_ll: status='ATAC_SUPPORTS_ALTERNATIVE'
        elif math.isfinite(delta) and delta <= -a.support_delta_ll: status='ATAC_SUPPORTS_CURRENT'
        else: status='ATAC_NONDISCRIMINATING'
        z=dict(r); z.update({
            'atac_requested':'1','atac_barcode_mode':clean(qc.get('atac_barcode_mode')) or 'direct',
            'atac_barcode_map_path':map_path or 'NA','atac_barcode_map_sha256':map_hash,
            'atac_direct_overlap_fraction':qc.get('atac_direct_overlap_fraction','NA'),'atac_mapped_overlap_fraction':qc.get('atac_mapped_overlap_fraction','NA'),
            'atac_status':status,
        }); out.append(z)
    fields=list(out[0].keys()) if out else ['library','barcode','hypothesis_id','atac_status']
    write_tsv(a.output,out,fields)
    return 0

# -----------------------------------------------------------------------------
# optional-status
# -----------------------------------------------------------------------------
import argparse
from identity_reconciliation_common import read_tsv, write_tsv

def optional_status_main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--candidate-manifest',required=True);p.add_argument('--modality',choices=['mt','atac'],required=True);p.add_argument('--status',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    c=read_tsv(a.candidate_manifest); out=[]
    for r in c:
        base={k:r.get(k,'') for k in ('library','barcode','hypothesis_id','state_notation','donor_genotype')}
        if a.modality=='mt':
            if len(donor_components(canonical_genotype(r.get('donor_genotype','')))) != 1:
                continue
            base.update({'mt_log_likelihood':'NA','mt_delta_hypothesis_vs_current':'NA','mt_delta_vs_best_other_singlet':'NA','mt_rank_within_singlet_candidates':'0','mt_sites_used':'0','mt_molecules_used':'0','mt_best_identity':'','mt_second_identity':'','mt_haplotype_resolution':'MT_HAPLOTYPE_UNRESOLVED' if a.status=='MT_HAPLOTYPE_UNRESOLVED' else 'MT_UNAVAILABLE','mt_fit_status':a.status,'schema_version':'mt_identity_scores_v3_donor_probe'})
        else: base.update({'atac_log_likelihood':'NA','atac_delta_ll_vs_current':'NA','atac_rank_within_candidates':'0','atac_informative_depth':'0','atac_informative_units':'0','atac_dosage_concordance':'NA','atac_residual_mismatch':'NA','atac_depth_normalized_delta':'NA','comparison_state':'UNAVAILABLE','atac_score_status':'UNAVAILABLE','atac_requested':'0' if a.status=='ATAC_NOT_REQUESTED' else '1','atac_barcode_mode':'not_requested' if a.status=='ATAC_NOT_REQUESTED' else 'unavailable','atac_barcode_map_path':'NA','atac_barcode_map_sha256':'NA','atac_direct_overlap_fraction':'NA','atac_mapped_overlap_fraction':'NA','atac_status':a.status,'schema_version':'identity_hypothesis_scores_v1'})
        out.append(base)
    write_tsv(a.output,out,list(out[0].keys()) if out else ['library','barcode','hypothesis_id'])
    return 0


# -----------------------------------------------------------------------------
# score-pairs
# -----------------------------------------------------------------------------

SCORE_PAIR_SCHEMA = "identity_reconciliation_score_pair_manifest_v2"
SCORE_PAIR_CONTRACT = (
    "ORIGINAL_ALLOWED_DEMUX_VS_RECONCILIATION_NOMINATED_SWAP_ONLY"
)
SCORE_PAIR_ROLES = (
    "ORIGINAL_ALLOWED_DEMUX",
    "RECONCILIATION_NOMINATED_SWAP",
)
SCORE_PAIR_SUPPORTED_SWAP_EVENT_CLASSES = {
    "LIKELY_UNEXPECTED_INTACT_BIOLOGICAL_LINE",
    "LIKELY_UNEXPECTED_SINGLET_POPULATION",
}
SCORE_PAIR_APPLIED_REASSIGNMENT = "APPLIED_REASSIGNMENT"
SCORE_PAIR_RECOMMENDED_NOT_APPLIED = "RECOMMENDED_NOT_APPLIED"
SCORE_PAIR_SUPPORTED_EVENT_HELD_CELL = "SUPPORTED_EVENT_HELD_CELL"
SCORE_PAIR_REVIEW_ONLY = "REVIEW_ONLY_UNEXPECTED_IDENTITY"
SCORE_PAIR_REASSIGNMENT_SCOPES = {
    SCORE_PAIR_APPLIED_REASSIGNMENT,
    SCORE_PAIR_RECOMMENDED_NOT_APPLIED,
}
SCORE_PAIR_EXTRA_FIELDS = [
    "score_pair_id", "score_pair_role", "score_pair_source",
    "score_population_scope", "supported_event_key",
    "reconciliation_event_id", "reconciliation_event_class",
    "reconciliation_event_confidence", "reconciliation_final_action",
    "reconciliation_decision_confidence",
    "reconciliation_reassignment_applied",
    "reconciliation_current_refined_assignment",
    "original_demux_assignment", "proposed_donor_genotype",
    "score_scope_contract",
]
SCORE_PAIR_SUMMARY_FIELDS = [
    "library", "source_decisions", "source_decisions_sha256",
    "validation_summary", "validation_summary_sha256",
    "score_pair_builder", "score_pair_builder_sha256",
    "metadata_expected_genotypes_sha256",
    "metadata_global_biological_lines_sha256", "metadata_global_donors_sha256",
    "n_decision_rows", "n_not_reconciliation_nominated",
    "n_candidate_rows_considered", "n_supported_event_keys",
    "n_supported_reassignment_pairs", "n_supported_event_held_pairs",
    "n_review_only_pairs", "n_score_pairs", "n_manifest_rows",
    "n_candidate_rows_excluded", "exclusion_reason_counts",
    "score_scope_contract", "schema_version",
]
SCORE_PAIR_EXCLUSION_FIELDS = [
    "library", "barcode", "original_demux_assignment",
    "proposed_donor_genotype", "reconciliation_event_id",
    "reconciliation_event_class", "reconciliation_final_action",
    "exclusion_reason", "detail", "score_scope_contract", "schema_version",
]


def score_pairs_parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Build exact post-reconciliation identity-score pairs. Only the "
            "original allowed demux winner and the reconciliation-nominated "
            "biological swap are emitted."
        )
    )
    p.add_argument("--libraries", nargs="+", required=True)
    p.add_argument("--decisions-root", required=True)
    p.add_argument("--metadata-root", required=True)
    p.add_argument("--validation-summary", required=True)
    p.add_argument("--output-root", required=True)
    return p.parse_args()


def _score_pair_ploidy(genotype: str) -> str:
    components = donor_components(genotype)
    if len(components) == 1:
        return "DIPLOID"
    if len(components) == 2:
        return "TETRAPLOID"
    return "UNRESOLVED"


def _score_pair_same_snp_identity(left: str, right: str) -> bool:
    """Return true for A versus A+A, which nuclear SNP dosage cannot resolve."""
    left_components = donor_components(left)
    right_components = donor_components(right)
    return (
        bool(left_components)
        and bool(right_components)
        and len(set(left_components)) == 1
        and len(set(right_components)) == 1
        and left_components[0] == right_components[0]
    )


def _score_pair_event_key(source: Mapping[str, object]) -> Tuple[str, str]:
    """Return the frozen reconciliation event and exact proposed identity."""
    return (
        clean(source.get("event_id")),
        canonical_genotype(source.get("proposed_donor_genotype", "")),
    )


def _score_pair_event_key_text(
    library: str, event_key: Tuple[str, str]
) -> str:
    event_id, proposed = event_key
    return f"{library}|{event_id}|{proposed}"


def _score_pair_nonidentity_event_reason(
    source: Mapping[str, object],
) -> Tuple[str, str]:
    event_class = clean(source.get("event_class")).upper()
    action = clean(source.get("final_action")).upper()
    if "HOMOTET" in event_class or "OCCUPANCY" in event_class:
        return (
            "HOMOTET_OCCUPANCY_REVIEW_NOT_IDENTITY_SWAP",
            "same-donor ploidy/occupancy ambiguity is handled by the NN route",
        )
    if "PLOIDY" in event_class or action == "RECLASSIFY_PLOIDY":
        return (
            "PLOIDY_RECLASSIFICATION_NOT_IDENTITY_SWAP",
            "ploidy reclassification is not an original-versus-swap comparison",
        )
    if event_class in {
        "NO_METADATA_PROBLEM",
        "EXPECTED_COMPOSITE_COMPONENT_SINGLET_POPULATION",
    }:
        return (
            "NOT_A_SAMPLE_SWAP_RECONCILIATION_EVENT",
            f"event_class={event_class or 'MISSING'}",
        )
    return "", ""


def _score_pair_population_scope(
    source: Mapping[str, object],
    supported_event_keys: Set[Tuple[str, str]],
) -> str:
    """Apply the established v10 decision boundary without new thresholds.

    The supported-event report includes REASSIGN_GENOTYPE decisions plus
    REVIEW_CELLULAR_ORIGIN context cells attached to the same event and exact
    proposed identity.  Applied, recommended-not-applied, and attached-held
    scopes remain distinct downstream; held cells never vote in the
    authoritative reassignment verdict.  REVIEW_UNEXPECTED_IDENTITY remains
    scoreable only as a separate review-only population.  KEEP, unresolved,
    conflicted, ploidy, homotet-occupancy, and standalone cellular-origin
    proposals are outside the identity-swap scoring universe.
    """
    action = clean(source.get("final_action")).upper()
    event_class = clean(source.get("event_class")).upper()
    event_key = _score_pair_event_key(source)
    if (
        action == "REASSIGN_GENOTYPE"
        and event_class in SCORE_PAIR_SUPPORTED_SWAP_EVENT_CLASSES
    ):
        applied = clean(source.get("reassignment_applied")).upper()
        if applied in {"TRUE", "1", "YES", "Y"}:
            return SCORE_PAIR_APPLIED_REASSIGNMENT
        if applied in {"FALSE", "0", "NO", "N"}:
            return SCORE_PAIR_RECOMMENDED_NOT_APPLIED
        raise ValueError(
            f"{clean(source.get('library'))} {clean(source.get('barcode'))}: "
            "reassignment_applied must be an explicit TRUE or FALSE value"
        )
    if action == "REVIEW_CELLULAR_ORIGIN" and event_key in supported_event_keys:
        return SCORE_PAIR_SUPPORTED_EVENT_HELD_CELL
    if action == "REVIEW_UNEXPECTED_IDENTITY":
        return SCORE_PAIR_REVIEW_ONLY
    return ""


def _score_pair_scope_exclusion_reason(
    source: Mapping[str, object],
    supported_event_keys: Set[Tuple[str, str]],
) -> Tuple[str, str]:
    action = clean(source.get("final_action")).upper()
    event_class = clean(source.get("event_class")).upper()
    event_key = _score_pair_event_key(source)
    if (
        action == "REASSIGN_GENOTYPE"
        and event_class not in SCORE_PAIR_SUPPORTED_SWAP_EVENT_CLASSES
    ):
        return (
            "REASSIGNMENT_NOT_A_SUPPORTED_SAMPLE_SWAP_EVENT",
            "cell-level reassignment is outside the established v10 "
            f"population-supported swap classes; event_class={event_class or 'MISSING'}",
        )
    if action == "KEEP":
        return (
            "FINAL_ACTION_KEEP_NOT_A_SUPPORTED_SWAP",
            "the final v10 reconciliation decision retained the original identity",
        )
    if action == "REVIEW_CELLULAR_ORIGIN":
        return (
            "STANDALONE_CELLULAR_ORIGIN_REVIEW_NOT_SUPPORTED_SWAP",
            "no REASSIGN_GENOTYPE cell exists for the same event and exact proposed identity"
            if event_key not in supported_event_keys
            else "cellular-origin review was not admitted by the supported-event gate",
        )
    if action == "REVIEW_HOMOTET_OCCUPANCY":
        return (
            "HOMOTET_OCCUPANCY_REVIEW_NOT_IDENTITY_SWAP",
            "same-donor ploidy/occupancy ambiguity is handled by the NN route",
        )
    if action == "RECLASSIFY_PLOIDY":
        return (
            "PLOIDY_RECLASSIFICATION_NOT_IDENTITY_SWAP",
            "ploidy reclassification is not an original-versus-swap comparison",
        )
    if action == "KEEP_CURRENT_CONFLICTED":
        return (
            "CONFLICTED_PROPOSAL_NOT_SUPPORTED_SWAP",
            "the final reconciliation decision found conflicting evidence",
        )
    if action == "UNRESOLVED_INSUFFICIENT_EVIDENCE":
        return (
            "UNRESOLVED_PROPOSAL_NOT_SUPPORTED_SWAP",
            "the final reconciliation decision found insufficient evidence",
        )
    return (
        "FINAL_ACTION_OUTSIDE_SUPPORTED_SWAP_SCOPE",
        f"final_action={action or 'MISSING'}",
    )


def _score_pair_candidate_row(
    source: Mapping[str, object],
    library: str,
    barcode: str,
    pair_id: str,
    role: str,
    genotype: str,
    original: str,
    proposed: str,
    project_status: str,
    admissibility: str,
    expected_status: str,
    score_population_scope: str,
    supported_event_key: str,
) -> dict:
    ploidy = _score_pair_ploidy(genotype)
    origin = (
        "ORIGINAL_ALLOWED_DEMUX"
        if role == "ORIGINAL_ALLOWED_DEMUX"
        else "RECONCILIATION_NOMINATED_SWAP"
    )
    return {
        "library": library,
        "barcode": barcode,
        "hypothesis_id": pair_id + (
            ":ORIGINAL" if role == "ORIGINAL_ALLOWED_DEMUX" else ":SWAP"
        ),
        "state_notation": biological_state(genotype, ploidy),
        "donor_genotype": genotype,
        "donor_components": ",".join(donor_components(genotype)),
        "biological_ploidy": ploidy,
        "droplet_state": "SINGLE_CELL_CANDIDATE",
        "droplet_constituents": "",
        "candidate_origin": origin,
        "current_state_notation": biological_state(original, _score_pair_ploidy(original)),
        "current_donor_genotype": original,
        "expected_genotype_status": expected_status,
        "project_genotype_status": project_status,
        "biological_admissibility": admissibility,
        "physical_resolution_status": (
            "CONSTRAINED_DEMUX_TOP_WINNER"
            if role == "ORIGINAL_ALLOWED_DEMUX"
            else clean(source.get("proposed_uid_resolution_status"))
            or "RECONCILIATION_NOMINATED"
        ),
        "source_identity": clean(source.get("source_identity")),
        "replaced_component": clean(source.get("replaced_component")),
        "replacement_component": clean(source.get("replacement_component")),
        "preserved_partner": clean(source.get("preserved_partner")),
        "candidate_priority": 1 if role == "ORIGINAL_ALLOWED_DEMUX" else 2,
        "candidate_generation_notes": (
            "FROZEN_ORIGINAL_ALLOWED_DEMUX_TOP_WINNER"
            if role == "ORIGINAL_ALLOWED_DEMUX"
            else "EXACT_RECONCILIATION_PROPOSAL;UNCONSTRAINED_DISCOVERY_NOT_DIRECTLY_SCORED"
        ),
        "schema_version": SCORE_PAIR_SCHEMA,
        "score_pair_id": pair_id,
        "score_pair_role": role,
        "score_pair_source": "POST_RECONCILIATION_DECISION_TABLE",
        "score_population_scope": score_population_scope,
        "supported_event_key": supported_event_key,
        "reconciliation_event_id": clean(source.get("event_id")),
        "reconciliation_event_class": clean(source.get("event_class")),
        "reconciliation_event_confidence": clean(source.get("event_confidence")),
        "reconciliation_final_action": clean(source.get("final_action")),
        "reconciliation_decision_confidence": clean(source.get("decision_confidence")),
        "reconciliation_reassignment_applied": clean(source.get("reassignment_applied")),
        "reconciliation_current_refined_assignment": canonical_genotype(
            source.get("current_refined_assignment", "")
        ),
        "original_demux_assignment": original,
        "proposed_donor_genotype": proposed,
        "score_scope_contract": SCORE_PAIR_CONTRACT,
    }


def score_pairs_main():
    args = score_pairs_parse_args()
    libraries = parse_library_spec(args.libraries)
    decisions_root = Path(args.decisions_root)
    output_root = Path(args.output_root)
    output_root.mkdir(parents=True, exist_ok=True)

    validation_path = Path(args.validation_summary)
    if not validation_path.is_file():
        raise FileNotFoundError(
            f"required validation summary is missing: {validation_path}"
        )
    validation_rows = read_tsv(str(validation_path))
    if not validation_rows or any(
        clean(row.get("status")).upper() != "PASS"
        or int(float(clean(row.get("n_failures")) or -1)) != 0
        for row in validation_rows
    ):
        raise ValueError(
            f"validation summary is not an all-PASS ledger: {validation_path}"
        )
    validation_sha256 = sha256_file(str(validation_path))

    expected_by_library = expected_metadata(args.metadata_root)
    global_lines, global_donors = project_biological_universe(args.metadata_root)
    manifest_fields = FIELDS + SCORE_PAIR_EXTRA_FIELDS
    all_summaries = []
    all_exclusions = []

    for library_number in libraries:
        library = f"lib{library_number}"
        decisions_path = decisions_root / f"{library}.reconciled_cells.tsv.gz"
        if not decisions_path.is_file():
            raise FileNotFoundError(
                f"{library}: required reconciliation decision table is missing: "
                f"{decisions_path}"
            )
        if validation_path.stat().st_mtime_ns < decisions_path.stat().st_mtime_ns:
            raise ValueError(
                f"{library}: validation summary predates the decision table; "
                "rerun validation before score-pair construction"
            )
        rows = read_tsv(str(decisions_path))
        required = {
            "library", "barcode", "original_demux_assignment",
            "proposed_donor_genotype", "proposed_biological_admissibility",
            "proposed_global_biological_status",
            "proposed_library_expected_status", "proposed_droplet_state",
            "event_id", "event_class", "event_confidence", "final_action",
            "decision_confidence", "reassignment_applied",
        }
        if rows:
            missing = sorted(required - set(rows[0]))
            if missing:
                raise ValueError(
                    f"{decisions_path}: required reconciliation columns missing: "
                    + ", ".join(missing)
                )

        expected_here = expected_by_library.get(library, {})
        supported_event_keys = {
            _score_pair_event_key(source)
            for source in rows
            if clean(source.get("final_action")).upper() == "REASSIGN_GENOTYPE"
            and not _score_pair_nonidentity_event_reason(source)[0]
            and clean(source.get("event_class")).upper()
            in SCORE_PAIR_SUPPORTED_SWAP_EVENT_CLASSES
            and clean(source.get("event_id"))
            and canonical_genotype(source.get("proposed_donor_genotype", ""))
            and canonical_genotype(source.get("proposed_donor_genotype", ""))
            != canonical_genotype(source.get("original_demux_assignment", ""))
        }
        manifest_rows = []
        exclusions = []
        summary_reasons = Counter()
        n_not_nominated = 0
        n_considered = 0

        def exclude(source, reason, detail):
            summary_reasons[reason] += 1
            exclusions.append({
                "library": library,
                "barcode": clean(source.get("barcode")),
                "original_demux_assignment": canonical_genotype(
                    source.get("original_demux_assignment", "")
                ),
                "proposed_donor_genotype": canonical_genotype(
                    source.get("proposed_donor_genotype", "")
                ),
                "reconciliation_event_id": clean(source.get("event_id")),
                "reconciliation_event_class": clean(source.get("event_class")),
                "reconciliation_final_action": clean(source.get("final_action")),
                "exclusion_reason": reason,
                "detail": detail,
                "score_scope_contract": SCORE_PAIR_CONTRACT,
                "schema_version": SCORE_PAIR_SCHEMA,
            })

        seen_barcodes = set()
        for source in rows:
            barcode = clean(source.get("barcode"))
            if not barcode:
                raise ValueError(f"{decisions_path}: blank barcode")
            if barcode in seen_barcodes:
                raise ValueError(f"{decisions_path}: duplicate barcode {barcode}")
            seen_barcodes.add(barcode)

            original = canonical_genotype(source.get("original_demux_assignment", ""))
            proposed = canonical_genotype(source.get("proposed_donor_genotype", ""))
            event_id = clean(source.get("event_id"))
            event_class = clean(source.get("event_class"))
            if not event_id or not proposed or proposed == original:
                n_not_nominated += 1
                continue
            n_considered += 1

            nonidentity_reason, nonidentity_detail = (
                _score_pair_nonidentity_event_reason(source)
            )
            if nonidentity_reason:
                exclude(source, nonidentity_reason, nonidentity_detail)
                continue

            score_population_scope = _score_pair_population_scope(
                source, supported_event_keys
            )
            if not score_population_scope:
                reason, detail = _score_pair_scope_exclusion_reason(
                    source, supported_event_keys
                )
                exclude(source, reason, detail)
                continue
            supported_event_key = (
                _score_pair_event_key_text(
                    library, _score_pair_event_key(source)
                )
                if score_population_scope in (
                    SCORE_PAIR_REASSIGNMENT_SCOPES
                    | {SCORE_PAIR_SUPPORTED_EVENT_HELD_CELL}
                )
                else "NA"
            )
            if not original:
                exclude(source, "MISSING_ORIGINAL_ALLOWED_DEMUX", "original assignment is blank")
                continue
            original_status, original_admissibility = candidate_biological_status(
                original, expected_here, global_lines, global_donors
            )
            if original not in expected_here:
                exclude(
                    source,
                    "ORIGINAL_NOT_IN_ALLOWED_LIBRARY_ROSTER",
                    f"original={original}; project_status={original_status}",
                )
                continue
            if original_admissibility not in {
                "SINGLET_IDENTITY_CANDIDATE", "BIOLOGICAL_SINGLE_CELL_ALLOWED"
            }:
                exclude(
                    source,
                    "ORIGINAL_NOT_A_BIOLOGICAL_SINGLE_CELL_IDENTITY",
                    f"original={original}; admissibility={original_admissibility}",
                )
                continue

            proposed_status, proposed_admissibility = candidate_biological_status(
                proposed, expected_here, global_lines, global_donors
            )
            declared_admissibility = clean(source.get("proposed_biological_admissibility"))
            if proposed_admissibility not in {
                "SINGLET_IDENTITY_CANDIDATE", "BIOLOGICAL_SINGLE_CELL_ALLOWED"
            }:
                exclude(
                    source,
                    "PROPOSED_SWAP_NOT_A_REAL_BIOLOGICAL_LINE",
                    f"proposed={proposed}; project_status={proposed_status}",
                )
                continue
            if declared_admissibility and declared_admissibility != proposed_admissibility:
                exclude(
                    source,
                    "RECONCILIATION_METADATA_ADMISSIBILITY_MISMATCH",
                    f"declared={declared_admissibility}; recomputed={proposed_admissibility}",
                )
                continue
            if proposed in expected_here or clean(
                    source.get("proposed_library_expected_status")).upper() == "EXPECTED":
                exclude(
                    source,
                    "PROPOSED_IDENTITY_ALREADY_ALLOWED_IN_LIBRARY",
                    "all-expected roster alternatives are not sample-swap evidence",
                )
                continue
            if "TECHNICAL" in clean(source.get("proposed_droplet_state")).upper():
                exclude(
                    source,
                    "PROPOSED_TECHNICAL_MULTIPLET_NOT_AN_IDENTITY",
                    f"proposed_droplet_state={clean(source.get('proposed_droplet_state'))}",
                )
                continue
            if _score_pair_same_snp_identity(original, proposed):
                exclude(
                    source,
                    "SAME_DONOR_PLOIDY_NOT_NUCLEAR_SCOREABLE",
                    "A versus A+A is preserved for the NN/ploidy decision route",
                )
                continue

            pair_id = f"{library}:{barcode}:RECONCILIATION_SWAP"
            manifest_rows.append(_score_pair_candidate_row(
                source, library, barcode, pair_id,
                "ORIGINAL_ALLOWED_DEMUX", original, original, proposed,
                original_status, original_admissibility, "EXPECTED",
                score_population_scope, supported_event_key,
            ))
            manifest_rows.append(_score_pair_candidate_row(
                source, library, barcode, pair_id,
                "RECONCILIATION_NOMINATED_SWAP", proposed, original, proposed,
                proposed_status, proposed_admissibility,
                "UNEXPECTED_RECONCILIATION_NOMINATION",
                score_population_scope, supported_event_key,
            ))

        manifest_path = (
            output_root / f"{library}.reconciliation_score_pairs.tsv.gz"
        )
        exclusion_path = (
            output_root / f"{library}.reconciliation_score_pair_exclusions.tsv.gz"
        )
        write_tsv(str(manifest_path), manifest_rows, manifest_fields)
        write_tsv(str(exclusion_path), exclusions, SCORE_PAIR_EXCLUSION_FIELDS)
        pair_count = len(manifest_rows) // 2
        population_scope_counts = Counter(
            row["score_population_scope"]
            for row in manifest_rows
            if row["score_pair_role"] == "ORIGINAL_ALLOWED_DEMUX"
        )
        summary = {
            "library": library,
            "source_decisions": str(decisions_path.resolve()),
            "source_decisions_sha256": sha256_file(str(decisions_path)),
            "validation_summary": str(validation_path.resolve()),
            "validation_summary_sha256": validation_sha256,
            "score_pair_builder": str(Path(__file__).resolve()),
            "score_pair_builder_sha256": sha256_file(str(Path(__file__).resolve())),
            "metadata_expected_genotypes_sha256": sha256_file(str(
                Path(args.metadata_root) / "library_expected_genotypes.tsv")),
            "metadata_global_biological_lines_sha256": sha256_file(str(
                Path(args.metadata_root) / "global_biological_lines.tsv")),
            "metadata_global_donors_sha256": sha256_file(str(
                Path(args.metadata_root) / "global_donors.tsv")),
            "n_decision_rows": len(rows),
            "n_not_reconciliation_nominated": n_not_nominated,
            "n_candidate_rows_considered": n_considered,
            "n_supported_event_keys": len(supported_event_keys),
            "n_supported_reassignment_pairs": sum(
                population_scope_counts.get(scope, 0)
                for scope in SCORE_PAIR_REASSIGNMENT_SCOPES
            ),
            "n_supported_event_held_pairs": population_scope_counts.get(
                SCORE_PAIR_SUPPORTED_EVENT_HELD_CELL, 0
            ),
            "n_review_only_pairs": population_scope_counts.get(
                SCORE_PAIR_REVIEW_ONLY, 0
            ),
            "n_score_pairs": pair_count,
            "n_manifest_rows": len(manifest_rows),
            "n_candidate_rows_excluded": len(exclusions),
            "exclusion_reason_counts": ",".join(
                f"{reason}:{count}" for reason, count in sorted(summary_reasons.items())
            ) or "NONE",
            "score_scope_contract": SCORE_PAIR_CONTRACT,
            "schema_version": SCORE_PAIR_SCHEMA,
        }
        write_tsv(
            str(output_root / f"{library}.reconciliation_score_pair_summary.tsv"),
            [summary], SCORE_PAIR_SUMMARY_FIELDS,
        )
        all_summaries.append(summary)
        all_exclusions.extend(exclusions)
        print(
            f"{library}: {pair_count} decision-scoped score pairs "
            f"({population_scope_counts.get(SCORE_PAIR_APPLIED_REASSIGNMENT, 0)} applied, "
            f"{population_scope_counts.get(SCORE_PAIR_RECOMMENDED_NOT_APPLIED, 0)} recommended, "
            f"{population_scope_counts.get(SCORE_PAIR_SUPPORTED_EVENT_HELD_CELL, 0)} attached held, "
            f"{population_scope_counts.get(SCORE_PAIR_REVIEW_ONLY, 0)} review-only); "
            f"{len(exclusions)} candidate rows excluded by the biological/scope gate"
        )

    write_tsv(
        str(output_root / "all_libraries.reconciliation_score_pair_summary.tsv"),
        all_summaries, SCORE_PAIR_SUMMARY_FIELDS,
    )
    write_tsv(
        str(output_root / "all_libraries.reconciliation_score_pair_exclusions.tsv.gz"),
        all_exclusions, SCORE_PAIR_EXCLUSION_FIELDS,
    )
    return 0


# -----------------------------------------------------------------------------
# candidate-axis-pairs
# -----------------------------------------------------------------------------

CANDIDATE_AXIS_PAIR_SCHEMA = "identity_candidate_axis_pair_manifest_v1"
CANDIDATE_AXIS_OPERATIONAL_CONTRACT = (
    "ORIGINAL_ALLOWED_DEMUX_VS_RECONCILIATION_NOMINATED_SWAP_ONLY"
)
CANDIDATE_AXIS_RETAINED_CONTRACT = (
    "ORIGINAL_ALLOWED_DEMUX_VS_FROZEN_SUPPORTED_EVENT_PROPOSAL_CONTRAST_ONLY"
)
CANDIDATE_AXIS_RETAINED = "RETAINED_ORIGINAL_CONTRAST_ONLY"
CANDIDATE_AXIS_POPULATIONS = {
    SCORE_PAIR_APPLIED_REASSIGNMENT,
    SCORE_PAIR_RECOMMENDED_NOT_APPLIED,
    SCORE_PAIR_SUPPORTED_EVENT_HELD_CELL,
    SCORE_PAIR_REVIEW_ONLY,
    CANDIDATE_AXIS_RETAINED,
}
CANDIDATE_AXIS_EXTRA_FIELDS = [
    "score_pair_id", "score_pair_role", "score_pair_source",
    "score_population_scope", "population_votes_in_authoritative_event",
    "supported_event_key", "selected_supported_event_id",
    "selected_supported_event_proposal", "reconciliation_event_id",
    "reconciliation_event_class", "reconciliation_event_confidence",
    "reconciliation_final_action", "reconciliation_decision_confidence",
    "reconciliation_reassignment_applied",
    "reconciliation_current_refined_assignment", "reconciled_donor_genotype",
    "reconciled_droplet_state", "original_demux_assignment",
    "proposed_donor_genotype", "reconciliation_nominated_swap",
    "candidate_b_fixed_identity", "source_reconciliation_event_id",
    "source_reconciliation_proposed_identity", "pair_construction_mode",
    "score_scope_contract",
]
CANDIDATE_AXIS_EXCLUSION_FIELDS = [
    "exclusion_stage", "library", "barcode", "original_demux_assignment",
    "proposed_donor_genotype", "source_reconciliation_event_id",
    "source_reconciliation_proposed_identity", "reconciliation_event_id",
    "reconciliation_event_class", "reconciliation_final_action",
    "exclusion_reason", "detail", "selected_supported_event_id",
    "selected_supported_event_proposal", "score_scope_contract",
    "schema_version",
]
CANDIDATE_AXIS_AUDIT_FIELDS = [
    "status", "check", "value", "detail", "path", "size_bytes",
    "mtime_ns", "schema_version",
]
CANDIDATE_AXIS_SUMMARY_FIELDS = [
    "library", "selected_supported_event_id",
    "selected_supported_event_proposal", "supported_event_key",
    "selected_event_class", "selected_event_confidence",
    "authoritative_original_assignment_strata", "n_decision_rows",
    "n_applied_reassignment_pairs", "n_recommended_not_applied_pairs",
    "n_supported_event_held_pairs", "n_review_only_pairs",
    "n_retained_original_contrast_pairs", "n_score_pairs", "n_manifest_rows",
    "n_pair_construction_exclusions", "n_explicitly_non_nominated_rows",
    "population_scope_counts", "exclusion_reason_counts", "error_ref",
    "error_alt", "min_evidence", "min_evidence_source",
    "poor_fit_residual", "poor_fit_residual_source", "source_decisions",
    "validation_summary", "samples_path", "pileup_sites_path",
    "pileup_observations_path", "frozen_v3_probability_path",
    "frozen_v3_provenance_path", "frozen_v6_3_cell_path",
    "frozen_v6_3_review_only_path", "v6_3_aggregator_path",
    "pair_builder_path", "warnings",
    "score_scope_contract_counts", "schema_version",
]


def candidate_axis_pairs_parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Build one library's fixed A/B candidate-axis manifest from "
            "already-finalized supported reconciliation events. "
            "Retained cells are nonvoting, selection-conditioned contrasts."
        )
    )
    parser.add_argument("--libraries", nargs="+", required=True)
    parser.add_argument("--decisions-root", required=True)
    parser.add_argument("--metadata-root", required=True)
    parser.add_argument("--validation-summary", required=True)
    parser.add_argument("--event-id", default="")
    parser.add_argument("--proposed-identity", default="")
    parser.add_argument("--output-root", required=True)
    parser.add_argument("--samples", default="")
    parser.add_argument("--pileup-sites", default="")
    parser.add_argument("--pileup-observations", default="")
    parser.add_argument("--frozen-v3-probability", default="")
    parser.add_argument("--frozen-v3-provenance", default="")
    parser.add_argument("--frozen-v6-3-cell", default="")
    parser.add_argument("--frozen-v6-3-review-only", default="")
    parser.add_argument(
        "--v6-3-source",
        default="", help="Retired compatibility argument; ignored",
    )
    parser.add_argument("--error-ref", type=float, default=0.001)
    parser.add_argument("--error-alt", type=float, default=0.001)
    parser.add_argument("--min-evidence", type=int, default=10)
    parser.add_argument(
        "--min-evidence-source",
        default="TETRA_SCORE_CALLS_SITE_AXIS_POLICY",
    )
    parser.add_argument("--poor-fit-residual", type=float, default=None)
    return parser.parse_args()


def _candidate_axis_atomic_tsv(path: Path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    # identity_reconciliation_common.write_tsv already stages and atomically
    # replaces while preserving gzip based on the final filename.
    write_tsv(str(path), rows, fields)


def _candidate_axis_file_record(path):
    if not path:
        return {"path": "NA", "size": "NA", "mtime": "NA"}
    resolved = Path(path).resolve()
    if not resolved.is_file():
        raise FileNotFoundError(f"required candidate-axis input is missing: {resolved}")
    stat_result = resolved.stat()
    return {
        "path": str(resolved),
        "size": str(stat_result.st_size),
        "mtime": str(stat_result.st_mtime_ns),
    }


def _candidate_axis_optional_file_record(path):
    if not path or not Path(path).is_file():
        return {"path": "NA", "size": "NA", "mtime": "NA"}
    return _candidate_axis_file_record(path)


def _candidate_axis_unanimous_finite(rows, field):
    values = set()
    for row in rows:
        raw = clean(row.get(field))
        if not raw:
            raise ValueError(f"frozen V3 row is missing {field}")
        value = float(raw)
        if not math.isfinite(value):
            raise ValueError(f"frozen V3 {field} is nonfinite")
        values.add(value)
    if len(values) != 1:
        raise ValueError(
            f"frozen V3 {field} must be one unanimous run-level value; saw {sorted(values)}"
        )
    return next(iter(values))


def _candidate_axis_resolve_inputs(args, library):
    samples, sites, observations = args.samples, args.pileup_sites, args.pileup_observations
    if not samples or not sites or not observations:
        raise ValueError("samples, pileup sites, and pileup observations must be supplied explicitly")
    return {
        "v3_probability": "", "v3_provenance": "", "v3_provenance_row": {},
        "samples": str(Path(samples).resolve()), "sites": str(Path(sites).resolve()),
        "observations": str(Path(observations).resolve()),
    }


def _candidate_axis_bool(value):
    normalized = clean(value).upper()
    if normalized in {"TRUE", "1", "YES", "Y"}:
        return True
    if normalized in {"FALSE", "0", "NO", "N"}:
        return False
    raise ValueError(f"expected an explicit TRUE/FALSE value, saw {value!r}")


def _candidate_axis_source_audit_row(status, check, value, detail="", record=None):
    record = record or {"path": "NA", "size": "NA", "mtime": "NA"}
    return {
        "status": status,
        "check": check,
        "value": value if value not in {None, ""} else "NA",
        "detail": detail or "NA",
        "path": record["path"],
        "size_bytes": record["size"],
        "mtime_ns": record["mtime"],
        "schema_version": "identity_candidate_axis_pair_source_audit_v1",
    }


def _candidate_axis_manifest_row(
    source,
    event_metadata,
    library,
    barcode,
    pair_id,
    role,
    genotype,
    original,
    fixed_proposal,
    project_status,
    admissibility,
    expected_status,
    population,
    retained,
    event_key,
):
    ploidy = _score_pair_ploidy(genotype)
    candidate_origin = (
        "ORIGINAL_ALLOWED_DEMUX"
        if role == "ORIGINAL_ALLOWED_DEMUX"
        else (
            "FROZEN_SUPPORTED_EVENT_PROPOSAL_CONTRAST"
            if retained
            else "RECONCILIATION_NOMINATED_SWAP"
        )
    )
    pair_source = (
        "RETAINED_KEEP_CELL_VS_FROZEN_SUPPORTED_EVENT_PROPOSAL"
        if retained
        else "POST_RECONCILIATION_DECISION_TABLE"
    )
    contract = (
        CANDIDATE_AXIS_RETAINED_CONTRACT
        if retained
        else CANDIDATE_AXIS_OPERATIONAL_CONTRACT
    )
    source_event = clean(source.get("event_id"))
    source_proposal = canonical_genotype(source.get("proposed_donor_genotype", ""))
    return {
        "library": library,
        "barcode": barcode,
        "hypothesis_id": pair_id + (
            ":ORIGINAL" if role == "ORIGINAL_ALLOWED_DEMUX" else ":FIXED_B"
        ),
        "state_notation": biological_state(genotype, ploidy),
        "donor_genotype": genotype,
        "donor_components": ",".join(donor_components(genotype)),
        "biological_ploidy": ploidy,
        "droplet_state": "SINGLE_CELL_CANDIDATE",
        "droplet_constituents": "",
        "candidate_origin": candidate_origin,
        "current_state_notation": biological_state(
            original, _score_pair_ploidy(original)
        ),
        "current_donor_genotype": original,
        "expected_genotype_status": expected_status,
        "project_genotype_status": project_status,
        "biological_admissibility": admissibility,
        "physical_resolution_status": (
            "CONSTRAINED_DEMUX_TOP_WINNER"
            if role == "ORIGINAL_ALLOWED_DEMUX"
            else (
                "FROZEN_SUPPORTED_EVENT_CONTRAST"
                if retained
                else clean(source.get("proposed_uid_resolution_status"))
                or "RECONCILIATION_NOMINATED"
            )
        ),
        "source_identity": clean(source.get("source_identity")),
        "replaced_component": clean(source.get("replaced_component")),
        "replacement_component": clean(source.get("replacement_component")),
        "preserved_partner": clean(source.get("preserved_partner")),
        "candidate_priority": 1 if role == "ORIGINAL_ALLOWED_DEMUX" else 2,
        "candidate_generation_notes": (
            "FROZEN_ORIGINAL_ALLOWED_DEMUX_TOP_WINNER"
            if role == "ORIGINAL_ALLOWED_DEMUX"
            else (
                "FROZEN_SUPPORTED_EVENT_PROPOSAL_CONTRAST_ONLY_SELECTION_CONDITIONED_NONVOTING"
                if retained
                else "EXACT_RECONCILIATION_PROPOSAL"
            )
        ),
        "schema_version": CANDIDATE_AXIS_PAIR_SCHEMA,
        "score_pair_id": pair_id,
        "score_pair_role": role,
        "score_pair_source": pair_source,
        "score_population_scope": population,
        "population_votes_in_authoritative_event": (
            "TRUE" if population in SCORE_PAIR_REASSIGNMENT_SCOPES else "FALSE"
        ),
        "supported_event_key": event_key,
        "selected_supported_event_id": clean(event_metadata.get("event_id")),
        "selected_supported_event_proposal": fixed_proposal,
        "reconciliation_event_id": clean(event_metadata.get("event_id")),
        "reconciliation_event_class": clean(event_metadata.get("event_class")),
        "reconciliation_event_confidence": clean(
            event_metadata.get("event_confidence")
        ),
        "reconciliation_final_action": clean(source.get("final_action")),
        "reconciliation_decision_confidence": clean(
            source.get("decision_confidence")
        ),
        "reconciliation_reassignment_applied": clean(
            source.get("reassignment_applied")
        ),
        "reconciliation_current_refined_assignment": canonical_genotype(
            source.get("current_refined_assignment", "")
        ),
        "reconciled_donor_genotype": canonical_genotype(
            source.get("reconciled_donor_genotype", "")
        ),
        "reconciled_droplet_state": clean(source.get("reconciled_droplet_state")),
        "original_demux_assignment": original,
        "proposed_donor_genotype": fixed_proposal,
        "reconciliation_nominated_swap": "" if retained else fixed_proposal,
        "candidate_b_fixed_identity": fixed_proposal,
        "source_reconciliation_event_id": source_event,
        "source_reconciliation_proposed_identity": source_proposal,
        "pair_construction_mode": (
            "SUPPORTED_EVENT_CHALLENGE"
            if retained
            else "RECONCILIATION_NOMINATED_SWAP"
        ),
        "score_scope_contract": contract,
    }


def candidate_axis_pairs_main():
    args = candidate_axis_pairs_parse_args()
    libraries = parse_library_spec(args.libraries)
    if len(libraries) != 1:
        raise ValueError("candidate-axis pair construction requires exactly one library")
    library = f"lib{libraries[0]}"
    targeted_event_id = clean(args.event_id)
    targeted_proposal = canonical_genotype(args.proposed_identity)
    if bool(targeted_event_id) != bool(targeted_proposal):
        raise ValueError(
            "candidate-axis event ID and proposal must be supplied together"
        )
    targeted_mode = bool(targeted_event_id)
    output_root = Path(args.output_root).resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    audit_path = output_root / f"{library}.candidate_axis_pair_source_audit.tsv"
    audit_rows = []
    warnings = []

    def audit(check, value, detail="", record=None, status="PASS"):
        audit_rows.append(_candidate_axis_source_audit_row(
            status, check, value, detail, record
        ))

    try:
        decisions_path = (
            Path(args.decisions_root).resolve()
            / f"{library}.reconciled_cells.tsv.gz"
        )
        validation_path = Path(args.validation_summary).resolve()
        metadata_root = Path(args.metadata_root).resolve()
        metadata_paths = {
            "expected_genotypes": metadata_root / "library_expected_genotypes.tsv",
            "global_biological_lines": metadata_root / "global_biological_lines.tsv",
            "global_donors": metadata_root / "global_donors.tsv",
        }
        input_paths = _candidate_axis_resolve_inputs(args, library)
        records = {
            "decisions": _candidate_axis_file_record(decisions_path),
            "validation": _candidate_axis_file_record(validation_path),
            "samples": _candidate_axis_file_record(input_paths["samples"]),
            "pileup_sites": _candidate_axis_file_record(input_paths["sites"]),
            "pileup_observations": _candidate_axis_file_record(
                input_paths["observations"]
            ),
            "frozen_v3_provenance": _candidate_axis_optional_file_record(
                input_paths["v3_provenance"]
            ),
        }
        for name, path in metadata_paths.items():
            records[name] = _candidate_axis_file_record(path)
        records["frozen_v6_3_cell"] = _candidate_axis_optional_file_record(
            ""
        )
        records["frozen_v6_3_review_only"] = _candidate_axis_optional_file_record(
            ""
        )
        for name, record in records.items():
            audit(
                f"INPUT_{name.upper()}",
                "PRESENT" if record["path"] != "NA" else "OPTIONAL_ABSENT",
                record=record,
            )

        validation_rows = read_tsv(str(validation_path))
        if not validation_rows:
            raise ValueError("validation summary is empty")
        for row in validation_rows:
            if clean(row.get("status")).upper() != "PASS" or int(float(
                clean(row.get("n_failures")) or -1
            )) != 0:
                raise ValueError("validation summary is not an all-PASS zero-failure ledger")
        if validation_path.stat().st_mtime_ns < decisions_path.stat().st_mtime_ns:
            raise ValueError("validation summary predates the selected decision table")
        audit("VALIDATION_LEDGER", "ALL_PASS_ZERO_FAILURES")

        decisions = read_tsv(str(decisions_path))
        if not decisions:
            raise ValueError("selected decision table is empty")
        seen_barcodes = set()
        for row in decisions:
            barcode = clean(row.get("barcode"))
            if not barcode or barcode in seen_barcodes:
                raise ValueError(
                    f"decision table has blank or duplicate barcode: {barcode!r}"
                )
            seen_barcodes.add(barcode)
            if clean(row.get("library")) not in {library, str(libraries[0])}:
                raise ValueError(
                    f"decision table contains a cross-library row: {row.get('library')!r}"
                )

        authoritative_by_event = defaultdict(list)
        all_supported_by_stratum = defaultdict(set)
        for row in decisions:
            event_key = _score_pair_event_key(row)
            original = canonical_genotype(
                row.get("original_demux_assignment", "")
            )
            nonidentity_reason, _ = _score_pair_nonidentity_event_reason(row)
            if (
                clean(row.get("final_action")).upper() == "REASSIGN_GENOTYPE"
                and clean(row.get("event_class")).upper()
                in SCORE_PAIR_SUPPORTED_SWAP_EVENT_CLASSES
                and event_key[0] and event_key[1] and original
                and event_key[1] != original
                and not nonidentity_reason
            ):
                authoritative_by_event[event_key].append(row)
                all_supported_by_stratum[original].add(event_key)

        supported_event_keys = set(authoritative_by_event)
        requested_key = (targeted_event_id, targeted_proposal)
        if targeted_mode:
            if requested_key not in supported_event_keys:
                raise ValueError(
                    "targeted candidate-axis event is not an already-finalized "
                    f"supported event: {library}|{targeted_event_id}|{targeted_proposal}"
                )
            selected_event_keys = {requested_key}
        else:
            selected_event_keys = set(supported_event_keys)

        event_metadata = {}
        source_strata = {}
        metadata_keys = (
            "event_id", "event_class", "event_confidence",
        )
        for selected_key in sorted(selected_event_keys):
            rows = authoritative_by_event[selected_key]
            for field in metadata_keys:
                values = {clean(row.get(field)) for row in rows}
                if len(values) != 1 or not next(iter(values)):
                    raise ValueError(
                        "finalized event has inconsistent or blank "
                        f"{field}: {library}|{selected_key[0]}|{selected_key[1]} "
                        f"values={sorted(values)}"
                    )
            event_metadata[selected_key] = rows[0]
            strata = {
                canonical_genotype(row.get("original_demux_assignment", ""))
                for row in rows
            }
            if "" in strata or not strata:
                raise ValueError(
                    "finalized event has blank/no authoritative source strata: "
                    f"{library}|{selected_key[0]}|{selected_key[1]}"
                )
            source_strata[selected_key] = strata
        audit(
            "SELECTED_FINALIZED_EVENT_KEYS",
            ";".join(
                _score_pair_event_key_text(library, key)
                for key in sorted(selected_event_keys)
            ) or "NONE",
            "TARGETED_DIAGNOSTIC" if targeted_mode else "ROUTINE_AUTOMATIC",
        )
        audit(
            "AUTHORITATIVE_SOURCE_STRATA",
            ";".join(
                f"{_score_pair_event_key_text(library, key)}="
                + ",".join(sorted(source_strata[key]))
                for key in sorted(selected_event_keys)
            ) or "NONE",
        )

        records["frozen_v3_probability"] = _candidate_axis_optional_file_record(
            input_paths["v3_probability"]
        )
        records["v6_3_source"] = _candidate_axis_optional_file_record("")
        expected_by_library = expected_metadata(str(metadata_root))
        global_lines, global_donors = project_biological_universe(str(metadata_root))
        expected_here = expected_by_library.get(library, {})

        error_ref, error_alt = args.error_ref, args.error_alt
        if not (math.isfinite(error_ref) and math.isfinite(error_alt)
                and 0 <= error_ref <= 1 and 0 <= error_alt <= 1
                and error_ref + error_alt < 1):
            raise ValueError("error_ref/error_alt must define a finite valid sequencing-error transform")
        audit("ERROR_REF", repr(error_ref), "explicit scorer configuration")
        audit("ERROR_ALT", repr(error_alt), "explicit scorer configuration")
        provenance = input_paths["v3_provenance_row"]
        if "demux_nomito" not in records["pileup_sites"]["path"].lower():
            raise ValueError(
                "pileup-site path does not prove the production demux_nomito nuclear source"
            )
        audit(
            "NUCLEAR_EVIDENCE_IDENTITY", "EXPLICIT_DEMUX_NOMITO_INPUTS",
            "primary mitochondrial exclusion is independently enforced by the scorer",
        )
        poor_fit = args.poor_fit_residual
        poor_fit_source = "EXPLICIT_CLI"
        if poor_fit is None:
            raw = clean(provenance.get("poor_fit_residual"))
            if raw:
                poor_fit = float(raw)
                poor_fit_source = "FROZEN_V3_PROVENANCE"
            else:
                poor_fit = 0.30
                poor_fit_source = "DEFAULT_0.30"
        if not math.isfinite(poor_fit) or not 0 <= poor_fit <= 1:
            raise ValueError("poor_fit_residual must be finite within [0,1]")
        if args.min_evidence < 0:
            raise ValueError("min_evidence must be nonnegative")
        if not selected_event_keys:
            poor_fit_source = "NOT_APPLICABLE_ZERO_EVENT"
        audit("MIN_EVIDENCE", str(args.min_evidence), args.min_evidence_source)
        audit("POOR_FIT_RESIDUAL", repr(poor_fit), poor_fit_source)

        samples = [line.strip() for line in Path(records["samples"]["path"]).read_text().splitlines() if line.strip()]
        if not samples or len(samples) != len(set(samples)):
            raise ValueError("nuclear sample vector is empty or contains duplicates")
        sample_set = set(samples)
        for _, selected_proposal in sorted(selected_event_keys):
            for component in donor_components(selected_proposal):
                if component not in sample_set:
                    raise ValueError(
                        "selected proposal component is absent from nuclear "
                        f"sample vector: {component}"
                    )
        audit("NUCLEAR_SAMPLE_VECTOR", "UNIQUE_NONBLANK")

        molecule_path = clean(provenance.get("pileup_molecules_path"))
        molecule_basis = Counter()
        if molecule_path and Path(molecule_path).is_file():
            import gzip
            with gzip.open(molecule_path, "rt") as handle:
                for index, line in enumerate(handle):
                    fields = line.rstrip("\n\r").split("\t")
                    if len(fields) >= 3:
                        molecule_basis[fields[2].strip() or "BLANK"] += 1
                    if index >= 99999:
                        break
            audit(
                "MOLECULE_SIDECAR_SCHEMA_INSPECTION",
                ",".join(f"{key}:{value}" for key, value in sorted(molecule_basis.items())) or "EMPTY",
                "inspection only; molecule data never changes the fixed site-balanced primary axis",
            )
        else:
            audit("MOLECULE_SIDECAR_SCHEMA_INSPECTION", "ABSENT")

        manifest_rows = []
        exclusions = []
        exclusion_counts = Counter()
        population_counts = Counter()
        explicitly_non_nominated = 0

        def exclude(
            source, reason, detail, contract=CANDIDATE_AXIS_OPERATIONAL_CONTRACT,
            selected_key=None,
        ):
            if selected_key is None:
                selected_key = (
                    next(iter(selected_event_keys))
                    if len(selected_event_keys) == 1
                    else ("MULTIPLE", "MULTIPLE")
                )
            selected_metadata = event_metadata.get(selected_key, {})
            exclusion_counts[reason] += 1
            exclusions.append({
                "exclusion_stage": "PAIR_CONSTRUCTION",
                "library": library,
                "barcode": clean(source.get("barcode")),
                "original_demux_assignment": canonical_genotype(
                    source.get("original_demux_assignment", "")
                ),
                "proposed_donor_genotype": canonical_genotype(
                    source.get("proposed_donor_genotype", "")
                ),
                "source_reconciliation_event_id": clean(source.get("event_id")),
                "source_reconciliation_proposed_identity": canonical_genotype(
                    source.get("proposed_donor_genotype", "")
                ),
                "reconciliation_event_id": selected_key[0],
                "reconciliation_event_class": (
                    clean(selected_metadata.get("event_class")) or "MULTIPLE"
                ),
                "reconciliation_final_action": clean(source.get("final_action")),
                "exclusion_reason": reason,
                "detail": detail,
                "selected_supported_event_id": selected_key[0],
                "selected_supported_event_proposal": selected_key[1],
                "score_scope_contract": contract,
                "schema_version": CANDIDATE_AXIS_PAIR_SCHEMA,
            })

        admitted_barcodes = set()

        def admit(source, population, retained, selected_key):
            barcode = clean(source.get("barcode"))
            if barcode in admitted_barcodes:
                raise ValueError(
                    f"barcode admitted to more than one candidate-axis population: {barcode}"
                )
            original = canonical_genotype(source.get("original_demux_assignment", ""))
            event_id, proposal = selected_key
            metadata = event_metadata[selected_key]
            event_key = _score_pair_event_key_text(library, selected_key)
            original_status, original_admissibility = candidate_biological_status(
                original, expected_here, global_lines, global_donors
            )
            proposed_status, proposed_admissibility = candidate_biological_status(
                proposal, expected_here, global_lines, global_donors
            )
            if not original:
                exclude(source, "MISSING_ORIGINAL_ALLOWED_DEMUX", "original assignment is blank", selected_key=selected_key)
                return
            if original not in expected_here:
                exclude(
                    source, "ORIGINAL_NOT_IN_ALLOWED_LIBRARY_ROSTER",
                    f"original={original}; project_status={original_status}", selected_key=selected_key,
                )
                return
            allowed_admissibility = {
                "SINGLET_IDENTITY_CANDIDATE", "BIOLOGICAL_SINGLE_CELL_ALLOWED"
            }
            if original_admissibility not in allowed_admissibility:
                exclude(
                    source, "ORIGINAL_NOT_A_BIOLOGICAL_SINGLE_CELL_IDENTITY",
                    f"admissibility={original_admissibility}", selected_key=selected_key,
                )
                return
            if proposed_admissibility not in allowed_admissibility:
                exclude(
                    source, "PROPOSED_SWAP_NOT_A_REAL_BIOLOGICAL_LINE",
                    f"project_status={proposed_status}; admissibility={proposed_admissibility}", selected_key=selected_key,
                )
                return
            if proposal in expected_here:
                exclude(
                    source, "PROPOSED_IDENTITY_ALREADY_ALLOWED_IN_LIBRARY",
                    "fixed proposal must remain library-unexpected", selected_key=selected_key,
                )
                return
            if original == proposal:
                exclude(source, "IDENTICAL_FIXED_CANDIDATES", "A and B are identical", selected_key=selected_key)
                return
            if _score_pair_same_snp_identity(original, proposal):
                exclude(
                    source, "SAME_DONOR_PLOIDY_NOT_NUCLEAR_SCOREABLE",
                    "A versus A+A is not admitted to the nuclear candidate axis", selected_key=selected_key,
                )
                return
            missing_components = [
                component
                for genotype in (original, proposal)
                for component in donor_components(genotype)
                if component not in sample_set
            ]
            if missing_components:
                exclude(
                    source, "CANDIDATE_COMPONENT_MISSING_FROM_NUCLEAR_SAMPLE_VECTOR",
                    ",".join(sorted(set(missing_components))), selected_key=selected_key,
                )
                return
            pair_id = f"{library}:{barcode}:CANDIDATE_AXIS_PILOT"
            b_role = (
                "FROZEN_SUPPORTED_EVENT_PROPOSAL_CONTRAST"
                if retained
                else "RECONCILIATION_NOMINATED_SWAP"
            )
            rows = [
                _candidate_axis_manifest_row(
                    source, metadata, library, barcode, pair_id,
                    "ORIGINAL_ALLOWED_DEMUX", original, original, proposal,
                    original_status, original_admissibility, "EXPECTED",
                    population, retained, event_key,
                ),
                _candidate_axis_manifest_row(
                    source, metadata, library, barcode, pair_id,
                    b_role, proposal, original, proposal, proposed_status,
                    proposed_admissibility,
                    "UNEXPECTED_RECONCILIATION_NOMINATION" if not retained
                    else "FROZEN_SUPPORTED_EVENT_PROPOSAL_CONTRAST",
                    population, retained, event_key,
                ),
            ]
            shared_fields = [
                field for field in CANDIDATE_AXIS_EXTRA_FIELDS
                if field not in {"score_pair_role"}
            ]
            for field in shared_fields:
                if rows[0].get(field) != rows[1].get(field):
                    raise ValueError(
                        f"internal candidate-axis pair metadata mismatch: {barcode} {field}"
                    )
            manifest_rows.extend(rows)
            population_counts[population] += 1
            admitted_barcodes.add(barcode)

        for source in decisions:
            row_event = clean(source.get("event_id"))
            row_proposal = canonical_genotype(source.get("proposed_donor_genotype", ""))
            action = clean(source.get("final_action")).upper()
            row_key = (row_event, row_proposal)
            if row_key in selected_event_keys:
                population = _score_pair_population_scope(source, supported_event_keys)
                if population in {
                    SCORE_PAIR_APPLIED_REASSIGNMENT,
                    SCORE_PAIR_RECOMMENDED_NOT_APPLIED,
                    SCORE_PAIR_SUPPORTED_EVENT_HELD_CELL,
                    SCORE_PAIR_REVIEW_ONLY,
                }:
                    admit(source, population, retained=False, selected_key=row_key)
                    continue
                if action != "KEEP":
                    reason, detail = _score_pair_scope_exclusion_reason(
                        source, supported_event_keys
                    )
                    exclude(source, reason, detail, selected_key=row_key)
                    continue

            original = canonical_genotype(source.get("original_demux_assignment", ""))
            if action != "KEEP":
                explicitly_non_nominated += 1
                continue
            retained_contract = CANDIDATE_AXIS_RETAINED_CONTRACT
            selected_key = None
            if row_event or row_proposal:
                if row_key in selected_event_keys and original in source_strata[row_key]:
                    selected_key = row_key
                elif any(
                    original in source_strata[key] for key in selected_event_keys
                ):
                    exclude(
                        source, "RETAINED_CELL_HAS_DIFFERENT_NOMINATED_EVENT",
                        f"source_event={row_event or 'NA'}; source_proposal={row_proposal or 'NA'}",
                        retained_contract, row_key if row_key in selected_event_keys else None,
                    )
                    continue
                else:
                    explicitly_non_nominated += 1
                    continue
            else:
                mappings = all_supported_by_stratum.get(original, set())
                selected_mappings = mappings & selected_event_keys
                if len(mappings) > 1 and selected_mappings:
                    exclude(
                        source, "AMBIGUOUS_RETAINED_CONTRAST_EVENT_MAPPING",
                        ";".join(
                            f"{eid}|{candidate}"
                            for eid, candidate in sorted(mappings)
                        ),
                        retained_contract,
                    )
                    continue
                if len(mappings) == 1 and len(selected_mappings) == 1:
                    selected_key = next(iter(selected_mappings))
                else:
                    explicitly_non_nominated += 1
                    continue
            try:
                applied = _candidate_axis_bool(source.get("reassignment_applied"))
            except ValueError:
                exclude(
                    source, "RETAINED_REASSIGNMENT_APPLIED_NOT_EXPLICIT_FALSE",
                    f"value={clean(source.get('reassignment_applied')) or 'MISSING'}",
                    retained_contract, selected_key,
                )
                continue
            if applied:
                exclude(
                    source, "RETAINED_REASSIGNMENT_APPLIED_NOT_FALSE",
                    "final_action KEEP cannot be a retained contrast when reassignment_applied is true",
                    retained_contract, selected_key,
                )
                continue
            reconciled = canonical_genotype(source.get("reconciled_donor_genotype", ""))
            if reconciled != original:
                exclude(
                    source, "RETAINED_RECONCILED_IDENTITY_DIFFERS_FROM_ORIGINAL",
                    f"reconciled={reconciled or 'NA'}; original={original}",
                    retained_contract, selected_key,
                )
                continue
            droplet = clean(source.get("reconciled_droplet_state")).upper()
            if droplet != "SINGLE_CELL":
                exclude(
                    source, "RETAINED_NOT_RECONCILED_SINGLE_CELL",
                    f"reconciled_droplet_state={droplet or 'MISSING'}",
                    retained_contract, selected_key,
                )
                continue
            admit(
                source, CANDIDATE_AXIS_RETAINED, retained=True,
                selected_key=selected_key,
            )

        manifest_fields = FIELDS + [
            field for field in CANDIDATE_AXIS_EXTRA_FIELDS if field not in FIELDS
        ]
        if len(manifest_rows) % 2:
            raise ValueError("candidate-axis manifest row count is not divisible by two")
        pair_ids = Counter(row["score_pair_id"] for row in manifest_rows)
        if any(count != 2 for count in pair_ids.values()):
            raise ValueError("candidate-axis manifest contains a pair with other than two rows")
        retained_count = population_counts[CANDIDATE_AXIS_RETAINED]
        if retained_count == 0:
            warnings.append("NO_UNAMBIGUOUS_RETAINED_CONTRASTS")
        if not selected_event_keys:
            warnings.append("NO_FINALIZED_SUPPORTED_EVENTS")

        manifest_path = output_root / f"{library}.candidate_axis_pairs.tsv.gz"
        exclusion_path = output_root / f"{library}.candidate_axis_pair_exclusions.tsv.gz"
        summary_path = output_root / f"{library}.candidate_axis_pair_summary.tsv"
        _candidate_axis_atomic_tsv(manifest_path, manifest_rows, manifest_fields)
        _candidate_axis_atomic_tsv(
            exclusion_path, exclusions, CANDIDATE_AXIS_EXCLUSION_FIELDS
        )
        if len(selected_event_keys) == 1:
            summary_key = next(iter(selected_event_keys))
            summary_metadata = event_metadata[summary_key]
            summary_event_id, summary_proposal = summary_key
            summary_event_key = _score_pair_event_key_text(library, summary_key)
            summary_event_class = clean(summary_metadata.get("event_class"))
            summary_event_confidence = clean(summary_metadata.get("event_confidence"))
            summary_strata = ",".join(sorted(source_strata[summary_key]))
        elif selected_event_keys:
            summary_event_id = summary_proposal = summary_event_key = "MULTIPLE"
            summary_event_class = summary_event_confidence = summary_strata = "MULTIPLE"
        else:
            summary_event_id = summary_proposal = summary_event_key = "NONE"
            summary_event_class = summary_event_confidence = summary_strata = "NONE"
        summary = {
            "library": library,
            "selected_supported_event_id": summary_event_id,
            "selected_supported_event_proposal": summary_proposal,
            "supported_event_key": summary_event_key,
            "selected_event_class": summary_event_class,
            "selected_event_confidence": summary_event_confidence,
            "authoritative_original_assignment_strata": summary_strata,
            "n_decision_rows": len(decisions),
            "n_applied_reassignment_pairs": population_counts[SCORE_PAIR_APPLIED_REASSIGNMENT],
            "n_recommended_not_applied_pairs": population_counts[SCORE_PAIR_RECOMMENDED_NOT_APPLIED],
            "n_supported_event_held_pairs": population_counts[SCORE_PAIR_SUPPORTED_EVENT_HELD_CELL],
            "n_review_only_pairs": population_counts[SCORE_PAIR_REVIEW_ONLY],
            "n_retained_original_contrast_pairs": retained_count,
            "n_score_pairs": len(pair_ids),
            "n_manifest_rows": len(manifest_rows),
            "n_pair_construction_exclusions": len(exclusions),
            "n_explicitly_non_nominated_rows": explicitly_non_nominated,
            "population_scope_counts": ",".join(
                f"{key}:{value}" for key, value in sorted(population_counts.items())
            ) or "NONE",
            "exclusion_reason_counts": ",".join(
                f"{key}:{value}" for key, value in sorted(exclusion_counts.items())
            ) or "NONE",
            "error_ref": repr(error_ref) if selected_event_keys else "NA",
            "error_alt": repr(error_alt) if selected_event_keys else "NA",
            "min_evidence": args.min_evidence,
            "min_evidence_source": (
                args.min_evidence_source if selected_event_keys
                else "NOT_APPLICABLE_ZERO_EVENT"
            ),
            "poor_fit_residual": repr(poor_fit),
            "poor_fit_residual_source": poor_fit_source,
            "source_decisions": records["decisions"]["path"],
            "validation_summary": records["validation"]["path"],
            "samples_path": records["samples"]["path"],
            "pileup_sites_path": records["pileup_sites"]["path"],
            "pileup_observations_path": records["pileup_observations"]["path"],
            "frozen_v3_probability_path": records["frozen_v3_probability"]["path"],
            "frozen_v3_provenance_path": records["frozen_v3_provenance"]["path"],
            "frozen_v6_3_cell_path": records["frozen_v6_3_cell"]["path"],
            "frozen_v6_3_review_only_path": records["frozen_v6_3_review_only"]["path"],
            "v6_3_aggregator_path": records["v6_3_source"]["path"],
            "pair_builder_path": str(Path(__file__).resolve()),
            "warnings": ";".join(warnings) or "NONE",
            "score_scope_contract_counts": ",".join(
                f"{key}:{value}" for key, value in sorted(Counter(
                    row["score_scope_contract"] for row in manifest_rows
                    if row["score_pair_role"] == "ORIGINAL_ALLOWED_DEMUX"
                ).items())
            ) or "NONE",
            "schema_version": CANDIDATE_AXIS_PAIR_SCHEMA,
        }
        _candidate_axis_atomic_tsv(
            summary_path, [summary], CANDIDATE_AXIS_SUMMARY_FIELDS
        )
        audit("PAIR_COUNT", str(len(pair_ids)))
        audit("MANIFEST_ROW_COUNT", str(len(manifest_rows)))
        audit("PAIR_CONSTRUCTION_EXCLUSION_COUNT", str(len(exclusions)))
        audit("POPULATION_COUNTS", summary["population_scope_counts"])
        audit("PAIR_SOURCE_GATE", "PASS")
        _candidate_axis_atomic_tsv(
            audit_path, audit_rows, CANDIDATE_AXIS_AUDIT_FIELDS
        )
        print(
            f"{library}: candidate-axis finalized events={len(selected_event_keys)}; "
            f"pairs={len(pair_ids)} retained={retained_count} "
            f"exclusions={len(exclusions)}"
        )
        return 0
    except Exception as exc:
        audit("PAIR_SOURCE_GATE", "STOP", str(exc), status="STOP")
        _candidate_axis_atomic_tsv(
            audit_path, audit_rows, CANDIDATE_AXIS_AUDIT_FIELDS
        )
        raise


# -----------------------------------------------------------------------------
# finalize
# -----------------------------------------------------------------------------

from identity_direct_comparison import DIRECT_FIELDS

PREVIOUS_RELEASE_SCHEMA = "identity_reconciliation_final_v14_capture_donor_release"
MEASURED_DONOR_RELEASE_SCHEMA = "identity_reconciliation_final_v17_measured_required_donor_comparisons"
MEASURED_ADJUDICATION_RELEASE_SCHEMA = "identity_reconciliation_final_v18_measured_donor_adjudication"
EXACT_POPULATION_RELEASE_SCHEMA = "identity_reconciliation_final_v19_exact_population_release"
DONOR_SPECIFIC_RELEASE_SCHEMA = "identity_reconciliation_final_v20_donor_specific_release"
TARGETED_EVIDENCE_RELEASE_SCHEMA = "identity_reconciliation_final_v21_targeted_evidence_release"
FINAL_SCHEMA_VERSION = "identity_reconciliation_final_v22_independent_copy_evidence"
CAPTURE_DONOR_RELEASE_SCHEMAS = {
    PREVIOUS_RELEASE_SCHEMA, "identity_reconciliation_final_v15_direct_donor_comparisons",
    "identity_reconciliation_final_v16_evidence_backed_donor_rivals", MEASURED_DONOR_RELEASE_SCHEMA,
    MEASURED_ADJUDICATION_RELEASE_SCHEMA, EXACT_POPULATION_RELEASE_SCHEMA, DONOR_SPECIFIC_RELEASE_SCHEMA,
    TARGETED_EVIDENCE_RELEASE_SCHEMA, FINAL_SCHEMA_VERSION,
}
POLICY_REPLAY_SCHEMAS = {"identity_reconciliation_final_v13_tetraploid_support", *CAPTURE_DONOR_RELEASE_SCHEMAS}
FINAL_RESUMABLE_SCHEMA_VERSIONS = {
    # v7 is the completed all-40 checkpoint being reinterpreted.  Earlier
    # ledgers are intentionally not accepted because they are not guaranteed to
    # contain every evidence field used by the corrected production split.
    "identity_reconciliation_final_v7_production_change_boundary",
    "identity_reconciliation_final_v8_production_evidence_split",
    "identity_reconciliation_final_v9_symmetric_assessment",
    "identity_reconciliation_final_v10_donor_release",
    "identity_reconciliation_final_v11_donor_occupancy",
    "identity_reconciliation_final_v12_capture_occupancy",
    *POLICY_REPLAY_SCHEMAS,
}
FINAL_REVIEW_DISPOSITIONS = {
    "ACCEPT_PROPOSAL", "KEEP_CURRENT", "LEAVE_UNRESOLVED",
}
FINAL_NUCLEAR_PROPOSAL_PATTERNS = {
    "ALL_PROPOSAL", "PROPOSAL_PLURALITY_WITH_CURRENT_EXCEPTIONS",
}
FINAL_NUCLEAR_CURRENT_PATTERNS = {
    "ALL_CURRENT", "CURRENT_PLURALITY_WITH_PROPOSAL_EXCEPTIONS",
}
FINAL_PHASE3_MODIFIER_ORDER = (
    "AMBIENT_REFIT_SENSITIVE",
    "AMBIENT_REFIT_UNAVAILABLE",
    "NUCLEAR_CELL_HETEROGENEITY",
    "SAMPLING_ADJUSTED_FIT_DISAGREEMENT",
    "NUCLEAR_NONDISCRIMINATING",
    "NUCLEAR_UNSTABLE",
    "PAIR_INADEQUATE",
    "MITO_CONCORDANT",
    "MITO_DISCORDANT",
    "MITO_MIXED",
    "MITO_UNAVAILABLE",
    "PLOIDY_UNRESOLVED",
    "OCCUPANCY_UNRESOLVED",
    "METADATA_OR_LIBRARY_EXCHANGE_UNRESOLVED",
    "CHINOBO_CONGO_RELATED_PAIR",
)
FINAL_EVENT_DISPOSITION_FIELDS = [
    "library", "event_id", "event_class", "event_confidence",
    "n_initial_cells", "n_interpreted_cells",
    "n_nuclear_proposal_direction", "n_nuclear_current_direction",
    "n_nuclear_nondirectional", "nuclear_event_pattern",
    "controlled_ambient_pattern", "refitted_ambient_pattern",
    "identity_evidence_disposition", "evidence_modifiers",
    "mechanism_disposition", "review_scope", "review_reasons",
    "production_assignment_effect", "final_schema_version",
]
FINAL_ACTIONABLE_REVIEW_FIELDS = [
    "review_level", "library", "event_id", "barcode",
    "identity_evidence_disposition", "mechanism_disposition",
    "review_scope", "review_reasons", "review_disposition",
    "review_rationale", "comparison_current_assignment", "review_evidence_sha256",
    "nominated_proposal", "production_assignment",
    "production_assignment_effect", "final_schema_version",
]
FINAL_AMBIENT_FIELDS = [
    "ambient_frozen_current_c", "ambient_frozen_proposal_c",
    "ambient_frozen_proposal_minus_current_c",
    "ambient_frozen_current_fit", "ambient_frozen_proposal_fit",
    "ambient_frozen_fit_delta",
    "ambient_frozen_current_exact_candidate_burden",
    "ambient_frozen_proposal_exact_candidate_burden",
    "ambient_frozen_profile_id", "ambient_frozen_evaluation_status",
    "ambient_arm_a_c", "ambient_arm_b_c", "ambient_arm_c_c",
    "ambient_arm_d_c", "ambient_roster_effect_b_minus_a",
    "ambient_assignment_effect_c_minus_b", "ambient_matched_refit_proposal_minus_current_c",
    "ambient_replacement_effect_d_minus_c",
    "ambient_combined_augmented_c_minus_a", "ambient_production_arm",
    "ambient_production_c", "ambient_production_minus_original_c",
    "ambient_exact_donor_burden_fields", "ambient_background_shift_fields",
    "ambient_evaluation_status",
]
FINAL_ASSESSMENT_FIELDS = [
    "identity_disposition", "original_assignment", "recommended_assignment",
    "change_applied", "application_status", "application_mode",
    "identity_resolution_status", "identity_evidence_limitations",
    "donor_identity_recommendation", "donor_identity_resolution_status",
    "donor_challenger_status", "released_donor_identity", "nn_supported_ploidy", "reconciled_biological_ploidy",
    "rna_identity_evidence_state", "atac_identity_evidence_state",
    "rna_best_identity", "atac_best_identity", "assay_nomination_conflict", "assay_candidate_ambiguity",
    "cell_review_disposition", "event_review_disposition", "review_disposition_conflict",
    "assessment_final_assignment", "strongest_competitor", "assessment_status",
    "assessment_reason", "identity_limitations", "downstream_eligibility",
    "rna_candidate_axis", "atac_candidate_axis", "joint_candidate_axis",
    "rna_axis_N", "rna_axis_D", "rna_axis_W",
    "atac_axis_N", "atac_axis_D", "atac_axis_W",
    "joint_axis_N", "joint_axis_D", "joint_axis_W", "joint_axis_model",
    "rna_assay_weight", "atac_assay_weight", "rna_assessment_status",
    "atac_assessment_status", "assessment_direction_conflict",
    "candidate_scope_complete", "assessment_expectation_model",
    "assessment_opposes_final", "candidate_ranking_contract",
    "n_assessment_candidates", "n_ranked_alternatives", "strongest_competitor_near_tie",
    "rna_ambient_candidate_axis", "atac_ambient_candidate_axis",
    "rna_ambient_assessment_status", "atac_ambient_assessment_status",
    "rna_ambient_axis_N", "rna_ambient_axis_D", "rna_ambient_axis_W",
    "atac_ambient_axis_N", "atac_ambient_axis_D", "atac_ambient_axis_W",
    "joint_ambient_candidate_axis", "joint_ambient_axis_N", "joint_ambient_axis_D", "joint_ambient_axis_W",
    "joint_ambient_axis_model", "joint_ambient_assessment_status", "joint_ambient_assessment_reason", "joint_ambient_direction_conflict",
]
PREDECESSOR_RELEASE_FIELDS = (
    "assignment_status", "released_donor_identity", "downstream_release_status",
    "review_reason", "review_reasons", "final_assignment", "nominated_proposal",
    "reconciled_biological_ploidy", "reconciled_droplet_state",
)
RELEASE_POLICY_FIELDS = (*CAPTURE_RELEASE_FIELDS, *NN_RELEASE_FIELDS, *DIRECT_FIELDS, *RETENTION_FIELDS,
    *POPULATION_RELEASE_FIELDS, *MEASURED_ENDPOINT_FIELDS, "residual_origin_fusion_genotypes",
    "explicit_multiplet_evidence", "donor_release_basis", "historical_ruled_out_donor", "biological_ploidy_basis", "capture_line_uid_candidates",
    *("predecessor_" + name for name in PREDECESSOR_RELEASE_FIELDS))
FINAL_CELL_FIELDS = [
    "library", "barcode", "demux_original_assignment",
    "demux_original_assignment_raw", "refined_assignment",
    "comparison_current_assignment", "nominated_proposal", "event_id", "review_evidence_sha256",
    "preliminary_reconciliation_action", "preliminary_action_applied",
    "preliminary_reconciled_assignment", "preliminary_decision_confidence",
    "preliminary_decision_reason_codes", "interpreted_identity",
    "scientific_recommendation", "recommendation_basis", "review_required",
    "review_reasons", "legacy_review_reasons", "review_disposition",
    "review_rationale",
    "review_record_scope", "review_record_target",
    "application_state", "application_reason", "production_assignment",
    "production_assignment_source", *THREE_STATE_ASSIGNMENT_FIELDS,
    *DOWNSTREAM_SAFE_ASSIGNMENT_FIELDS,
    "candidate_roster_relationship",
    "proposal_kind", "proposal_components", "axis_candidate_a_assignment",
    "axis_candidate_b_assignment",
    "axis_pair_relationship_to_current_proposal", "candidate_axis_scope_status",
    "candidate_axis_exclusion_reason", "nuclear_reconciliation_status",
    "nuclear_warning_reasons", "current_donor_composition",
    "proposal_donor_composition", "current_ploidy_state",
    "proposal_ploidy_state", "ploidy_evidence_status", "occupancy_state",
    "occupancy_evidence_status", "current_occupancy_status", "final_occupancy_status",
    *OCCUPANCY_FIELDS, *("current_" + field for field in OCCUPANCY_FIELDS),
    "current_physical_state",
    "proposed_physical_state", "known_line_relationship", "technical_state",
    "species_evidence_status", "mitochondrial_evidence_status",
    "mitochondrial_resolution_status", "atac_evidence_status",
] + SOURCE_FIELDS + FINAL_ASSESSMENT_FIELDS + FINAL_AMBIENT_FIELDS + [
    "uid_resolution_status", "uid_or_uid_set", "uid_candidate_count",
    "current_uid", "current_uid_candidates", "current_uid_candidate_count", "current_uid_resolution_status",
    "proposed_uid", "proposed_uid_candidates", "proposed_uid_candidate_count", "proposed_uid_resolution_status",
    "reconciled_droplet_state", "metadata_event_status",
    "metadata_amendment_proposal", "library_exchange_status",
    "downstream_release_status", "downstream_exclusion_reason",
    "event_identity_evidence_disposition", "event_review_scope",
    "review_scope", "cell_exception_reasons",
    "policy_version", "run_id", "final_schema_version", *RELEASE_POLICY_FIELDS,
]

FINAL_DOWNSTREAM_SAFE_FIELDS = [
    "library", "barcode", "comparison_current_assignment",
    *THREE_STATE_ASSIGNMENT_FIELDS,
    "production_assignment", "downstream_release_status",
    "downstream_safe_assignment", "downstream_assignment_status",
    "downstream_safe_change_applied", "downstream_safe_assignment_source",
    "downstream_exclusion_reason", "historical_ruled_out_donor", "review_required", "review_reasons",
    "event_id", "metadata_event_status", "library_exchange_status",
]
FINAL_PRIMARY_ASSIGNMENT_FIELDS = [
    "library", "barcode", "identity_disposition", "original_assignment",
    "current_assignment", "recommended_assignment", "final_assignment",
    "change_applied", "application_status", "strongest_competitor",
    "joint_candidate_axis", "rna_candidate_axis", "atac_candidate_axis",
    "joint_ambient_candidate_axis", "joint_ambient_assessment_status",
    "assessment_status", "assessment_reason", "identity_limitations",
    "downstream_eligibility",
    "donor_challenger_status", "released_donor_identity", "reconciled_droplet_state", "reconciled_biological_ploidy",
    # Compatibility aliases remain through consumer migration. Numerical model
    # details and old diagnostic keys live in the full ledger and detail tables.
    "assignment_status", "proposed_assignment", "assignment_change",
    "review_reason", "evidence_summary", *RELEASE_POLICY_FIELDS, "nominated_proposal", "review_required",
]

FINAL_STATUS_SUMMARY_FIELDS = [
    "library", "assignment_status", "n_cells", "percentage",
]
FINAL_APPLIED_CHANGE_FIELDS = [
    "library", "current_assignment", "final_assignment", "n_cells",
]
FINAL_REVIEW_TRANSITION_FIELDS = [
    "library", "current_assignment", "proposed_assignment",
    "assignment_change", "n_cells",
]
FINAL_REVIEW_NEEDED_FIELDS = [
    "library", "barcode", "current_assignment", "proposed_assignment",
    "comparison_current_assignment", "nominated_proposal", "review_evidence_sha256",
    "assignment_change", "review_reason", "review_reasons", "evidence_summary", "reconciled_droplet_state",
    "downstream_release_status", "downstream_exclusion_reason",
    "nuclear_reconciliation_status", "candidate_axis_scope_status",
    "candidate_axis_fold_direction_stability_status",
    "atac_evidence_status", "mitochondrial_evidence_status",
    "ploidy_evidence_status", "occupancy_evidence_status",
    "technical_state", "ambient_frozen_proposal_minus_current_c",
    "ambient_assignment_effect_c_minus_b", "ambient_matched_refit_proposal_minus_current_c",
    "donor_release_basis", "historical_ruled_out_donor", "donor_challenger_status", "biological_ploidy_basis", *DIRECT_FIELDS,
]
FINAL_TRANSITION_FIELDS = [
    "comparison_current_assignment", "production_assignment", "n_cells",
    "fraction_of_subset", "n_libraries", "libraries_and_counts",
    "n_events", "events_and_counts", "event_class_counts",
    "event_confidence_counts", "downstream_exclusion_reason_counts",
    "review_reason_counts", "metadata_event_status_counts",
    "library_exchange_status_counts", "ploidy_evidence_status_counts",
    "mitochondrial_evidence_status_counts",
]
FINAL_PREWRITE_MANIFEST_FIELDS = [
    "path", "size_bytes", "modification_time_utc", "sha256",
]

# Finalization historically placed plots beside the aggregate table directory.
# The orchestrator can now supply one physical, centralized figure directory.
FINAL_FIGURE_ROOT_OVERRIDE = None


def _final_figure_root(output_root):
    if FINAL_FIGURE_ROOT_OVERRIDE is not None:
        return Path(FINAL_FIGURE_ROOT_OVERRIDE)
    return Path(output_root).parent / "plots"


def finalize_parse_args():
    p = argparse.ArgumentParser(
        description="Finalize validated reconciliation with frozen nuclear and ambient evidence."
    )
    p.add_argument("--libraries", nargs="+", required=True)
    p.add_argument("--demux-root", required=True)
    p.add_argument("--candidate-root", required=True)
    p.add_argument("--decisions-root", required=True)
    p.add_argument("--candidate-axis-root", default="")
    p.add_argument("--workers", type=int, default=1, help="Concurrent capture evidence joins during finalization")
    p.add_argument("--frozen-ambient-root", default="")
    p.add_argument("--four-arm-root", default="")
    p.add_argument("--review-input", default="")
    p.add_argument("--evidence-mode", choices=("rna", "rna-atac"), default="rna")
    p.add_argument("--run-id", default="")
    p.add_argument(
        "--checkpoint-only", action="store_true",
        help=("reinterpret the completed final-cell checkpoint and rewrite "
              "assignment products without rebuilding evidence joins"))
    p.add_argument("--expected-release-sha256",
                   help="Process only this published final release receipt on a checkpoint replay")
    p.add_argument("--donor-repair-scope", choices=("nominations",),
                   help="Use targeted donor comparisons measured for this source release and scope")
    p.add_argument("--copy-controls", help="Optional manifest of saved copy-control comparisons")
    p.add_argument("--copy-controls-sha256", help=argparse.SUPPRESS)
    p.add_argument("--release-validation-spec", help="Validate the staged policy replay before publication")
    p.add_argument("--nn-homotypic-threshold", type=float, help="Tetraploid cutoff from the selected NN model")
    p.add_argument(
        "--figure-root", default="",
        help=("Physical directory for reconciliation figures. When omitted, "
              "retain the historical <final-root>/plots location."))
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--auto-apply", dest="auto_apply", action="store_true")
    mode.add_argument("--review-only", dest="auto_apply", action="store_false")
    p.set_defaults(auto_apply=None)
    p.add_argument("--output-root", required=True)
    return p.parse_args()


def _final_library(value):
    value = clean(value)
    match = re.fullmatch(r"(?:lib)?(\d+)", value, flags=re.I)
    return f"lib{int(match.group(1))}" if match else value


def _final_bool(value):
    return clean(value).lower() in {"1", "true", "yes", "y"}


def _final_na(value):
    value = clean(value)
    return value if value and value.upper() != "NAN" else "NA"


def _final_resolved_droplet_state(preliminary):
    """Preserve the resolved upstream state, never a proposal or warning flag."""
    return clean(preliminary.get("reconciled_droplet_state")).upper() or "UNKNOWN"


def _final_float(value):
    value = ffloat(value)
    return value if math.isfinite(value) else math.nan


def _final_counter(values):
    counts = Counter(_final_na(value) for value in values)
    return ";".join(f"{key}:{counts[key]}" for key in sorted(counts, key=natural_key)) or "NONE"


def _final_multi_values(value):
    return [
        item for item in (clean(part) for part in clean(value).split(";"))
        if item and item.upper() not in {"NA", "NONE"}
    ] or ["NONE"]


def _final_changed(row):
    return clean(row.get("assignment_status")).upper() in {
        ASSIGNMENT_STATUS_APPLIED, ASSIGNMENT_STATUS_REVIEW}


def _final_changed_held(row):
    return clean(row.get("assignment_status")).upper() == ASSIGNMENT_STATUS_REVIEW


def _final_joint_supported_held(row):
    return (
        _final_changed_held(row)
        and clean(row.get("nuclear_reconciliation_status")).upper()
        == "NUCLEAR_SUPPORTS_PROPOSAL"
        and clean(row.get("atac_evidence_status")).upper()
        == "ATAC_SUPPORTS_ALTERNATIVE"
        and clean(row.get("ploidy_evidence_status")).upper()
        != "SUPPORTS_CURRENT"
        and clean(row.get("mitochondrial_evidence_status")).upper()
        != "SUPPORTS_CURRENT"
    )


def _final_transition_summary(rows, event_by_key):
    grouped = defaultdict(list)
    for row in rows:
        grouped[(
            canonical_genotype(row.get("current_assignment", "")
                               or row.get("comparison_current_assignment", "")),
            canonical_genotype(row.get("proposed_assignment", "")
                               or row.get("nominated_proposal", "")),
        )].append(row)
    total = len(rows)
    out = []
    for (current, production), linked in grouped.items():
        event_keys = {
            (row["library"], clean(row.get("event_id")) or "NA")
            for row in linked
        }
        event_rows = [
            event_by_key.get(
                (row["library"], clean(row.get("event_id")) or "NA"), {})
            for row in linked
        ]
        out.append({
            "comparison_current_assignment": current or "NA",
            "production_assignment": production or "NA",
            "n_cells": len(linked),
            "fraction_of_subset": len(linked) / total if total else 0.0,
            "n_libraries": len({row["library"] for row in linked}),
            "libraries_and_counts": _final_counter(
                row["library"] for row in linked),
            "n_events": len(event_keys),
            "events_and_counts": _final_counter(
                f"{row['library']}/{clean(row.get('event_id')) or 'NA'}"
                for row in linked),
            "event_class_counts": _final_counter(
                event.get("event_class") for event in event_rows),
            "event_confidence_counts": _final_counter(
                event.get("event_confidence") for event in event_rows),
            "downstream_exclusion_reason_counts": _final_counter(
                value for row in linked
                for value in _final_multi_values(
                    row.get("downstream_exclusion_reason"))),
            "review_reason_counts": _final_counter(
                value for row in linked
                for value in _final_multi_values(row.get("review_reasons"))),
            "metadata_event_status_counts": _final_counter(
                row.get("metadata_event_status") for row in linked),
            "library_exchange_status_counts": _final_counter(
                value for row in linked
                for value in _final_multi_values(
                    row.get("library_exchange_status"))),
            "ploidy_evidence_status_counts": _final_counter(
                row.get("ploidy_evidence_status") for row in linked),
            "mitochondrial_evidence_status_counts": _final_counter(
                row.get("mitochondrial_evidence_status") for row in linked),
        })
    out.sort(key=lambda row: (
        -row["n_cells"],
        natural_key(row["comparison_current_assignment"]),
        natural_key(row["production_assignment"]),
    ))
    return out


def _final_write_transition_plot(path, transition_rows, subset_size):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    displayed = transition_rows[:30]
    labels = [
        f"{row['comparison_current_assignment']} -> "
        f"{row['production_assignment']}"
        for row in displayed
    ]
    counts = [int(row["n_cells"]) for row in displayed]
    height = max(4.5, 0.34 * max(1, len(displayed)) + 2.2)
    figure, axis = plt.subplots(figsize=(14, height))
    if displayed:
        positions = list(range(len(displayed)))
        axis.barh(positions, counts, color="#356A9A")
        axis.set_yticks(positions)
        axis.set_yticklabels(labels)
        axis.invert_yaxis()
        axis.set_xlabel("Held cells")
        axis.grid(axis="x", alpha=0.25)
        for position, count in zip(positions, counts):
            axis.text(count, position, f" {count:,}", va="center", fontsize=8)
    else:
        axis.text(
            0.5, 0.5, "No matching transitions", ha="center", va="center",
            transform=axis.transAxes)
        axis.set_axis_off()
    figure.suptitle(
        "Joint-supported held current-to-proposed identity transitions",
        fontsize=13, fontweight="bold", y=0.99)
    figure.text(
        0.5, 0.93,
        f"{subset_size:,} cells; displaying {len(displayed)} of "
        f"{len(transition_rows)} exact transitions",
        ha="center", va="top", fontsize=9)
    figure.tight_layout(rect=(0, 0, 1, 0.87))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(str(path) + ".tmp")
    figure.savefig(temporary, format="png", dpi=180, bbox_inches="tight")
    plt.close(figure)
    os.replace(temporary, path)


FINAL_UID_SOURCE_FIELDS = tuple(
    prefix + suffix
    for prefix in ("current", "proposed")
    for suffix in ("_uid", "_uid_candidates", "_uid_candidate_count", "_uid_resolution_status")
)


def _final_apply_uid_metadata(row, preliminary=None, local_meta=None):
    """Restore UID metadata for the exported identity without changing its call."""
    if preliminary:
        source_identities = {
            "current": clean(preliminary.get("current_refined_assignment"))
                       or clean(preliminary.get("original_demux_assignment")),
            "proposed": clean(preliminary.get("proposed_donor_genotype")),
        }
        for prefix, source in source_identities.items():
            endpoint = canonical_genotype(row.get("comparison_current_assignment" if prefix == "current" else "nominated_proposal"))
            if (endpoint and endpoint == canonical_genotype(source)
                    and not clean(row.get(prefix + "_uid_resolution_status"))
                    and clean(preliminary.get(prefix + "_uid_resolution_status"))):
                for field in FINAL_UID_SOURCE_FIELDS:
                    if field.startswith(prefix + "_"):
                        row[field] = preliminary.get(field, "NA")

    final = canonical_genotype(row.get("final_assignment", ""))
    metadata_prefix = ("current" if final and final == canonical_genotype(row.get("comparison_current_assignment")) else
                       "proposed" if final and final == canonical_genotype(row.get("nominated_proposal")) else "")
    local_line = (local_meta or {}).get(final, {}) if final in clean(row.get("capture_expected_genotypes")).split("|") else {}
    if local_meta is not None:
        row["capture_line_uid_candidates"] = clean(local_line.get("uid_candidates")) or "NA"
    physical = clean(row.get("reconciled_droplet_state"))
    donor_only = release_masks_single_uid(row)
    if physical != "SINGLE_CELL" or donor_only:
        row["uid_or_uid_set"] = "NA"
        row["uid_candidate_count"] = 0
        row["uid_resolution_status"] = ("HISTORICAL_DONOR_RULED_OUT" if row.get("downstream_release_status") == RULED_OUT_DONOR_RELEASE
                                        else "TECHNICAL_MULTIPLET_NO_SINGLE_UID" if physical == "TECHNICAL_MULTIPLET"
                                        else "UNRESOLVED_BIOLOGICAL_PLOIDY" if donor_only and physical == "SINGLE_CELL"
                                        else "UNRESOLVED_CELLULAR_ORIGIN")
        return row
    if metadata_prefix and clean(row.get(metadata_prefix + "_uid_resolution_status")):
        row["uid_or_uid_set"] = (clean(row.get(metadata_prefix + "_uid")) or
                                clean(row.get(metadata_prefix + "_uid_candidates")) or "NA")
        row["uid_candidate_count"] = row.get(metadata_prefix + "_uid_candidate_count", "NA")
        row["uid_resolution_status"] = row[metadata_prefix + "_uid_resolution_status"]
    elif local_line:
        row["uid_or_uid_set"] = clean(local_line.get("uid_candidates")) or "NA"
        row["uid_candidate_count"] = local_line.get("uid_candidate_count", 0)
        row["uid_resolution_status"] = local_line.get("uid_resolution_status", "NO_LIBRARY_METADATA_MATCH")
    elif (local_meta is None and clean(row.get("capture_line_uid_candidates"))
          and row.get("capture_line_uid_candidates") == row.get("uid_or_uid_set")):
        # A subsequent assessment joins the immutable exported endpoint without the roster.
        pass
    elif canonical_genotype(row.get("preliminary_reconciled_assignment", "")) != final:
        row["uid_or_uid_set"] = "NA"
        row["uid_candidate_count"] = 0
        row["uid_resolution_status"] = "UNRESOLVED_FINAL_IDENTITY_METADATA"
    return row


def _release_population_context(decisions_root):
    """Read the exact-identity events and thresholds from the validated decisions."""
    root = Path(decisions_root)
    manifest = json.loads((root / "reconciliation_manifest.json").read_text())
    from identity_reconciliation_common import DEFAULT_IDENTITY_POLICY, DEFAULT_IDENTITY_POLICY_SHA256
    policy = _replay_policy() if _saved_replay() else manifest.get("decision_thresholds") or {}
    if not policy and manifest.get("policy_sha256") == DEFAULT_IDENTITY_POLICY_SHA256:
        policy = DEFAULT_IDENTITY_POLICY
    thresholds = [(policy.get(name) if _saved_replay() else manifest.get(name, policy.get(name)))
                  for name in ("event_min_cells", "unexpected_line_autoapply_min_cells")]
    if any(value is None for value in thresholds):
        raise ValueError(f"Validated decision manifest lacks the unexpected-identity population thresholds: {root}")
    minimum, autoapply = map(int, thresholds)
    if minimum < 1 or autoapply < minimum:
        raise ValueError(f"Invalid unexpected-identity population thresholds: {minimum}, {autoapply}")
    counts = {}
    event_file = root / "all_libraries.identity_events.tsv"
    if _saved_replay() and not event_file.is_file():
        return counts, minimum, autoapply
    with event_file.open(newline="") as stream:
        records = csv.DictReader(stream, delimiter="\t")
        required = {"event_scope", "library", "unexpected_component", "n_implicated_cells"}
        if not required.issubset(records.fieldnames or ()):
            raise ValueError(f"Exact-identity population columns missing in {event_file}")
        for record in records:
            if record["event_scope"] != "EXACT_IDENTITY":
                continue
            key = _final_library(record["library"]), canonical_genotype(record["unexpected_component"])
            count = int(record["n_implicated_cells"])
            if not all(key) or key in counts or count < 1:
                raise ValueError(f"Invalid or duplicate exact-identity event {key} in {event_file}")
            counts[key] = count
    return counts, minimum, autoapply


def _population_preliminary_member(source, evidence_mode):
    """Reconstruct one robust member under the preliminary exact-event rule."""
    if "_preliminary_population_member" in source:
        return source["_preliminary_population_member"]
    if (source.get("proposed_library_expected_status") == "EXPECTED"
            or source.get("proposed_biological_admissibility") not in {
                "SINGLET_IDENTITY_CANDIDATE", "BIOLOGICAL_SINGLE_CELL_ALLOWED"}):
        return ""
    current, proposal = _release_comparison(source)
    evidence = derive_assay_adjudication(source, evidence_mode)
    if evidence["supported_assignment"] != "PROPOSAL":
        return ""
    if (source.get("capture_ploidy_context") == "DIPLOID_ONLY"
            and measured_doublet_proposal(current, proposal, source.get("occupancy_resolution_status"),
                                         source.get("proposed_physical_state"), evidence)):
        return ""
    return proposal


def _population_final_member(row, evidence_mode):
    """Count the nominated biological endpoint once, using the cell's evidence before the mass gate."""
    current, proposal = _release_comparison(row)
    if clean(row.get("measured_endpoint_genotype")):
        # Only the biological nominee that actually won can add a member to
        # a new unexpected line. Each barcode is visited once before gating.
        if _review_dispositions(row)[0] in {"PENDING", "LEAVE_UNRESOLVED", "KEEP_CURRENT", "ACCEPT_PROPOSAL"}:
            return ""
        winner = canonical_genotype(row["measured_endpoint_genotype"])
        if direct_release_endpoint(row) != "MEASURED":
            return ""
        expected = {canonical_genotype(g) for g in clean(row.get("capture_expected_genotypes")).split("|")}
        if winner in expected or (len(donor_components(winner)) == 1
                                  and any(winner in donor_components(g) for g in expected)):
            return ""
        return winner
    if not proposal or set(donor_components(current)) == set(donor_components(proposal)):
        return ""
    # The nomination and its biological admissibility are updated together when
    # replay changes the endpoint. Technical or unmade mixtures cannot establish a line.
    relation = clean(row.get("known_line_relationship")).split("|")
    if not ({"GLOBAL_REAL_DONOR_LIBRARY_UNEXPECTED", "GLOBAL_REAL_LINE_LIBRARY_UNEXPECTED"} & set(relation)):
        return ""
    # A technical co-capture is excluded under the same measured rule used
    # at release. Tentative occupancy in a tetraploid lane is only a warning.
    occupancy = clean(row.get("occupancy_resolution_status")) or clean(row.get("occupancy_evidence_status"))
    if (row.get("capture_ploidy_context") == "DIPLOID_ONLY" and
            measured_doublet_proposal(current, proposal, occupancy, row.get("proposed_physical_state"),
                                      derive_assay_adjudication(row, evidence_mode))):
        return ""
    cell_review, event_review = _review_dispositions(row)
    if (cell_review in {"KEEP_CURRENT", "LEAVE_UNRESOLVED"}
            or cell_review == "ACCEPT_PROPOSAL" and event_review in {"KEEP_CURRENT", "LEAVE_UNRESOLVED"}):
        return ""
    if DEMUX_BASELINE_RETENTION in clean(row.get("direct_comparison_warning")).split("|"):
        return ""
    reasons = _reason_tokens(row.get("preliminary_decision_reason_codes")) | _reason_tokens(row.get("decision_reason_codes"))
    if reasons & {"SPECIES_CONTRADICTS_ALTERNATIVE", "MITOCHONDRIAL_SINGLET_CONFLICT",
                  "UNMADE_DONOR_PAIR_NOT_BIOLOGICAL_SINGLE_CELL", "MULTI_DONOR_SIGNAL_REQUIRES_TECHNICAL_MULTIPLET_MODEL",
                  "CANDIDATE_BIOLOGICAL_ADMISSIBILITY_UNAVAILABLE_OR_INVALID"}:
        return ""
    if ("PROPOSAL=CONTRADICTS" in clean(row.get("species_evidence_status")).split(";")
            and row.get("rna_identity_evidence_state") not in {"INSUFFICIENT", "MISSING", "NOT_REQUESTED"}):
        return ""
    reason, _ = _three_state_review_reason(row, evidence_mode)
    return "" if reason else proposal


def _library_population_context(context, library, prior_members, final_rows, evidence_mode):
    """Recount support once per barcode after replacing the preliminary evidence.

    The historical event counts are not added to the new counts. A barcode
    supported in both observations is one vote. A superseded or disqualified
    observation ceases to support its former nominee.
    """
    signed, minimum, autoapply = context
    initial_counts = Counter(g for g in prior_members.values() if g)
    expected = {g: n for (lib, g), n in signed.items() if lib == library}
    if initial_counts != expected:
        differences = sum(initial_counts[g] != expected.get(g, 0) for g in initial_counts.keys() | expected.keys())
        print(f"WARNING: {library}: {differences} historical exact-event counts differ from the "
              "reconstructable preliminary evidence. Counting individually supported barcodes from "
              "the complete library.", file=sys.stderr, flush=True)
    final_counts = Counter()
    seen = set()
    for row in final_rows:
        bc = clean(row.get("barcode"))
        if row.get("library") != library or not bc or bc in seen or bc not in prior_members:
            raise ValueError(f"Invalid final population evidence key: {library}/{bc}")
        seen.add(bc)
        # On a second replay the last gate's incumbent may differ from the
        # authenticated current input. Test this publication's contrast.
        row["incumbent_population_genotype"] = retention_incumbent(row)[0] or "NA"
        member = _population_final_member(row, evidence_mode)
        if member:
            final_counts[library, member] += 1
    if len(seen) != len(prior_members):
        raise ValueError(f"{library}: incomplete cell set for exact population support")
    return final_counts, minimum, autoapply


def _bind_population_evidence(row, context):
    counts, minimum, autoapply = context
    library = row["library"]
    current, proposal = _release_comparison(row)
    incumbent = retention_incumbent(row)[0]
    measured = canonical_genotype(row.get("measured_endpoint_genotype"))
    for label, genotype in (("current", current), ("proposal", proposal), ("incumbent", incumbent),
                            ("measured", measured)):
        row[label + "_population_genotype"] = genotype or "NA"
        row[label + "_population_support_cells"] = counts.get((library, genotype), 0)
    row["unexpected_line_event_min_cells"] = minimum
    row["unexpected_line_autoapply_min_cells"] = autoapply
    return row


def _attach_assessment_evidence(row, evidence):
    """Pin the signed incumbent before replacing the direct evidence."""
    evidence = evidence or {}
    if evidence and not clean(row.get("predecessor_final_assignment")) and clean(row.get("final_assignment")):
        row.update(zip(RETENTION_FIELDS, published_retention_incumbent(row)))
        for field in PREDECESSOR_RELEASE_FIELDS:
            row["predecessor_" + field] = row.get(field, "NA")
    row.update({field: evidence.get(field, "NA") for field in DIRECT_FIELDS})
    return row


def _final_apply_assessed_state(row, evidence_mode, evidence, *, uid_metadata=None, local_meta=None,
                                unknown_actions=None, culture_lookup=None):
    _attach_assessment_evidence(row, evidence)
    return _final_apply_three_state(row, evidence_mode, unknown_actions,
                                    uid_metadata=uid_metadata, local_meta=local_meta, culture_lookup=culture_lookup)


def _final_apply_three_state(row, evidence_mode, unknown_actions=None, uid_metadata=None, local_meta=None,
                             culture_lookup=None):
    """Apply the primary decision before translating any legacy aliases."""
    action = (
        clean(row.get("preliminary_reconciliation_action"))
        or clean(row.get("reconciliation_final_action"))).upper()
    if reconciliation_action_class(action) == "UNKNOWN" and unknown_actions is not None:
        unknown_actions[action or "MISSING"] += 1
    previous_assessment_final = canonical_genotype(row.get("assessment_final_assignment"))
    assessment_limitations = ""
    has_assessment_provenance = "identity_limitations_before_assessment" in row
    if has_assessment_provenance:
        prior = clean(row.get("identity_limitations_before_assessment"))
        combined = clean(row.get("identity_limitations"))
        # Assessment appends its reasons to the complete decision text. An
        # individual reason can itself contain a semicolon.
        if not prior or prior == "NONE":
            assessment_limitations = combined
        elif combined.startswith(prior + "; "):
            assessment_limitations = combined[len(prior) + 2:]
    row.update(derive_three_state_assignment(row, evidence_mode, culture_lookup=culture_lookup))
    if "current_physical_state" in row or "proposed_physical_state" in row:
        from identity_reconciliation_common import released_physical_state, release_endpoint
        row["reconciled_droplet_state"] = released_physical_state(row, row["final_assignment"], evidence_mode)
        endpoint = release_endpoint(row, row["final_assignment"])
        row["final_occupancy_status"] = (row.get("current_occupancy_status") if endpoint == "CURRENT"
                else row.get("occupancy_evidence_status") if endpoint == "PROPOSAL" else None) or "UNKNOWN"
    endpoint_changed = bool(previous_assessment_final and
                            previous_assessment_final != canonical_genotype(row["final_assignment"]))
    if endpoint_changed:
        from identity_release_receipts import unavailable_replayed_assessment
        row.update(unavailable_replayed_assessment(row["final_assignment"]))
    status = row["assignment_status"]
    row["legacy_review_reasons"] = (
        clean(row.get("legacy_review_reasons"))
        or clean(row.get("review_reasons")) or "NONE")
    row["review_reasons"] = (
        row["review_reason"] if status == ASSIGNMENT_STATUS_REVIEW else
        (clean(row.get("review_reason")) or row["downstream_exclusion_reason"])
        if row["review_required"] == "TRUE" else "NONE")
    row["production_assignment_source"] = "THREE_STATE_FINAL_ASSIGNMENT"
    # The shared adjudicator owns application and release states. Translating
    # the display vocabulary must not erase pending changes or exclusions.
    row["interpreted_identity"] = row["recommended_assignment"]
    row["scientific_recommendation"] = (
        "UNRESOLVED" if status == ASSIGNMENT_STATUS_REVIEW else
        "USE_MEASURED_WINNER" if clean(row.get("measured_endpoint_genotype"))
        and set(donor_components(row.get("recommended_assignment"))) == set(donor_components(row["measured_endpoint_genotype"])) else
        "USE_PROPOSAL" if row["recommended_assignment"] != row["current_assignment"]
        and canonical_genotype(row["recommended_assignment"]) else "USE_CURRENT")
    if confirmed_doublet_proposal(row, evidence_mode):
        row["interpreted_identity"] = row.get("technical_state")
        row["scientific_recommendation"] = "EXCLUDE_TECHNICAL_MULTIPLET"
    row["identity_disposition"] = (
        "unresolved" if status == ASSIGNMENT_STATUS_REVIEW else
        "corrected" if status == ASSIGNMENT_STATUS_APPLIED else "retained")
    row["original_assignment"] = row.get("demux_original_assignment") or row["current_assignment"]
    row["change_applied"] = "TRUE" if status == ASSIGNMENT_STATUS_APPLIED else "FALSE"
    row["downstream_eligibility"] = row["downstream_release_status"]
    # UID metadata follows the actually exported identity, never a held
    # preliminary proposal. Old checkpoints without a matching join remain
    # explicitly unresolved rather than borrowing another identity's UID.
    _final_apply_uid_metadata(row, uid_metadata, local_meta)
    limitations = [row.get("identity_evidence_limitations", "NONE")]
    if status == ASSIGNMENT_STATUS_REVIEW:
        limitations.append(row["review_reason"])
    if row["downstream_release_status"].startswith("EXCLUDED"):
        limitations.append("Excluded from downstream analysis: " + row["downstream_exclusion_reason"])
    if row.get("reconciled_droplet_state") == "CELLULAR_ORIGIN_UNRESOLVED":
        limitations.append("Cellular occupancy remains unresolved")
    uid = clean(row.get("uid_resolution_status")).upper()
    if any(token in uid for token in ("AMBIG", "MULTIPLE", "UNRESOLVED", "MISSING")):
        limitations.append("Sample UID remains ambiguous or unavailable")
    decision_limitations = "; ".join(dict.fromkeys(
        value for value in limitations if value and value != "NONE")) or "NONE"
    if has_assessment_provenance:
        row["identity_limitations_before_assessment"] = decision_limitations
    # Replay can update decision reasons without rescoring a still-identical
    # final endpoint. Preserve only independently recorded assessment additions;
    # obsolete decision reasons and assessments of a changed endpoint do not survive.
    if endpoint_changed:
        assessment_limitations = row["assessment_reason"]
    row["identity_limitations"] = "; ".join(dict.fromkeys(
        value for value in (decision_limitations, assessment_limitations) if value and value != "NONE")) or "NONE"
    row["recommendation_basis"] = "THREE_STATE_ASSIGNMENT_CONTRACT"
    review_scope = clean(row.get("review_record_scope")).upper()
    if review_scope not in {"CELL", "EVENT"}:
        row["review_disposition"] = (
            "PENDING" if status == ASSIGNMENT_STATUS_REVIEW else "NONE")
    legacy_diploid_nn = row.get("diploid_support_basis") == "QC_PASS_HIGH_DIPLOID_NN"
    align_final_origin(row)
    if legacy_diploid_nn:
        from identity_reconciliation_common import DIRECT_DIPLOID_ORIGIN_BASES, direct_diploid_origin
        if row["biological_ploidy_basis"] in DIRECT_DIPLOID_ORIGIN_BASES:
            row.update(direct_diploid_origin(row))
    row["final_schema_version"] = FINAL_SCHEMA_VERSION
    return row


def _final_status_summary_rows(counts, libraries):
    rows = []
    for library in ["ALL"] + list(libraries):
        total = sum(counts[library].values())
        for status in ASSIGNMENT_STATUSES:
            n_cells = counts[library][status]
            rows.append({
                "library": library,
                "assignment_status": status,
                "n_cells": n_cells,
                "percentage": 100.0 * n_cells / total if total else 0.0,
            })
    return rows


def _final_exact_transition_rows(counter, target_field):
    rows = []
    for (library, current, target), n_cells in counter.items():
        row = {
            "library": library,
            "current_assignment": current,
            target_field: target,
            "n_cells": n_cells,
        }
        if target_field == "proposed_assignment":
            row["assignment_change"] = f"{current} -> {target}"
        rows.append(row)
    rows.sort(key=lambda row: (
        0 if row["library"] == "ALL" else 1,
        natural_key(row["library"]), -row["n_cells"],
        natural_key(row["current_assignment"]),
        natural_key(row[target_field]),
    ))
    return rows


def _final_write_assignment_status_plot(path, status_rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    all_rows = {row["assignment_status"]: row for row in status_rows
                if row["library"] == "ALL"}
    counts = [int(all_rows.get(status, {}).get("n_cells", 0))
              for status in ASSIGNMENT_STATUSES]
    percentages = [float(all_rows.get(status, {}).get("percentage", 0.0))
                   for status in ASSIGNMENT_STATUSES]
    colors = ["#4C956C", "#2C7FB8", "#D98E32"]
    figure, axis = plt.subplots(figsize=(10, 6))
    positions = list(range(len(ASSIGNMENT_STATUSES)))
    axis.bar(positions, counts, color=colors)
    axis.set_xticks(positions)
    axis.set_xticklabels(ASSIGNMENT_STATUSES)
    axis.set_ylabel("Cells")
    axis.set_title("Identity assignment status")
    axis.grid(axis="y", alpha=0.25)
    for position, count, percentage in zip(positions, counts, percentages):
        axis.text(position, count, f"{count:,}\n{percentage:.2f}%",
                  ha="center", va="bottom")
    figure.tight_layout()
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(str(path) + ".tmp")
    figure.savefig(temporary, format="png", dpi=180, bbox_inches="tight")
    plt.close(figure); os.replace(temporary, path)


def _final_write_line_changes_plot(path, applied_rows, review_rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Keep applied changes visible even when held proposals greatly outnumber
    # them. Each panel has its own top-30 list and explicitly states its action.
    panels = []
    for title, rows, target, color, empty in (
            ("Applied identity changes (CHANGE_APPLIED)", applied_rows,
             "final_assignment", "#2C7FB8", "No applied changes"),
            ("Held proposals — not applied (REVIEW_NEEDED)", review_rows,
             "proposed_assignment", "#D98E32", "No held proposals")):
        transitions = sorted(
            (row for row in rows if row["library"] == "ALL"),
            key=lambda row: (-int(row["n_cells"]),
                             row["current_assignment"], row[target]))
        panels.append((title, transitions[:30], len(transitions),
                       target, color, empty))
    heights = [max(2.8, 0.38 * len(rows) + 1.7)
               for _, rows, _, _, _, _ in panels]
    figure, axes = plt.subplots(
        2, 1, figsize=(14, sum(heights) + 0.8),
        gridspec_kw={"height_ratios": heights})
    for axis, (title, rows, total, target, color, empty) in zip(axes, panels):
        axis.set_title(f"{title}: displaying {len(rows)} of {total} transitions",
                       fontsize=11, fontweight="bold", pad=12)
        if rows:
            positions = list(range(len(rows)))
            counts = [int(row["n_cells"]) for row in rows]
            axis.barh(positions, counts, color=color)
            axis.set_yticks(positions)
            axis.set_yticklabels([
                f"{row['current_assignment']} -> {row[target]}" for row in rows])
            axis.invert_yaxis()
            axis.set_xlabel("Cells")
            axis.grid(axis="x", alpha=0.25)
            for position, count in zip(positions, counts):
                axis.text(count, position, f" {count:,}",
                          va="center", fontsize=8)
        else:
            axis.text(0.5, 0.5, empty, ha="center", va="center",
                      transform=axis.transAxes)
            axis.set_axis_off()
    figure.suptitle("Applied identity changes and held proposals",
                    fontsize=13, fontweight="bold", y=0.995)
    figure.tight_layout(rect=(0, 0, 1, 0.97), h_pad=2.0)
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(str(path) + ".tmp")
    figure.savefig(temporary, format="png", dpi=180, bbox_inches="tight")
    plt.close(figure); os.replace(temporary, path)


def _final_tsv_writer(stack, path, fields):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(str(path) + ".tmp")
    handle = stack.enter_context(
        gzip.open(temporary, "wt", compresslevel=1, newline="") if str(path).endswith(".gz")
        else open(temporary, "w", encoding="utf-8", newline=""))
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(fields)
    return writer, temporary, path


def _final_assignment_line(barcode, genotype, score):
    assignment_type = "D" if genotype.startswith("M{") or len(donor_components(genotype)) >= 2 else "S"
    return "\t".join(map(format_value, (barcode, genotype, assignment_type, score))) + "\n"


def _final_write_three_state_products(
        rows, ledger_fields, output_root, assignments_root, libraries,
        demux_by_library, render_plots=True):
    """Write all primary products and assignments in one streaming pass."""
    output_root = Path(output_root)
    assignments_root = Path(assignments_root)
    status_counts = defaultdict(Counter)
    applied_counts = Counter()
    review_counts = Counter()
    joint_review_counts = Counter()
    joint_review_ploidy_not_applicable = Counter()
    primary_review_reason_counts = defaultdict(Counter)
    review_required_counts = Counter()
    preliminary_to_final_changes = Counter()
    seen = {library: set() for library in libraries}
    unknown_actions = Counter()
    replacements = []

    with ExitStack() as stack:
        primary, tmp, path = _final_tsv_writer(
            stack, output_root / "identity_assignments.tsv.gz",
            FINAL_PRIMARY_ASSIGNMENT_FIELDS)
        replacements.append((tmp, path))
        review, tmp, path = _final_tsv_writer(
            stack, output_root / "identity_review_needed.tsv.gz",
            FINAL_REVIEW_NEEDED_FIELDS)
        replacements.append((tmp, path))
        review_queue, tmp, path = _final_tsv_writer(
            stack,
            output_root / "identity_reconciliation_review_queue.tsv.gz",
            ledger_fields)
        replacements.append((tmp, path))
        legacy, tmp, path = _final_tsv_writer(
            stack,
            output_root / "identity_reconciliation_downstream_safe_cells.tsv.gz",
            FINAL_DOWNSTREAM_SAFE_FIELDS)
        replacements.append((tmp, path))
        held, tmp, path = _final_tsv_writer(
            stack,
            output_root / "identity_reconciliation_held_changed_audit.tsv.gz",
            ledger_fields)
        replacements.append((tmp, path))
        assignment_handles = {}
        eligible_handles, single_handles = {}, {}
        eligible_cells, single_cells = {}, {}
        eligible_cell_fields = list(dict.fromkeys(list(ledger_fields) + ["library_id", "reconciled_donor_genotype", "reconciled_droplet_state", "reconciled_uid", "uid_candidate_count", "uid_resolution_status"]))
        for library in libraries:
            path = assignments_root / f"{library}.reconciled.assignments"
            temporary = Path(str(path) + ".tmp")
            assignment_handles[library] = stack.enter_context(
                open(temporary, "w", encoding="utf-8", newline=""))
            replacements.append((temporary, path))
            for suffix, assignments, cells in (
                    ("downstream_eligible", eligible_handles, eligible_cells),
                    ("confirmed_single_cell", single_handles, single_cells)):
                target = assignments_root / f"{library}.{suffix}.assignments"
                temp = Path(str(target) + ".tmp")
                assignments[library] = stack.enter_context(open(temp, "w", encoding="utf-8", newline=""))
                replacements.append((temp, target))
                cells[library], temp, target = _final_tsv_writer(stack,
                    assignments_root / f"{library}.{suffix}_cells.tsv.gz", eligible_cell_fields)
                replacements.append((temp, target))

        n_rows = 0
        for row in rows:
            n_rows += 1
            library = _final_library(row.get("library"))
            barcode = clean(row.get("barcode"))
            if library not in seen or not barcode:
                raise ValueError(
                    "three-state ledger has an unselected library or blank "
                    f"barcode: {library}/{barcode or 'NA'}")
            if barcode in seen[library]:
                raise ValueError(
                    f"three-state ledger has duplicate key: {library}/{barcode}")
            seen[library].add(barcode)
            if reconciliation_action_class(
                    row.get("preliminary_reconciliation_action")) == "UNKNOWN":
                unknown_actions[
                    clean(row.get("preliminary_reconciliation_action")).upper()
                    or "MISSING"] += 1

            status = clean(row.get("assignment_status")).upper()
            if status not in ASSIGNMENT_STATUSES:
                raise ValueError(
                    f"invalid assignment status: {library}/{barcode}/{status}")
            current = canonical_genotype(row.get("current_assignment", ""))
            proposal = canonical_genotype(row.get("proposed_assignment", ""))
            final = canonical_genotype(row.get("final_assignment", ""))
            if not current or not final:
                if not (status == ASSIGNMENT_STATUS_REVIEW and
                        clean(row.get("downstream_release_status")) == "EXCLUDED_NO_PRODUCTION_ASSIGNMENT"):
                    raise ValueError(f"missing current/final assignment without explicit exclusion: {library}/{barcode}")
                # Keep the barcode even when no valid biological call exists.
                # Such cells never enter the downstream-eligible export.
                current = current or "NA"
                final = final or "NA"

            primary.writerow([format_value(row.get(field)) for field in FINAL_PRIMARY_ASSIGNMENT_FIELDS])
            legacy.writerow([format_value(row.get(field)) for field in FINAL_DOWNSTREAM_SAFE_FIELDS])
            in_review_queue = row.get("review_required") == "TRUE"
            if in_review_queue or status == ASSIGNMENT_STATUS_REVIEW:
                ledger_values = [format_value(row.get(field)) for field in ledger_fields]
                if in_review_queue:
                    review_queue.writerow(ledger_values)
                    review.writerow([format_value(row.get(field)) for field in FINAL_REVIEW_NEEDED_FIELDS])
                    reason = clean(row.get("review_reasons")) or clean(row.get("review_reason")) or "Unspecified review"
                    for scope in (library, "ALL"):
                        review_required_counts[scope] += 1
                        primary_review_reason_counts[scope][reason] += 1
                if status == ASSIGNMENT_STATUS_REVIEW:
                    held.writerow(ledger_values)
            status_counts[library][status] += 1
            status_counts["ALL"][status] += 1
            preliminary = canonical_genotype(
                row.get("preliminary_reconciled_assignment", ""))
            if preliminary and preliminary != final:
                preliminary_to_final_changes[library] += 1
                preliminary_to_final_changes["ALL"] += 1
            if status == ASSIGNMENT_STATUS_APPLIED:
                applied_counts[(library, current, final)] += 1
                applied_counts[("ALL", current, final)] += 1
            elif status == ASSIGNMENT_STATUS_REVIEW:
                review_counts[(library, current, proposal)] += 1
                review_counts[("ALL", current, proposal)] += 1
                if _final_joint_supported_held(row):
                    joint_review_counts[(library, current, proposal)] += 1
                    joint_review_counts[("ALL", current, proposal)] += 1
                    if (clean(row.get("ploidy_evidence_status")).upper()
                            == "NOT_APPLICABLE"):
                        joint_review_ploidy_not_applicable[library] += 1
                        joint_review_ploidy_not_applicable["ALL"] += 1

            demux = demux_by_library[library]
            if barcode not in demux:
                raise ValueError(
                    f"three-state barcode is absent from demux: {library}/{barcode}")
            score = clean(demux[barcode].get("score")) or "NA"
            assignment_line = _final_assignment_line(barcode, final, score)
            assignment_handles[library].write(assignment_line)
            if clean(row.get("downstream_release_status")) == "READY":
                donor = canonical_genotype(row.get("released_donor_identity", ""))
                capture_donor_release = row.get("final_schema_version") in CAPTURE_DONOR_RELEASE_SCHEMAS
                if not donor and not capture_donor_release:
                    donor = final  # Historical, already-published READY row
                if not donor:
                    raise ValueError(f"READY cell has no released donor: {library}/{barcode}")
                released_line = _final_assignment_line(barcode, donor, score)
                eligible_handles[library].write(released_line)
                released = dict(row)
                released.update(library_id=library, reconciled_donor_genotype=donor,
                    reconciled_droplet_state=row.get("reconciled_droplet_state", "UNKNOWN"),
                    reconciled_uid=row.get("uid_or_uid_set", "NA"))
                eligible_cells[library].writerow([format_value(released.get(field))
                                                  for field in eligible_cell_fields])
                if (released["reconciled_droplet_state"] == "SINGLE_CELL"
                        and (not capture_donor_release
                             or row.get("donor_release_basis") == "SUPPORTED_ENDPOINT")):
                    single_handles[library].write(released_line)
                    single_cells[library].writerow([format_value(released.get(field))
                                                    for field in eligible_cell_fields])

        if not n_rows:
            raise ValueError("three-state final-cell ledger is empty")
        for library in libraries:
            expected = set(demux_by_library[library])
            if seen[library] != expected:
                raise ValueError(
                    f"three-state/demux barcode mismatch for {library}: "
                    f"ledger={len(seen[library])} demux={len(expected)}")

    for temporary, path in replacements:
        os.replace(temporary, path)

    status_rows = _final_status_summary_rows(status_counts, libraries)
    applied_rows = _final_exact_transition_rows(
        applied_counts, "final_assignment")
    review_rows = _final_exact_transition_rows(
        review_counts, "proposed_assignment")
    write_tsv(
        str(output_root / "identity_assignment_status_summary.tsv"),
        status_rows, FINAL_STATUS_SUMMARY_FIELDS)
    write_tsv(
        str(output_root / "identity_applied_changes.tsv"),
        applied_rows, FINAL_APPLIED_CHANGE_FIELDS)
    write_tsv(
        str(output_root / "identity_review_transition_summary.tsv"),
        review_rows, FINAL_REVIEW_TRANSITION_FIELDS)

    def legacy_transition_rows(counter):
        total = sum(
            count for (library, _, _), count in counter.items()
            if library == "ALL")
        legacy_rows = []
        for (library, current, proposal), count in counter.items():
            if library != "ALL":
                continue
            library_counts = {
                lib: counter[(lib, current, proposal)] for lib in libraries
                if counter[(lib, current, proposal)]
            }
            legacy_rows.append({
                "comparison_current_assignment": current,
                "production_assignment": proposal,
                "n_cells": count,
                "fraction_of_subset": count / total if total else 0.0,
                "n_libraries": len(library_counts),
                "libraries_and_counts": ";".join(
                    f"{lib}:{library_counts[lib]}"
                    for lib in sorted(library_counts, key=natural_key)) or "NONE",
                "n_events": 0,
                "events_and_counts": "NONE",
                "event_class_counts": "NONE",
                "event_confidence_counts": "NONE",
                "downstream_exclusion_reason_counts": "NONE",
                "review_reason_counts": "NONE",
                "metadata_event_status_counts": "NONE",
                "library_exchange_status_counts": "NONE",
                "ploidy_evidence_status_counts": "NONE",
                "mitochondrial_evidence_status_counts": "NONE",
            })
        legacy_rows.sort(key=lambda row: (
            -row["n_cells"],
            natural_key(row["comparison_current_assignment"]),
            natural_key(row["production_assignment"])))
        return legacy_rows, total

    held_legacy, held_total = legacy_transition_rows(review_counts)
    joint_legacy, joint_total = legacy_transition_rows(joint_review_counts)
    write_tsv(
        str(output_root /
            "identity_reconciliation_held_changed_transition_summary.tsv"),
        held_legacy, FINAL_TRANSITION_FIELDS)
    write_tsv(
        str(output_root /
            "identity_reconciliation_joint_supported_held_transitions.tsv"),
        joint_legacy, FINAL_TRANSITION_FIELDS)
    if render_plots:
        try:
            _final_write_transition_plot(
                _final_figure_root(output_root) /
                "identity_reconciliation_joint_supported_held_transitions.png",
                joint_legacy, joint_total)
            _final_write_assignment_status_plot(
                _final_figure_root(output_root) / "identity_assignment_status.png",
                status_rows)
            _final_write_line_changes_plot(
                _final_figure_root(output_root) / "identity_line_changes.png",
                applied_rows, review_rows)
        except Exception as exc:
            print(f"WARNING: final tables were published, but optional figures failed: {exc}", file=sys.stderr)
    return {
        "n_rows": n_rows,
        "status_counts": status_counts,
        "applied_counts": applied_counts,
        "review_counts": review_counts,
        "joint_review_counts": joint_review_counts,
        "joint_review_ploidy_not_applicable":
            joint_review_ploidy_not_applicable,
        "primary_review_reason_counts": primary_review_reason_counts,
        "review_required_counts": review_required_counts,
        "preliminary_to_final_changes": preliminary_to_final_changes,
        "unknown_actions": unknown_actions,
    }


def _final_preserve_prewrite_manifest(output_root, assignments_root, libraries):
    manifest = output_root / "identity_reconciliation_pre_repair_manifest.tsv"
    if manifest.exists():
        return
    names = [
        "identity_reconciliation_final_cells.tsv.gz",
        "identity_assignments.tsv.gz",
        "identity_assignment_status_summary.tsv",
        "identity_applied_changes.tsv",
        "identity_review_needed.tsv.gz",
        "identity_review_transition_summary.tsv",
        "identity_reconciliation_candidate_audit.tsv.gz",
        "identity_reconciliation_final_events.tsv",
        "identity_reconciliation_review_queue.tsv.gz",
        "identity_reconciliation_run_summary.tsv",
        "identity_reconciliation_downstream_safe_cells.tsv.gz",
        "identity_reconciliation_held_changed_audit.tsv.gz",
        "identity_reconciliation_held_changed_transition_summary.tsv",
        "identity_reconciliation_joint_supported_held_transitions.tsv",
    ]
    paths = [output_root / name for name in names]
    paths.extend(
        assignments_root / f"{library}.reconciled.assignments"
        for library in libraries
    )
    paths.extend(
        _final_figure_root(output_root) / name
        for name in (
            "identity_reconciliation_joint_supported_held_transitions.png",
            "identity_assignment_status.png", "identity_line_changes.png")
    )
    rows = []
    for path in paths:
        if not path.is_file():
            continue
        stat = path.stat()
        rows.append({
            "path": str(path.resolve()),
            "size_bytes": stat.st_size,
            "modification_time_utc": datetime.fromtimestamp(
                stat.st_mtime, tz=timezone.utc).isoformat(),
            "sha256": sha256_file(str(path)),
        })
    write_tsv(str(manifest), rows, FINAL_PREWRITE_MANIFEST_FIELDS)


def _final_compatibility_assignments(library, rows, demux):
    assignments = []
    for row in rows:
        identity = canonical_genotype(
            row.get("final_assignment", "")
            or row.get("downstream_safe_assignment", ""))
        if not identity:
            raise ValueError(
                f"{library}/{row.get('barcode', 'NA')} has no "
                "downstream-safe assignment")
        assignment_type = (
            "D" if identity.startswith("M{")
            or len(donor_components(identity)) >= 2 else "S")
        barcode = clean(row.get("barcode"))
        if barcode not in demux:
            raise ValueError(
                f"{library}/{barcode} missing from source assignments")
        score = clean(demux[barcode].get("score")) or "NA"
        assignments.append((barcode, identity, assignment_type, score))
    if len(assignments) != len(demux):
        raise ValueError(f"{library} compatibility assignment accounting failed")
    return assignments


def _final_resume_checkpoint_available_v3_legacy(
        output_root, assignments_root, libraries):
    ledger = output_root / "identity_reconciliation_final_cells.tsv.gz"
    checkpoint_products = (
        output_root / "identity_reconciliation_downstream_safe_cells.tsv.gz",
        output_root / "identity_reconciliation_held_changed_audit.tsv.gz",
        output_root /
        "identity_reconciliation_held_changed_transition_summary.tsv",
        output_root /
        "identity_reconciliation_joint_supported_held_transitions.tsv",
        output_root / "identity_reconciliation_run_summary.tsv",
    )
    if not ledger.is_file() or not all(path.is_file() for path in checkpoint_products):
        return False
    ledger_mtime = ledger.stat().st_mtime
    completion_products = [
        _final_figure_root(output_root) /
        "identity_reconciliation_joint_supported_held_transitions.png",
        output_root.parent / "validation" / "validation_summary.tsv",
    ]
    completion_products.extend(
        assignments_root / f"{library}.reconciled.assignments"
        for library in libraries
    )
    return any(
        not path.is_file() or path.stat().st_mtime < ledger_mtime
        for path in completion_products
    )


def _final_resume_from_checkpoint_v3_legacy(
        args, library_numbers, libraries, output_root, assignments_root):
    ledger = output_root / "identity_reconciliation_final_cells.tsv.gz"
    selected = set(libraries)
    demux_by_library = {}
    for number, library in zip(library_numbers, libraries):
        demux_by_library[library] = read_assignments(
            demux_prefix(args.demux_root, number) + ".assignments")

    temporary_paths = {
        library: assignments_root /
        f"{library}.reconciled.assignments.resume.tmp"
        for library in libraries
    }
    handles = {}
    seen = {library: set() for library in libraries}
    counts = {library: Counter() for library in libraries}
    required_fields = {
        "library", "barcode", "comparison_current_assignment",
        "production_assignment", "downstream_release_status",
        "downstream_safe_assignment", "downstream_safe_assignment_source",
        "downstream_safe_change_applied", "downstream_assignment_status",
        "nuclear_reconciliation_status", "atac_evidence_status",
        "ploidy_evidence_status", "mitochondrial_evidence_status",
        "final_schema_version",
    }
    try:
        for library, path in temporary_paths.items():
            handles[library] = open(path, "w", encoding="utf-8", newline="")
        n_rows = 0
        for row in iter_tsv(str(ledger)):
            n_rows += 1
            if n_rows == 1:
                missing = sorted(required_fields - set(row))
                if missing:
                    raise ValueError(
                        "checkpoint ledger lacks downstream-safe fields: "
                        + ", ".join(missing))
            library = _final_library(row.get("library"))
            barcode = clean(row.get("barcode"))
            if library not in selected or not barcode:
                raise ValueError(
                    "checkpoint ledger contains an unselected library or "
                    f"blank barcode: {library}/{barcode or 'NA'}")
            if barcode in seen[library]:
                raise ValueError(
                    f"checkpoint ledger has duplicate key: {library}/{barcode}")
            seen[library].add(barcode)
            if clean(row.get("final_schema_version")) != FINAL_SCHEMA_VERSION:
                raise ValueError(
                    f"checkpoint ledger schema is not resumable: "
                    f"{library}/{barcode}={row.get('final_schema_version')}")
            expected = derive_downstream_safe_assignment(row)
            for field, value in expected.items():
                if str(row.get(field, "")).strip() != value:
                    raise ValueError(
                        "checkpoint downstream-safe derivation mismatch: "
                        f"{library}/{barcode}/{field}")
            demux = demux_by_library[library]
            if barcode not in demux:
                raise ValueError(
                    f"checkpoint barcode is absent from demux: "
                    f"{library}/{barcode}")
            identity = canonical_genotype(row["downstream_safe_assignment"])
            if not identity:
                raise ValueError(
                    f"checkpoint has no downstream-safe assignment: "
                    f"{library}/{barcode}")
            assignment_type = (
                "D" if identity.startswith("M{")
                or len(donor_components(identity)) >= 2 else "S")
            score = clean(demux[barcode].get("score")) or "NA"
            handles[library].write("\t".join((
                format_value(barcode), format_value(identity),
                format_value(assignment_type), format_value(score),
            )) + "\n")

            metric = counts[library]
            if row["downstream_safe_change_applied"] == "TRUE":
                metric["downstream_safe_changes_applied"] += 1
            if _final_changed_held(row):
                metric["held_changed_cells"] += 1
            if _final_joint_supported_held(row):
                metric["joint_supported_held_cells"] += 1
                if (clean(row.get("ploidy_evidence_status")).upper()
                        == "NOT_APPLICABLE"):
                    metric[
                        "joint_supported_held_ploidy_not_applicable_cells"
                    ] += 1
        if not n_rows:
            raise ValueError("checkpoint final-cell ledger is empty")
        for library in libraries:
            expected_barcodes = set(demux_by_library[library])
            if seen[library] != expected_barcodes:
                raise ValueError(
                    f"checkpoint/demux barcode mismatch for {library}: "
                    f"checkpoint={len(seen[library])} "
                    f"demux={len(expected_barcodes)}")
        for handle in handles.values():
            handle.close()
        handles.clear()
        for library in libraries:
            os.replace(
                temporary_paths[library],
                assignments_root / f"{library}.reconciled.assignments")
    finally:
        for handle in handles.values():
            handle.close()
        for path in temporary_paths.values():
            if path.exists():
                path.unlink()

    run_summary_path = output_root / "identity_reconciliation_run_summary.tsv"
    run_summary = read_tsv(str(run_summary_path))
    if not run_summary:
        raise ValueError("checkpoint run summary is empty")
    summary_fields = list(run_summary[0])
    metric_fields = (
        "downstream_safe_changes_applied", "held_changed_cells",
        "joint_supported_held_cells",
        "joint_supported_held_ploidy_not_applicable_cells",
    )
    for field in metric_fields:
        if field not in summary_fields:
            summary_fields.append(field)
    all_counts = Counter()
    for values in counts.values():
        all_counts.update(values)
    represented = set()
    for row in run_summary:
        library = _final_library(row.get("library"))
        if clean(row.get("library")).upper() == "ALL":
            values = all_counts
            represented.add("ALL")
        elif library in selected:
            values = counts[library]
            represented.add(library)
        else:
            continue
        for field in metric_fields:
            row[field] = values[field]
        row["final_schema_version"] = FINAL_SCHEMA_VERSION
    if represented != selected | {"ALL"}:
        raise ValueError(
            "checkpoint run summary does not represent all selected libraries")
    write_tsv(str(run_summary_path), run_summary, summary_fields)

    transition_rows = read_tsv(str(
        output_root /
        "identity_reconciliation_joint_supported_held_transitions.tsv"))
    _final_write_transition_plot(
        _final_figure_root(output_root) /
        "identity_reconciliation_joint_supported_held_transitions.png",
        transition_rows, all_counts["joint_supported_held_cells"])
    print(
        "IDENTITY_FINALIZE: resumed from the completed downstream-safe "
        f"final-cell checkpoint; streamed {sum(len(value) for value in seen.values())} "
        "rows without recomputing evidence joins")
    return 0


def _final_resume_checkpoint_available(
        output_root, assignments_root, libraries, force_replay=False):
    """Use the final-cell ledger as the finalization-only evidence checkpoint."""
    ledger = output_root / "identity_reconciliation_final_cells.tsv.gz"
    if not ledger.is_file():
        return False
    try:
        first = next(iter_tsv(str(ledger)))
    except (StopIteration, OSError, ValueError, csv.Error):
        return False
    schema = clean(first.get("final_schema_version"))
    if schema not in FINAL_RESUMABLE_SCHEMA_VERSIONS:
        return False
    if force_replay:
        return True
    if schema != FINAL_SCHEMA_VERSION:
        return True
    required = (
        output_root / "identity_assignments.tsv.gz",
        output_root / "identity_assignment_status_summary.tsv",
        output_root / "identity_applied_changes.tsv",
        output_root / "identity_review_needed.tsv.gz",
        output_root / "identity_review_transition_summary.tsv",
        _final_figure_root(output_root) / "identity_assignment_status.png",
        _final_figure_root(output_root) / "identity_line_changes.png",
    )
    if schema != FINAL_SCHEMA_VERSION or any(not path.is_file() for path in required):
        return True
    ledger_mtime = ledger.stat().st_mtime
    completion = list(required) + [
        assignments_root / f"{library}.reconciled.assignments"
        for library in libraries
    ]
    return any(
        not path.is_file() or path.stat().st_mtime < ledger_mtime
        for path in completion)


from validate_identity_reconciliation import (
    REPLAY_EVIDENCE_FILE as REPLAY_EVIDENCE, REPLAY_EVIDENCE_FIELDS, replay_endpoint_digest)


def _join_replay_evidence(row, evidence_for_row, records):
    previous = canonical_genotype(row.get("nominated_proposal")) or canonical_genotype(row.get("comparison_current_assignment"))
    evidence = dict(evidence_for_row(row))
    original = evidence.pop("_original_nomination", previous) or "NA"
    proposal = canonical_genotype(evidence.get("nominated_proposal")) or canonical_genotype(row.get("comparison_current_assignment"))
    if proposal != previous:
        # Only evidence measured on the saved pair can be carried forward.
        for field in (*FINAL_AMBIENT_FIELDS, "event_id", "event_identity_evidence_disposition",
                "metadata_event_status", "metadata_amendment_proposal", "library_exchange_status",
                "event_review_scope", "event_review_disposition", "axis_candidate_a_assignment",
                "axis_candidate_b_assignment", "axis_pair_relationship_to_current_proposal", "candidate_axis_exclusion_reason",
                "nuclear_warning_reasons", "cell_exception_reasons", "legacy_review_reasons",
                "review_disposition", "review_rationale", "review_scope", "review_record_scope", "review_record_target"):
            row[field] = "NA"
        row.update(candidate_axis_scope_status="UNAVAILABLE", nuclear_reconciliation_status="NUCLEAR_UNAVAILABLE")
        row["review_evidence_sha256"] = _final_review_digest([row["library"],row["barcode"],previous,proposal,evidence])
    row.update(evidence)
    records.append(dict(library=row["library"], barcode=row["barcode"], previous_proposal=original,
                        nominated_proposal=proposal or "NA", donor_challenger_status=row["donor_challenger_status"],
                        native_evidence_sha256=replay_endpoint_digest(row)))


def _capture_row_groups(rows, library_sizes):
    """Stream complete captures. Spill only a ledger with interleaved captures."""
    if library_sizes is None:
        for library, group in groupby(rows, key=lambda r: r["library"]):
            yield library, list(group)
        return
    collected = Counter()
    completed = set()
    partial = {}
    with ExitStack() as files:
        for library, group in groupby(rows, key=lambda r: r["library"]):
            batch = list(group)
            collected[library] += len(batch)
            if library not in library_sizes or collected[library] > library_sizes[library]:
                raise ValueError(f"Extra rows or unexpected capture in release ledger: {library}")
            if collected[library] < library_sizes[library]:
                if library not in partial:
                    partial[library] = files.enter_context(TemporaryFile(dir=os.environ.get("SLURM_TMPDIR")))
                pickle.dump(batch, partial[library], protocol=pickle.HIGHEST_PROTOCOL)
                continue
            if library in partial:
                fh = partial.pop(library)
                end = fh.tell()
                fh.seek(0)
                buffered = []
                while fh.tell() < end:
                    buffered.extend(pickle.load(fh))
                fh.close()
                buffered.extend(batch)
                batch = buffered
            completed.add(library)
            yield library, batch
    if completed != {lib for lib, n in library_sizes.items() if n}:
        raise ValueError("Final ledger has incomplete capture barcode coverage")


def _final_upgrade_checkpoint_ledger(
        ledger, evidence_mode, run_id="", destination=None, application_mode="",
        resolved_droplet_states=None, challenger_evidence=None, observe=None, publish_products=None,
        decision_source=None, evidence_records=None, local_meta=None, direct_source=None,
        population_context=None, library_sizes=None, cultures=None, decisions_root=None):
    iterator = iter_tsv(str(ledger))
    try:
        first = next(iterator)
    except StopIteration:
        raise ValueError("checkpoint final-cell ledger is empty")
    # Historical checkpoints cannot supply cassette-aware source annotations retroactively.
    if not set(SOURCE_FIELDS).issubset(first):
        raise ValueError("Saved final ledger predates the current diploid origin fields. "
                         "Rebuild final evidence from validated current decisions.")
    required = {
        "library", "barcode", "comparison_current_assignment",
        "nominated_proposal", "preliminary_reconciliation_action",
        "preliminary_action_applied", "preliminary_reconciled_assignment",
        "preliminary_decision_reason_codes", "review_record_scope",
        "review_disposition", "nuclear_reconciliation_status",
        "atac_evidence_status", "mitochondrial_evidence_status",
        "ploidy_evidence_status", "occupancy_evidence_status",
        "technical_state", "ambient_frozen_proposal_minus_current_c",
        "ambient_assignment_effect_c_minus_b", "review_reasons",
        "final_schema_version",
    }
    missing = sorted(required - set(first))
    if missing:
        raise ValueError(
            "checkpoint ledger lacks three-state evidence fields: "
            + ", ".join(missing))
    fields = list(first)
    for field in FINAL_ASSESSMENT_FIELDS:
        if field not in fields:
            fields.append(field)
    for field in (
            *THREE_STATE_ASSIGNMENT_FIELDS, *RELEASE_POLICY_FIELDS,
            *FINAL_UID_SOURCE_FIELDS, *OCCUPANCY_FIELDS, *("current_" + name for name in OCCUPANCY_FIELDS),
            "production_assignment", "downstream_release_status",
            *DOWNSTREAM_SAFE_ASSIGNMENT_FIELDS, "review_required",
            "production_assignment_source", "downstream_exclusion_reason",
            "application_state", "application_reason",
            "interpreted_identity", "scientific_recommendation",
            "recommendation_basis", "legacy_review_reasons", "run_id",
            "final_schema_version", "reconciled_droplet_state"):
        if field not in fields:
            fields.append(field)
    unknown_actions = Counter()
    first_schema = clean(first.get("final_schema_version"))

    def prepare(row):
        schema = clean(row.get("final_schema_version"))
        if not _saved_replay() and (schema not in FINAL_RESUMABLE_SCHEMA_VERSIONS or schema != first_schema):
            raise ValueError(f"Unsupported or mixed checkpoint schema for {row['library']}/{row['barcode']}: {schema}")
        row.update(zip(RETENTION_FIELDS, published_retention_incumbent(row)))
        for field in PREDECESSOR_RELEASE_FIELDS:
            row["predecessor_" + field] = row.get(field, "NA")
        if application_mode:
            row["application_mode"] = application_mode
        preliminary = decision_source(row["library"], row["barcode"]) if decision_source else None
        if challenger_evidence:
            _join_replay_evidence(row, challenger_evidence, evidence_records if evidence_records is not None else [])
        if preliminary:
            for field in (*CAPTURE_RELEASE_FIELDS, *NN_RELEASE_FIELDS, "nn_supported_ploidy", *SOURCE_FIELDS):
                row[field] = preliminary[field]
            row["explicit_multiplet_evidence"] = preliminary.get("explicit_multiplet_evidence", "NA")
            if not clean(row.get("reconciled_droplet_state")):
                row["reconciled_droplet_state"] = preliminary["reconciled_droplet_state"]
        if resolved_droplet_states is not None:
            key = (_final_library(row.get("library")), clean(row.get("barcode")))
            if key not in resolved_droplet_states:
                raise ValueError(
                    "checkpoint cell has no upstream resolved droplet state: "
                    f"{key[0]}/{key[1]}")
            # A legacy source may omit this column. Absence is not new
            # evidence against an existing resolved state; explicit
            # UNKNOWN, however, is an upstream state and is preserved.
            if clean(resolved_droplet_states[key]):
                row["reconciled_droplet_state"] = resolved_droplet_states[key]
        row["reconciled_droplet_state"] = _final_resolved_droplet_state(row)
        direct = direct_source(row) if direct_source else {field: row.get(field, "NA") for field in DIRECT_FIELDS}
        _attach_assessment_evidence(row, direct)
        return preliminary

    def transformed():
        for library, batch in _capture_row_groups(chain((first,), iterator), library_sizes):
            print(f"IDENTITY_FINALIZE replaying {library}", flush=True)
            lookup = origin_lookup(cultures, library) if cultures is not None else None
            sources = {row["barcode"]: prepare(row) for row in batch}
            if decisions_root:
                from identity_measured_endpoint import bind_rows, measure_endpoints
                bind_rows(batch, measure_endpoints(decisions_root, library, batch, reuse=True))
            if population_context is not None:
                prior = {bc: _population_preliminary_member(source, evidence_mode) for bc, source in sources.items()}
                local_population = _library_population_context(population_context, library, prior, batch, evidence_mode)
            for row in batch:
                if population_context is not None:
                    _bind_population_evidence(row, local_population)
                assessed_endpoint = canonical_genotype(row.get("assessment_final_assignment"))
                updated = _final_apply_three_state(row, evidence_mode, unknown_actions=unknown_actions,
                    uid_metadata=sources[row["barcode"]], local_meta=(local_meta or {}).get(library), culture_lookup=lookup)
                if observe:
                    observe(updated, assessed_endpoint)
                if run_id:
                    updated["run_id"] = run_id
                yield updated

    with ExitStack() as stack:
        writer, temporary, target = _final_tsv_writer(stack, destination or ledger, fields)

        def staged_rows():
            for row in transformed():
                writer.writerow([format_value(row.get(field)) for field in fields])
                yield row

        if publish_products is None:
            for _ in staged_rows():
                pass
        else:
            metrics = publish_products(staged_rows(), fields)
    os.replace(temporary, target)
    if unknown_actions:
        print(
            "WARNING: unknown reconciliation actions were safely retained for "
            "review: " + ";".join(
                f"{action}={unknown_actions[action]}"
                for action in sorted(unknown_actions, key=natural_key)),
            file=sys.stderr)
    return fields if publish_products is None else metrics


def _decision_roster_root(manifest):
    measured = manifest.get("input_generations", {}).get("measurements", {})
    paths = [Path(name) for name in measured if Path(name).name == "library_expected_genotypes.tsv"]
    if len(paths) != 1:
        raise ValueError("A unique recorded capture roster is required to release ploidy by library")
    return paths[0].parent


def _replay_culture_context(metadata_root, manifest, libraries, *, require_recorded=True):
    workbook, status = resolve_culture_workbook(metadata_root)
    if workbook is None:
        measurements = manifest.get("input_generations", {}).get("measurements", {})
        for filename, stamp in measurements.items():
            if Path(filename).suffix.lower() in (".xlsx", ".xlsm") and stamp and stamp[-1] is not None:
                workbook, status = resolve_culture_workbook(metadata_root, filename)
                if workbook:
                    break
    if require_recorded and not workbook and str(manifest.get("capture_workbook_status", "")).startswith("VERIFIED_"):
        raise ValueError(f"Previously verified capture allocation workbook unavailable for replay: {status}")
    cultures = load_culture_context(workbook, libraries)
    if require_recorded and cultures.problem and manifest.get("capture_workbook_parse") == "OK":
        raise ValueError(f"Cannot read previously verified capture allocations: {cultures.problem}")
    return cultures


def _assessment_release_metadata(decisions_root, *, require_recorded=False):
    manifest = json.loads((Path(decisions_root) / "reconciliation_manifest.json").read_text())
    root = _decision_roster_root(manifest)
    return manifest, metadata_map(root), _replay_culture_context(root, manifest, manifest["libraries"],
                                                                 require_recorded=require_recorded)


def _replay_decision_inputs(args):
    manifest = json.loads((Path(args.decisions_root) / "reconciliation_manifest.json").read_text())
    confidence = getattr(args, "nn_homotypic_threshold", None)
    if confidence is None:
        confidence = (_replay_policy()["nn_homotypic_prob_tet"] if _saved_replay()
                      else published_nn_confidence(manifest))
    if _saved_replay():
        manifest["event_min_cells"] = int(_replay_policy()["event_min_cells"])
    root = _decision_roster_root(manifest)
    cultures = _replay_culture_context(root, manifest, manifest["libraries"])
    return manifest, _validated_nn_threshold(confidence), metadata_map(root), cultures


def _policy_capture_decisions(decisions_root, library, local_meta, cultures, confidence, evidence_mode, min_cells):
    from occupancy_diploid_origin import replay_capture_origins
    path = Path(decisions_root) / f"{library}.reconciled_cells.tsv.gz"
    rows = list(iter_tsv(str(path)))
    keys = [row["barcode"] for row in rows]
    if (not keys or len(set(keys)) != len(keys) or any(not b for b in keys)
            or any(row["library"] != library for row in rows)):
        raise ValueError(f"Duplicate, missing or cross-capture preliminary decision in {path}")
    roster = capture_release_fields(capture_roster(library, keys, local_meta.get(library, {})))
    for row in rows:
        row["_preliminary_population_member"] = _population_preliminary_member(row, evidence_mode)
        row.update(roster)
        row["nn_supported_ploidy"] = nn_supported_ploidy(row, confidence)
        row["release_nn_tetraploid_min"] = confidence
    replay_capture_origins(rows, library, cultures, confidence, evidence_mode, min_cells)
    return rows


def _final_update_run_summary(output_root, libraries, metrics):
    run_summary_path = output_root / "identity_reconciliation_run_summary.tsv"
    run_summary = read_tsv(str(run_summary_path))
    if not run_summary:
        raise ValueError("checkpoint run summary is empty")
    summary_fields = list(run_summary[0])
    new_fields = (
        "fine_no_change_cells", "change_applied_cells",
        "review_needed_cells", "three_state_status_counts",
        "review_required_cells", "review_reason_counts",
        "changes_preliminary_to_final_production",
        "downstream_safe_changes_applied", "held_changed_cells",
        "joint_supported_held_cells",
        "joint_supported_held_ploidy_not_applicable_cells",
        "final_schema_version",
    )
    for field in new_fields:
        if field not in summary_fields:
            summary_fields.append(field)
    represented = set()
    for row in run_summary:
        raw = clean(row.get("library"))
        library = "ALL" if raw.upper() == "ALL" else _final_library(raw)
        if library != "ALL" and library not in libraries:
            continue
        represented.add(library)
        counts = metrics["status_counts"][library]
        row["fine_no_change_cells"] = counts[ASSIGNMENT_STATUS_FINE]
        row["change_applied_cells"] = counts[ASSIGNMENT_STATUS_APPLIED]
        row["review_needed_cells"] = counts[ASSIGNMENT_STATUS_REVIEW]
        row["three_state_status_counts"] = ";".join(
            f"{status}:{counts[status]}" for status in ASSIGNMENT_STATUSES)
        row["review_required_cells"] = metrics["review_required_counts"][library]
        reason_counts = metrics["primary_review_reason_counts"][library]
        row["review_reason_counts"] = ";".join(
            f"{reason}:{reason_counts[reason]}"
            for reason in sorted(reason_counts, key=natural_key)) or "NONE"
        row["changes_preliminary_to_final_production"] = metrics[
            "preliminary_to_final_changes"][library]
        row["downstream_safe_changes_applied"] = counts[
            ASSIGNMENT_STATUS_APPLIED]
        row["held_changed_cells"] = counts[ASSIGNMENT_STATUS_REVIEW]
        row["joint_supported_held_cells"] = sum(
            count for (scope, _, _), count
            in metrics["joint_review_counts"].items() if scope == library)
        row["joint_supported_held_ploidy_not_applicable_cells"] = (
            metrics["joint_review_ploidy_not_applicable"][library])
        row["final_schema_version"] = FINAL_SCHEMA_VERSION
    if represented != set(libraries) | {"ALL"}:
        raise ValueError(
            "checkpoint run summary does not represent all selected libraries")
    write_tsv(str(run_summary_path), run_summary, summary_fields)


def _final_resume_from_checkpoint(
        args, library_numbers, libraries, output_root, assignments_root):
    from final_identity_assessment import _update_projection
    from identity_release_receipts import refresh_replayed_assessment
    ledger = output_root / "identity_reconciliation_final_cells.tsv.gz"
    staged_ledger = output_root / (
        ".identity_reconciliation_final_cells.v8_replay.tsv.gz")
    demux_by_library = {
        library: read_assignments(
            demux_prefix(args.demux_root, number) + ".assignments")
        for number, library in zip(library_numbers, libraries)
    }
    manifest, nn_confidence, local_meta, cultures = _replay_decision_inputs(args)
    source_library, source_rows = None, {}
    source_fields = tuple(dict.fromkeys((*SOURCE_FIELDS, *CAPTURE_RELEASE_FIELDS, *NN_RELEASE_FIELDS,
        *FINAL_UID_SOURCE_FIELDS, "explicit_multiplet_evidence", "current_refined_assignment", "original_demux_assignment",
        "proposed_donor_genotype", "reconciled_droplet_state", "nn_supported_ploidy", "_preliminary_population_member")))

    def decision_source(library, barcode):
        nonlocal source_library, source_rows
        if library != source_library:
            source_rows.clear()
            rows = _policy_capture_decisions(args.decisions_root, library, local_meta, cultures,
                    nn_confidence, args.evidence_mode, int(manifest["event_min_cells"]))
            source_rows = {r["barcode"]: tuple(r.get(f, "NA") for f in source_fields) for r in rows}
            source_library = library
        if barcode not in source_rows:
            raise ValueError(f"No preliminary decision for {library}/{barcode}")
        return dict(zip(source_fields, source_rows[barcode]))
    projections = {}
    invalidated = defaultdict(dict)
    evidence_records = []
    prior_overlay_path = output_root / REPLAY_EVIDENCE
    policy_only = getattr(args, "release_policy_only_replay", False)
    if not _saved_replay() and not policy_only and prior_overlay_path.exists():
        prior_overlay = {(r["library"], r["barcode"]): r for r in iter_tsv(str(prior_overlay_path))}
    else:
        prior_overlay = {}

    prior_review_outcomes = Counter()

    def observe(row, assessed_endpoint):
        library, barcode = row["library"], row["barcode"]
        final = canonical_genotype(row["final_assignment"])
        if row.get("predecessor_assignment_status") == ASSIGNMENT_STATUS_REVIEW:
            prior_review_outcomes[row["assignment_status"]] += 1
        _update_projection(projections, library, barcode, row["final_assignment"], row["current_assignment"])
        if assessed_endpoint and assessed_endpoint != final:
            invalidated[library][barcode] = final

    def publish_products(rows, fields):
        return _final_write_three_state_products(
            rows, fields, output_root, assignments_root, libraries, demux_by_library)

    from final_identity_assessment import replay_direct_evidence
    with TemporaryDirectory(prefix="identity-donor-replay-", dir=os.environ.get("SLURM_TMPDIR")) as temporary:
        reader = direct_source = None
        source_aggregate = getattr(args, "replay_source_aggregate", None)
        if getattr(args, "reuse_published_direct", False) and not _saved_replay():
            print("Reusing the published per-cell donor comparisons for release replay.", flush=True)
            def direct_source(row):
                fields = {name: row[name] for name in DIRECT_FIELDS}
                if clean(fields["direct_comparison_tested"]):
                    args.direct_replay_evaluated = True
                return fields
        elif source_aggregate and (source_aggregate / "final_identity_assessment_inputs.json").is_file():
            reader = replay_direct_evidence(source_aggregate, target_scope=getattr(args, "donor_repair_scope", None),
                                            target_root=getattr(args, "donor_repair_identity_root", None),
                                            copy_controls=getattr(args, "release_copy_controls", None),
                                            previous_copy_libraries=getattr(args, "previous_copy_libraries", ()),
                                            **({"source_seal": args.replay_source_seal,
                                                "extra_requests": args.replay_extra_requests} if _saved_replay() else {}))
            reader.prepare(libraries, Path(temporary), args.workers)
            direct_lib, direct_rows = None, {}

            def direct_source(row):
                nonlocal direct_lib, direct_rows
                if row["library"] != direct_lib:
                    direct_lib = row["library"]
                    direct_rows = reader(direct_lib)
                evidence = direct_rows.get(row["barcode"], {})
                if clean(evidence.get("direct_comparison_tested")):
                    args.direct_replay_evaluated = True
                return evidence
        prepared = getattr(args, "replay_prepared_captures", None)
        if not policy_only and args.workers > 1 and prepared is None:
            prepared = Path(temporary)
            sources = _replay_decision_sources(args)
            compute = partial(_prepare_replay_capture, args=args, sources=sources, directory=prepared)
            workers = min(args.workers, len(library_numbers))
            print(f"Re-evaluating saved donor and occupancy evidence for {len(library_numbers)} libraries with {workers} workers", flush=True)
            with ProcessPoolExecutor(max_workers=workers) as pool:
                for _ in pool.map(compute, library_numbers):
                    pass
        challenger_evidence = None if policy_only else _release_replay_challengers(
            args, prepared, prior_nominations=prior_overlay, ledger=ledger)
        if policy_only:
            print("Releasing identities from the published donor comparisons and saved per-cell ploidy scores.", flush=True)
        metrics = _final_upgrade_checkpoint_ledger(
            ledger, args.evidence_mode, args.run_id, staged_ledger,
            "AUTO_APPLY" if args.auto_apply is True else "REVIEW_ONLY" if args.auto_apply is False else "",
            challenger_evidence=challenger_evidence, observe=observe, publish_products=publish_products,
            decision_source=decision_source, evidence_records=evidence_records, local_meta=local_meta, cultures=cultures,
            decisions_root=args.decisions_root, direct_source=direct_source,
            population_context=_release_population_context(args.decisions_root),
            library_sizes={lib: len(rows) for lib, rows in demux_by_library.items()})
        if prior_overlay:
            raise ValueError("Published endpoint attestations include cells absent from the replay ledger")
        if not policy_only:
            write_tsv(str(prior_overlay_path), evidence_records, REPLAY_EVIDENCE_FIELDS)

        _final_update_run_summary(output_root, libraries, metrics)
        os.replace(staged_ledger, ledger)
        refresh_replayed_assessment(output_root, {lib: digest.hexdigest() for lib, digest in projections.items()},
                                    invalidated, direct_records=reader)
    if any(invalidated.values()) and getattr(args, "replay_assessment_figure_present", False):
        from final_identity_assessment import render_assessment
        render_assessment(ledger, Path(args.figure_root), libraries)

    counts = metrics["status_counts"]["ALL"]
    if prior_review_outcomes:
        print(f"Previously under review ({sum(prior_review_outcomes.values()):,} cells): "
              + ", ".join(f"{status}={prior_review_outcomes[status]:,}" for status in ASSIGNMENT_STATUSES),
              flush=True)
    print(
        "IDENTITY_FINALIZE: resumed from the completed final-cell evidence "
        f"checkpoint; reclassified {metrics['n_rows']:,} rows using saved evidence; " + ", ".join(
            f"{status}={counts[status]}" for status in ASSIGNMENT_STATUSES))
    return 0


def _final_set(values):
    return ";".join(sorted({clean(value) for value in values if clean(value)}, key=natural_key))


def _final_counter_keys(value):
    keys = set()
    for item in clean(value).split(";"):
        item = clean(item)
        if not item or item == "NONE":
            continue
        keys.add(item.rsplit(":", 1)[0] if ":" in item else item)
    return keys


def _final_nuclear_event_pattern(voting_rows, exclusion_rows, applicable):
    if not applicable:
        return "NOT_APPLICABLE", 0, 0, 0
    statuses = [
        clean(row.get("nuclear_reconciliation_status")).upper()
        for row in voting_rows
    ]
    proposal = statuses.count("NUCLEAR_SUPPORTS_PROPOSAL")
    current = statuses.count("NUCLEAR_SUPPORTS_CURRENT")
    nondirectional = len(statuses) - proposal - current
    if proposal and not current:
        return "ALL_PROPOSAL", proposal, current, nondirectional
    if current and not proposal:
        return "ALL_CURRENT", proposal, current, nondirectional
    if proposal > current:
        return (
            "PROPOSAL_PLURALITY_WITH_CURRENT_EXCEPTIONS",
            proposal, current, nondirectional,
        )
    if current > proposal:
        return (
            "CURRENT_PLURALITY_WITH_PROPOSAL_EXCEPTIONS",
            proposal, current, nondirectional,
        )
    if proposal and proposal == current:
        return (
            "DIRECTION_TIE_OR_NONDISCRIMINATING",
            proposal, current, nondirectional,
        )
    unavailable_only = {
        "NUCLEAR_UNAVAILABLE",
        "NUCLEAR_PAIR_DOES_NOT_MATCH_CURRENT_COMPARISON",
        "NUCLEAR_OUTSIDE_PAIR_CONTRACT",
    }
    nondiscriminating = {
        "NUCLEAR_NONDISCRIMINATING", "NUCLEAR_PAIR_INADEQUATE",
    }
    if any(status in nondiscriminating for status in statuses):
        return (
            "DIRECTION_TIE_OR_NONDISCRIMINATING",
            proposal, current, nondirectional,
        )
    exclusion_text = ";".join(
        clean(row.get("exclusion_reason")).upper() for row in exclusion_rows
    )
    if any(token in exclusion_text for token in (
            "NONDISCRIMINATING", "NON_DISCRIMINATING",
            "INSUFFICIENT_CANDIDATE_SEPARATION", "SAME_SNP_IDENTITY",
            "PAIR_INADEQUATE")):
        return (
            "DIRECTION_TIE_OR_NONDISCRIMINATING",
            proposal, current, nondirectional,
        )
    if statuses and all(status == "NUCLEAR_NOT_APPLICABLE" for status in statuses):
        return "NOT_APPLICABLE", proposal, current, nondirectional
    if not statuses or all(
            status in unavailable_only | {"", "NA"} for status in statuses):
        return "UNAVAILABLE", proposal, current, nondirectional
    return "UNAVAILABLE", proposal, current, nondirectional


def _final_ambient_pattern(value, applicable, prefix):
    if not applicable:
        return f"{prefix}_NOT_APPLICABLE"
    number = _final_float(value)
    if not math.isfinite(number):
        return f"{prefix}_UNAVAILABLE"
    if number < 0:
        return f"{prefix}_SUPPORTS_PROPOSAL"
    if number > 0:
        return f"{prefix}_SUPPORTS_CURRENT"
    return f"{prefix}_NEUTRAL"


def _final_identity_evidence_disposition(
        event_class, applicable, nuclear_pattern, controlled_pattern):
    if clean(event_class).upper() == "BELOW_EVENT_MASS_THRESHOLD":
        return "BELOW_EVENT_MASS_THRESHOLD"
    if not applicable:
        return "NOT_APPLICABLE"
    nuclear_proposal = nuclear_pattern in FINAL_NUCLEAR_PROPOSAL_PATTERNS
    nuclear_current = nuclear_pattern in FINAL_NUCLEAR_CURRENT_PATTERNS
    controlled_proposal = controlled_pattern == "CONTROLLED_SUPPORTS_PROPOSAL"
    controlled_current = controlled_pattern == "CONTROLLED_SUPPORTS_CURRENT"
    if nuclear_proposal and controlled_proposal:
        return "RNA_SUPPORTED_RECONCILIATION"
    if nuclear_current and controlled_current:
        return "RNA_SUPPORTS_CURRENT"
    if ((nuclear_proposal and controlled_current)
            or (nuclear_current and controlled_proposal)):
        return "RNA_DISCORDANT"
    if controlled_proposal and not (nuclear_proposal or nuclear_current):
        return "AMBIENT_SUPPORTED_NUCLEAR_INCONCLUSIVE"
    if nuclear_proposal and controlled_pattern in {
            "CONTROLLED_NEUTRAL", "CONTROLLED_UNAVAILABLE",
            "CONTROLLED_NOT_APPLICABLE"}:
        return "NUCLEAR_SUPPORTED_AMBIENT_INCONCLUSIVE"
    return "RNA_INSUFFICIENT"


def _final_status_has_unresolved(value):
    value = clean(value).upper()
    return any(token in value for token in (
        "UNRESOLVED", "AMBIG", "CONFLICT", "MISSING", "UNAVAILABLE",
        "NO_LIBRARY_METADATA_MATCH", "MULTIPLE_",
    ))


def _final_mechanism_disposition(event, linked, applicable):
    if not applicable or clean(event.get("event_class")).upper() == "BELOW_EVENT_MASS_THRESHOLD":
        return "NOT_APPLICABLE"
    event_class = clean(event.get("event_class")).upper()
    technical = any(
        clean(row.get("downstream_release_status")).upper()
        == "EXCLUDED_TECHNICAL_MULTIPLET"
        for row in linked
    )
    if technical or "TECHNICAL" in event_class or "MULTIPLET" in event_class:
        return "TECHNICAL_MIXTURE_OR_MULTIPLET"
    exchange_unresolved = any(
        any(token in clean(row.get("library_exchange_status")).upper()
            for token in ("PARTIAL_RECIPROCAL", "UNRESOLVED", "ROSTER_EQUIVALENT"))
        for row in linked
    )
    uid_unresolved = _final_status_has_unresolved(event.get("uid_resolution_status"))
    if exchange_unresolved or uid_unresolved:
        return "METADATA_OR_LIBRARY_EXCHANGE_UNRESOLVED"
    occupancy_unresolved = (
        "OCCUPANCY" in event_class
        or "CELLULAR_ORIGIN" in event_class
        or any(_final_status_has_unresolved(row.get("occupancy_evidence_status"))
               for row in linked)
    )
    if occupancy_unresolved:
        return "OCCUPANCY_OR_CELLULAR_ORIGIN_UNRESOLVED"
    if clean(event.get("event_confidence")).upper() in {"STRONG", "DECISIVE"}:
        return "MECHANISM_SUPPORTED"
    return "MECHANISM_INSUFFICIENT"


def _final_mito_modifier(linked):
    statuses = {
        clean(row.get("mitochondrial_evidence_status")).upper()
        for row in linked
    }
    proposal = bool(statuses & {
        "SUPPORTS_ALTERNATIVE", "SUPPORTS_PROPOSAL", "CONCORDANT",
    })
    current = bool(statuses & {"SUPPORTS_CURRENT", "CONTRADICTS"})
    if proposal and current:
        return "MITO_MIXED"
    if proposal:
        return "MITO_CONCORDANT"
    if current:
        return "MITO_DISCORDANT"
    return "MITO_UNAVAILABLE"


def _final_evidence_modifiers(
        event, linked, voting_rows, nuclear_pattern, controlled_pattern,
        refitted_pattern, mechanism_disposition):
    modifiers = set()
    if controlled_pattern == "CONTROLLED_SUPPORTS_PROPOSAL":
        if refitted_pattern in {"REFIT_NEUTRAL", "REFIT_SUPPORTS_CURRENT"}:
            modifiers.add("AMBIENT_REFIT_SENSITIVE")
        elif refitted_pattern in {
                "REFIT_UNAVAILABLE", "REFIT_NOT_APPLICABLE"}:
            modifiers.add("AMBIENT_REFIT_UNAVAILABLE")
    if nuclear_pattern in {
            "PROPOSAL_PLURALITY_WITH_CURRENT_EXCEPTIONS",
            "CURRENT_PLURALITY_WITH_PROPOSAL_EXCEPTIONS"}:
        modifiers.add("NUCLEAR_CELL_HETEROGENEITY")
    candidate_a_excess = [
        _final_float(row.get("candidate_a_excess_brier_mean"))
        for row in voting_rows
    ]
    candidate_b_excess = [
        _final_float(row.get("candidate_b_excess_brier_mean"))
        for row in voting_rows
    ]
    candidate_a_excess = [
        value for value in candidate_a_excess if math.isfinite(value)
    ]
    candidate_b_excess = [
        value for value in candidate_b_excess if math.isfinite(value)
    ]
    sampling_direction = "TIE_OR_UNAVAILABLE"
    if candidate_a_excess and candidate_b_excess:
        median_a = median(candidate_a_excess)
        median_b = median(candidate_b_excess)
        sampling_direction = (
            "CURRENT" if median_a < median_b else
            "PROPOSAL" if median_b < median_a else
            "TIE_OR_UNAVAILABLE"
        )
    if ((nuclear_pattern in FINAL_NUCLEAR_PROPOSAL_PATTERNS
         and sampling_direction == "CURRENT")
            or (nuclear_pattern in FINAL_NUCLEAR_CURRENT_PATTERNS
                and sampling_direction == "PROPOSAL")):
        modifiers.add("SAMPLING_ADJUSTED_FIT_DISAGREEMENT")
    nuclear_statuses = {
        clean(row.get("nuclear_reconciliation_status")).upper()
        for row in voting_rows
    }
    if (nuclear_pattern == "DIRECTION_TIE_OR_NONDISCRIMINATING"
            or "NUCLEAR_NONDISCRIMINATING" in nuclear_statuses):
        modifiers.add("NUCLEAR_NONDISCRIMINATING")
    if "NUCLEAR_UNSTABLE" in nuclear_statuses:
        modifiers.add("NUCLEAR_UNSTABLE")
    if nuclear_statuses & {
            "NUCLEAR_PAIR_INADEQUATE",
            "NUCLEAR_PAIR_DOES_NOT_MATCH_CURRENT_COMPARISON",
            "NUCLEAR_OUTSIDE_PAIR_CONTRACT"}:
        modifiers.add("PAIR_INADEQUATE")
    exclusion_text = ";".join(
        clean(row.get("candidate_axis_exclusion_reason")).upper()
        for row in linked
    )
    if any(token in exclusion_text for token in (
            "INADEQUATE", "OUTSIDE_PAIR_CONTRACT", "PAIR_DOES_NOT_MATCH",
            "NO_COMMON_EVIDENCE")):
        modifiers.add("PAIR_INADEQUATE")
    modifiers.add(_final_mito_modifier(linked))
    ploidy_statuses = {
        clean(row.get("ploidy_evidence_status")).upper() for row in linked
    }
    if ploidy_statuses & {"UNAVAILABLE", "CONFLICTED", "UNRESOLVED"}:
        modifiers.add("PLOIDY_UNRESOLVED")
    if any(_final_status_has_unresolved(row.get("occupancy_evidence_status"))
           for row in linked):
        modifiers.add("OCCUPANCY_UNRESOLVED")
    if mechanism_disposition == "METADATA_OR_LIBRARY_EXCHANGE_UNRESOLVED":
        modifiers.add("METADATA_OR_LIBRARY_EXCHANGE_UNRESOLVED")
    relationship_pairs = [
        (event.get("primary_source_identity"), event.get("unexpected_component")),
        *(
            (row.get("comparison_current_assignment"),
             row.get("nominated_proposal"))
            for row in linked
        ),
    ]
    if any(
            {"CHINOBO-MCHERRY", "CONGOA4B"} <= {
                component.upper()
                for value in pair
                for component in donor_components(
                    canonical_genotype(value or ""))
            }
            for pair in relationship_pairs):
        modifiers.add("CHINOBO_CONGO_RELATED_PAIR")
    return ";".join(
        modifier for modifier in FINAL_PHASE3_MODIFIER_ORDER
        if modifier in modifiers
    ) or "NONE"


def _final_event_review_scope(
        event, identity_disposition, mechanism_disposition, modifiers,
        explicit_event_review):
    if identity_disposition == "BELOW_EVENT_MASS_THRESHOLD":
        if explicit_event_review:
            return "EVENT_REVIEW", "EXPLICIT_EVENT_REVIEW_RECORD"
        return "NO_IMMEDIATE_REVIEW", "NONE"
    reasons = set()
    if identity_disposition in {
            "RNA_SUPPORTS_CURRENT", "RNA_DISCORDANT", "RNA_INSUFFICIENT",
            "AMBIENT_SUPPORTED_NUCLEAR_INCONCLUSIVE",
            "NUCLEAR_SUPPORTED_AMBIENT_INCONCLUSIVE"}:
        reasons.add("IDENTITY_EVIDENCE=" + identity_disposition)
    if mechanism_disposition not in {"MECHANISM_SUPPORTED", "NOT_APPLICABLE"}:
        reasons.add("MECHANISM=" + mechanism_disposition)
    modifier_set = set(clean(modifiers).split(";"))
    for modifier in (
            "AMBIENT_REFIT_SENSITIVE", "NUCLEAR_CELL_HETEROGENEITY",
            "SAMPLING_ADJUSTED_FIT_DISAGREEMENT", "NUCLEAR_UNSTABLE",
            "PAIR_INADEQUATE", "MITO_DISCORDANT", "MITO_MIXED"):
        if modifier in modifier_set:
            reasons.add(modifier)
    raw_reasons = _final_counter_keys(event.get("review_reason_counts"))
    for reason in raw_reasons:
        upper = reason.upper()
        if (upper in {"EVENT_MECHANISM_REQUIRES_REVIEW", "LIBRARY_EXCHANGE_AMBIGUITY"}
                or "METADATA_UID_" in upper
                or upper.startswith("OCCUPANCY_")):
            reasons.add(reason)
    if explicit_event_review:
        reasons.add("EXPLICIT_EVENT_REVIEW_RECORD")
    if reasons:
        return "EVENT_REVIEW", _final_set(reasons)
    return "NO_IMMEDIATE_REVIEW", "NONE"


def _final_cell_exception_reasons(row):
    reasons = set()
    production = canonical_genotype(row.get("production_assignment", ""))
    current = canonical_genotype(row.get("comparison_current_assignment", ""))
    proposal = canonical_genotype(row.get("nominated_proposal", ""))
    nuclear = clean(row.get("nuclear_reconciliation_status")).upper()
    if proposal and proposal != current:
        if nuclear == "NUCLEAR_SUPPORTS_CURRENT" and production == proposal:
            reasons.add("STABLE_CURRENT_SIDE_NUCLEAR_EVIDENCE_OPPOSES_PRODUCTION")
        elif nuclear == "NUCLEAR_SUPPORTS_PROPOSAL" and production == current:
            reasons.add("CELL_LOCAL_NUCLEAR_ASSIGNMENT_CONFLICT")
    ploidy = clean(row.get("ploidy_evidence_status")).upper()
    if ploidy in {"CONFLICTED", "SUPPORTS_CURRENT"} and production == proposal:
        reasons.add("CELL_LOCAL_PLOIDY_CONFLICT")
    occupancy = clean(row.get("occupancy_evidence_status")).upper()
    if clean(row.get("reconciled_droplet_state")) == "CELLULAR_ORIGIN_UNRESOLVED":
        reasons.add("CELLULAR_ORIGIN_UNRESOLVED")
    if "CONFLICT" in occupancy and "UNRESOLVED" not in occupancy:
        reasons.add("CELL_LOCAL_OCCUPANCY_CONFLICT")
    if (clean(row.get("downstream_release_status")).upper()
            == "EXCLUDED_TECHNICAL_MULTIPLET"):
        reasons.add("TECHNICAL_MIXTURE_OR_MULTIPLET")
    warnings = clean(row.get("nuclear_warning_reasons")).upper()
    if "UPSTREAM_" in warnings:
        reasons.add("CELL_LOCAL_UPSTREAM_ASSIGNMENT_WARNING")
    if clean(row.get("review_record_scope")).upper() == "CELL":
        reasons.add("EXPLICIT_CELL_REVIEW_RECORD")
    return _final_set(reasons) or "NONE"


def _final_markdown_counts(values):
    counts = Counter(clean(value) or "NA" for value in values)
    return "\n".join(
        f"- `{key}`: {counts[key]}"
        for key in sorted(counts, key=natural_key)
    ) or "- `NONE`: 0"


def _final_phase3_summary_text(
        libraries, final_cells, final_events, actionable_review, review_input,
        used_review_inputs, evidence_mode, nonfinalized_worsened):
    library_numbers = [int(re.sub(r"\D", "", library)) for library in libraries]
    assignment_changes = sum(
        row["production_assignment"] != row["preliminary_reconciled_assignment"]
        for row in final_cells
    )
    modifier_values = [
        modifier
        for row in final_events
        for modifier in clean(row.get("evidence_modifiers")).split(";")
        if modifier and modifier != "NONE"
    ]

    def event_text(row):
        return (
            f"{_final_library(row.get('library'))}/{clean(row.get('event_id'))}: "
            f"{clean(row.get('identity_evidence_disposition'))}; "
            f"mechanism={clean(row.get('mechanism_disposition'))}; "
            f"modifiers={clean(row.get('evidence_modifiers'))}"
        )

    def has_directional_candidate_axis(row):
        return (
            fint(row.get("n_nuclear_proposal_direction"), 0)
            + fint(row.get("n_nuclear_current_direction"), 0)
        ) > 0

    special_lines = []

    sampling_proposal_reversal_rows = sorted((
        row for row in final_events
        if "SAMPLING_ADJUSTED_FIT_DISAGREEMENT" in
        clean(row.get("evidence_modifiers")).split(";")
        and row.get("nuclear_event_pattern") in
        FINAL_NUCLEAR_PROPOSAL_PATTERNS
    ), key=lambda row: (
        natural_key(_final_library(row.get("library"))),
        natural_key(clean(row.get("event_id"))),
    ))
    sampling_current_reversal_rows = sorted((
        row for row in final_events
        if "SAMPLING_ADJUSTED_FIT_DISAGREEMENT" in
        clean(row.get("evidence_modifiers")).split(";")
        and row.get("nuclear_event_pattern") in
        FINAL_NUCLEAR_CURRENT_PATTERNS
    ), key=lambda row: (
        natural_key(_final_library(row.get("library"))),
        natural_key(clean(row.get("event_id"))),
    ))
    refit_reversal_rows = [
        row for row in final_events
        if has_directional_candidate_axis(row)
        and row.get("controlled_ambient_pattern") == "CONTROLLED_SUPPORTS_PROPOSAL"
        and row.get("refitted_ambient_pattern") == "REFIT_SUPPORTS_CURRENT"
    ]
    supported_rows = sorted(
        (row for row in final_events
         if row.get("identity_evidence_disposition") ==
         "RNA_SUPPORTED_RECONCILIATION"
         and row.get("mechanism_disposition") == "MECHANISM_SUPPORTED"
         and row.get("review_scope") == "NO_IMMEDIATE_REVIEW"
         and set(clean(row.get("evidence_modifiers")).split(";"))
         <= {"NONE", "MITO_CONCORDANT"}),
        key=lambda row: (
            natural_key(_final_library(row.get("library"))),
            natural_key(clean(row.get("event_id"))),
        ),
    )
    event_libraries = {
        _final_library(row.get("library")) for row in final_events
    }
    zero_event_libraries = [
        library for library in libraries if library not in event_libraries
    ]
    not_applicable_rows = sorted(
        (row for row in final_events
         if row.get("identity_evidence_disposition") == "NOT_APPLICABLE"),
        key=lambda row: (
            natural_key(_final_library(row.get("library"))),
            natural_key(clean(row.get("event_id"))),
        ),
    )
    zero_or_not_applicable_example = (
        zero_event_libraries[0] if zero_event_libraries else
        event_text(not_applicable_rows[0]) if not_applicable_rows else
        "NONE_AVAILABLE"
    )
    special_lines.extend([
        "- Proposal-side median sampling-adjusted fit reversals: "
        + (" | ".join(
            event_text(row) for row in sampling_proposal_reversal_rows)
           if sampling_proposal_reversal_rows
           else "NONE_IN_SELECTED_EVENT_LEDGER"),
        "- Separate current-side median sampling-adjusted disagreement "
        "(excluded from the proposal-side reversal set): "
        + (" | ".join(
            event_text(row) for row in sampling_current_reversal_rows)
           if sampling_current_reversal_rows
           else "NONE_IN_SELECTED_EVENT_LEDGER"),
        "- Finalized refitted-ambient reversals: "
        + (" | ".join(event_text(row) for row in refit_reversal_rows)
           if refit_reversal_rows else "NONE_IN_SELECTED_EVENT_LEDGER"),
        "- Non-finalized controlled-ambient worsened candidate identities: "
        + ("; ".join(nonfinalized_worsened)
           if nonfinalized_worsened else "NONE_IN_AVAILABLE_CONTROLLED_EVIDENCE"),
        "- Clean strongly supported example: "
        + (event_text(supported_rows[0]) if supported_rows else "NONE_AVAILABLE"),
        "- Zero-event/not-applicable example: "
        + zero_or_not_applicable_example,
    ])

    return (
        "# Identity Reconciliation Phase 3 Summary\n\n"
        f"Selected libraries: {' '.join(str(number) for number in library_numbers)}  \n"
        f"Evidence mode: {evidence_mode.upper()}  \n"
        f"ATAC: {'ATAC_NOT_REQUESTED' if evidence_mode == 'rna' else 'RNA_ATAC'}  \n"
        f"Review records present: {len(review_input)}  \n"
        f"Review records applied: {len(used_review_inputs)}  \n"
        f"Assignments changed relative to accepted Phase 2 production assignments: "
        f"{assignment_changes}\n\n"
        "## Accounting\n\n"
        f"- Canonical ledger barcodes: {len(final_cells)}\n"
        f"- Event/population rows: {len(final_events)}\n"
        f"- Actionable event-review rows: "
        f"{sum(row['review_level'] == 'EVENT_REVIEW' for row in actionable_review)}\n"
        f"- Actionable cell-exception rows: "
        f"{sum(row['review_level'] == 'CELL_EXCEPTION_REVIEW' for row in actionable_review)}\n\n"
        "## Identity evidence dispositions\n\n"
        + _final_markdown_counts(
            row.get("identity_evidence_disposition") for row in final_events
        ) + "\n\n"
        "## Mechanism dispositions\n\n"
        + _final_markdown_counts(
            row.get("mechanism_disposition") for row in final_events
        ) + "\n\n"
        "## Evidence modifiers\n\n"
        + _final_markdown_counts(modifier_values) + "\n\n"
        "## Review scope counts\n\n"
        "Event/population scope:\n\n"
        + _final_markdown_counts(row.get("review_scope") for row in final_events)
        + "\n\nCell scope:\n\n"
        + _final_markdown_counts(row.get("review_scope") for row in final_cells)
        + "\n\nActionable rows:\n\n"
        + _final_markdown_counts(
            row.get("review_level") for row in actionable_review
        ) + "\n\n"
        "## Evidence-resolution examples\n\n"
        + "\n".join(special_lines) + "\n\n"
        "The preliminary all-40 `reports/summary.md` is not authoritative for "
        "this selected-scope Phase 3 result.\n"
    )


def _final_nonfinalized_controlled_worsened(
        controlled, controlled_planned, selected_libraries,
        finalized_candidate_axis_event_keys):
    grouped = defaultdict(list)
    for (library, barcode), rows in controlled.items():
        if library not in selected_libraries:
            continue
        for row in rows:
            event_id = clean(row.get("event_id"))
            candidate = canonical_genotype(row.get("candidate_identity", ""))
            plan_key = (library, barcode, event_id, candidate)
            if (not event_id or event_id.upper() == "NA"
                    or not candidate or candidate.upper() == "NA"
                    or plan_key not in controlled_planned):
                continue
            event_key = (library, event_id, candidate)
            value = _final_float(row.get("fixed_delta_c"))
            if (event_key not in finalized_candidate_axis_event_keys
                    and math.isfinite(value)):
                grouped[event_key].append(value)
    return [
        f"{key[0]}/{key[1]}/{key[2]}"
        for key, values in sorted(
            grouped.items(),
            key=lambda item: tuple(natural_key(value) for value in item[0]),
        )
        if values and median(values) > 0
    ]


def _final_read(path):
    if not path:
        return []
    path = str(path)
    return read_tsv(path) if os.path.isfile(path) else []


def _final_merge_candidate_evidence(candidate, evidence, source):
    for field, value in evidence.items():
        if field not in candidate:
            candidate[field] = value
            continue
        prior = candidate[field]
        if type(prior) is type(value) and prior == value:
            continue
        previous = clean(prior)
        if not previous:
            candidate[field] = value
            continue
        if previous == clean(value):
            continue
        candidate[f"{source}_{field}"] = value


def _final_axis_status(axis, exclusion, current, proposal, applicable):
    warnings = set()
    if not applicable:
        return "NUCLEAR_NOT_APPLICABLE", warnings
    if exclusion:
        return "NUCLEAR_OUTSIDE_PAIR_CONTRACT", warnings
    if not axis:
        return "NUCLEAR_UNAVAILABLE", warnings
    status = clean(axis.get("candidate_axis_status")).upper()
    comparison = clean(axis.get("comparison_status_legacy")).upper()
    structural_nonseparation = (
        status == "INSUFFICIENT_CANDIDATE_SEPARATION"
        or comparison == "PANEL_NONDISCRIMINATING")
    if ((status not in {"AVAILABLE", "INSUFFICIENT_CANDIDATE_SEPARATION"}
         and not structural_nonseparation)
            or comparison in {"NO_COMMON_EVIDENCE", ""}):
        return "NUCLEAR_UNAVAILABLE", warnings
    candidate_a = canonical_genotype(axis.get("candidate_a", ""))
    candidate_b = canonical_genotype(axis.get("candidate_b", ""))
    if candidate_a != current or candidate_b != proposal:
        return "NUCLEAR_PAIR_DOES_NOT_MATCH_CURRENT_COMPARISON", warnings
    if structural_nonseparation:
        return "NUCLEAR_NONDISCRIMINATING", warnings
    direction = clean(axis.get("candidate_axis_direction")).upper()
    depth = _final_float(axis.get("discriminating_evidence_depth"))
    sites = _final_float(axis.get("n_candidate_axis_discriminating_sites"))
    if comparison == "LOW_EVIDENCE" or (math.isfinite(depth) and depth < 10) or (math.isfinite(sites) and sites < 2):
        return "NUCLEAR_PAIR_INADEQUATE", warnings
    if comparison == "NO_CANDIDATE_FITS":
        warnings.add("LEGACY_RAW_RESIDUAL_NO_CANDIDATE_FITS")
    raw_flag = clean(axis.get("raw_residual_threshold_flag")).upper()
    if raw_flag not in {"", "NA", "UNAVAILABLE", "NEITHER_ABOVE_LEGACY_THRESHOLD"}:
        warnings.add("RAW_RESIDUAL_THRESHOLD_WARNING=" + raw_flag)
    unstable = (
        clean(axis.get("candidate_axis_fold_direction_stability_status")).upper()
        in {"DIRECTION_CHANGED_OR_TIED", "FOLD_RECONSTRUCTION_MISMATCH"}
        or clean(axis.get("candidate_axis_direction_preserved_without_top_primary_unit")).upper()
        == "FALSE"
        or clean(axis.get("candidate_axis_direction_preserved_without_top_five_primary_units")).upper()
        == "FALSE"
    )
    if unstable:
        return "NUCLEAR_UNSTABLE", warnings
    a_excess = _final_float(axis.get("candidate_a_excess_brier_mean"))
    b_excess = _final_float(axis.get("candidate_b_excess_brier_mean"))
    if math.isfinite(a_excess) and math.isfinite(b_excess) and a_excess != b_excess:
        adjusted = "ORIGINAL_SIDE" if a_excess < b_excess else "PROPOSAL_SIDE"
        if adjusted != direction:
            warnings.add("SAMPLING_ADJUSTED_BRIER_DIRECTION_DISAGREEMENT")
    if direction == "PROPOSAL_SIDE":
        return "NUCLEAR_SUPPORTS_PROPOSAL", warnings
    if direction == "ORIGINAL_SIDE":
        return "NUCLEAR_SUPPORTS_CURRENT", warnings
    if direction == "TIE":
        return "NUCLEAR_NONDISCRIMINATING", warnings
    return "NUCLEAR_UNAVAILABLE", warnings


def _final_inferred_ploidy(genotype):
    n_components = len(donor_components(genotype))
    if n_components == 1:
        return "DIPLOID"
    if n_components == 2:
        return "TETRAPLOID"
    if n_components >= 3:
        return "UNRESOLVED_MULTIPLET"
    return "UNAVAILABLE"


def _final_ploidy_status(preliminary, current, proposal, nn_confidence):
    if not proposal or proposal == current:
        return "NOT_APPLICABLE"
    current_state = (
        clean(preliminary.get("current_ploidy"))
        or _final_inferred_ploidy(current))
    proposal_state = (
        clean(preliminary.get("proposed_biological_ploidy"))
        or _final_inferred_ploidy(proposal))
    if current_state.upper() == proposal_state.upper():
        return "NOT_APPLICABLE"
    if len(donor_components(proposal)) == 2 and preliminary.get("occupancy_resolution_status") == EMPIRICAL_FUSION:
        return "SUPPORTS_PROPOSAL"
    if nn_supported_ploidy(preliminary, nn_confidence) != "TETRAPLOID":
        return "UNINFORMATIVE"
    if "TETRAPLOID" in proposal_state.upper():
        return "SUPPORTS_PROPOSAL"
    if "TETRAPLOID" in current_state.upper():
        return "SUPPORTS_CURRENT"
    return "UNINFORMATIVE"


def _final_review_digest(parts):
    import hashlib
    payload = json.dumps(parts, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _verify_review_subject(record, current, proposal, evidence, target):
    if not record:
        return
    if (record["current"], record["proposal"], record["evidence"]) != (current, proposal, evidence):
        raise ValueError(f"Stale or mismatched review for {target}. Confirm it against the current endpoints and evidence.")


def _final_review_input(path):
    if not path:
        return {}
    if not os.path.isfile(path):
        raise FileNotFoundError(f"review input does not exist: {path}")
    rows = read_tsv(path)
    out = {}
    for row in rows:
        library = _final_library(row.get("library"))
        target = (clean(row.get("barcode_or_event_id")) or
                  clean(row.get("event_id") if row.get("review_level") == "EVENT_REVIEW" else row.get("barcode")))
        disposition = clean(row.get("review_disposition")).upper()
        if not library or not target or disposition not in FINAL_REVIEW_DISPOSITIONS:
            raise ValueError("review input has an invalid library, target, or disposition")
        key = (library, target)
        if key in out:
            raise ValueError(f"duplicate review input target: {library}/{target}")
        current = canonical_genotype(row.get("comparison_current_assignment") or row.get("current_assignment") or "")
        proposal = canonical_genotype(row.get("nominated_proposal") or row.get("proposed_assignment") or "")
        evidence = clean(row.get("review_evidence_sha256"))
        bound_endpoints = (any(field in row for field in ("comparison_current_assignment", "current_assignment"))
                           and any(field in row for field in ("nominated_proposal", "proposed_assignment")))
        if not bound_endpoints or not re.fullmatch(r"[0-9a-f]{64}", evidence):
            raise ValueError(f"Unbound review for {library}/{target}. Use the current review row, endpoints and review_evidence_sha256.")
        out[key] = {
            "disposition": disposition, "current": current, "proposal": proposal, "evidence": evidence,
            "rationale": clean(row.get("rationale") or row.get("review_rationale")),
        }
    return out


def _final_demux_warning_rows(path):
    warnings = {}
    if not path or not os.path.isfile(path):
        return warnings, "UNAVAILABLE"
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = set(reader.fieldnames or ())
        if "maximin_score" not in fields or not ({"barcode", "cell"} & fields):
            return warnings, "UNAVAILABLE"
        for row in reader:
            barcode = clean(row.get("barcode") or row.get("cell"))
            score = _final_float(row.get("maximin_score"))
            if barcode and math.isfinite(score) and score <= 0:
                winner = canonical_genotype(
                    row.get("assignment", "")
                    or row.get("maximin_winner", ""))
                warnings[barcode] = (
                    "UPSTREAM_B041_NONPOSITIVE_MAXIMIN"
                    if "B041" in donor_components(winner) else
                    "UPSTREAM_ACTIVE_NONPOSITIVE_MAXIMIN"
                )
    return warnings, "AVAILABLE"


def _final_controlled_ambient(root):
    root = Path(root) if root else None
    if root:
        from controlled_ambient_evidence import require_generation
        data = require_generation(root)
    rows = _final_read(data / "ambient_swap_cell_contrasts.tsv.gz") if root else []
    planned_rows = _final_read(data / "ambient_swap_candidate_cells.tsv") if root else []
    applicability = _final_read(data / "ambient_swap_library_applicability.tsv") if root else []
    profile_by_library = {
        _final_library(row.get("library")): _final_na(row.get("plan_fingerprint"))
        for row in applicability
    }
    indexed = defaultdict(list)
    for row in rows:
        indexed[(_final_library(row.get("library")), clean(row.get("barcode")))].append(row)
    planned = {
        (
            _final_library(row.get("library")), clean(row.get("barcode")),
            clean(row.get("event_id")),
            canonical_genotype(row.get("candidate_identity", "")),
        )
        for row in planned_rows
        if clean(row.get("barcode")) and clean(row.get("event_id"))
        and canonical_genotype(row.get("candidate_identity", ""))
    }
    return indexed, profile_by_library, planned


def _final_four_arm_ambient(root):
    root = Path(root) if root else None
    # Pin the published generation for all three reads, even if a new one is published.
    data = (root if root and (root / "reconciliation_numeric_receipt.json").is_file() else root / "data").resolve(strict=True) if root else None
    if root:
        receipt_path = data / "reconciliation_numeric_receipt.json"
        try:
            receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
            from ambient_fit_receipt import FOUR_ARM_NUMERIC_VERSION
            if receipt["schema_version"] != 1 or receipt.get("method") != FOUR_ARM_NUMERIC_VERSION:
                raise ValueError("unknown numerical receipt schema")
            for name in ("reconciliation_planned_contrast_cells.tsv", "reconciliation_planned_contrasts.tsv",
                         "reconciliation_exact_donor_burden.tsv", "reconciliation_diagnostics.tsv"):
                from identity_release_receipts import fingerprint
                if receipt["outputs"][name] != fingerprint(data / name):
                    raise ValueError(f"published numerical evidence changed: {name}")
        except (OSError, ValueError, TypeError, KeyError) as exc:
            raise ValueError(f"Invalid published four-arm numerical evidence at {data}: {exc}") from exc
    contrasts = _final_read(data / "reconciliation_planned_contrast_cells.tsv") if data else []
    summaries = _final_read(data / "reconciliation_planned_contrasts.tsv") if data else []
    burdens = _final_read(data / "reconciliation_exact_donor_burden.tsv") if data else []
    pivot = defaultdict(dict)
    strata = {}
    for row in contrasts:
        key = (_final_library(row.get("library")), clean(row.get("barcode")))
        name = clean(row.get("contrast"))
        pivot[key][name] = row
        strata[key] = clean(row.get("stratum")) or "full_library"
    summary_index = defaultdict(list)
    for row in summaries:
        summary_index[_final_library(row.get("library"))].append(row)
    burden_index = defaultdict(list)
    for row in burdens:
        burden_index[_final_library(row.get("library"))].append(row)
    return pivot, strata, summary_index, burden_index


def _final_four_arm_fields(library, barcode, event_bearing, pivot, strata,
                           summaries, burdens):
    key = (library, barcode)
    comparisons = pivot.get(key, {})
    roster = comparisons.get("roster_effect_demux", {})
    assignment = comparisons.get("assignment_effect_augmented", {})
    replacement = comparisons.get("replacement_sensitivity", {})
    combined = comparisons.get("combined_production_change", {})
    arm_a = roster.get("left_rate") or combined.get("left_rate")
    arm_b = roster.get("right_rate") or assignment.get("left_rate")
    arm_c = assignment.get("right_rate") or replacement.get("left_rate") or combined.get("right_rate")
    arm_d = replacement.get("right_rate")
    production_arm = "C" if event_bearing else "A"
    production_c = arm_c if production_arm == "C" else arm_a
    population = strata.get(key, "full_library")
    matching_burdens = [
        row for row in burdens.get(library, [])
        if clean(row.get("arm")) == production_arm
        and clean(row.get("population")) in {population, "full_library"}
    ]
    preferred_population = population if any(
        clean(row.get("population")) == population for row in matching_burdens
    ) else "full_library"
    burden_text = ";".join(
        f"{clean(row.get('source_label'))}={_final_na(row.get('mean_exact_contam_burden'))}"
        for row in sorted(matching_burdens, key=lambda item: natural_key(clean(item.get("source_label"))))
        if clean(row.get("population")) == preferred_population
    ) or "NA"
    background_text = ";".join(
        f"{clean(row.get('contrast'))}:n={_final_na(row.get('n_common'))},mean={_final_na(row.get('mean_delta'))},median={_final_na(row.get('median_delta'))}"
        for row in sorted(summaries.get(library, []), key=lambda item: natural_key(clean(item.get("contrast"))))
        if clean(row.get("population")) == "background"
    ) or "NA"
    required = {"roster_effect_demux", "assignment_effect_augmented", "combined_production_change"}
    if not event_bearing:
        status = "NOT_APPLICABLE_ZERO_EVENT"
    elif not comparisons:
        status = "PLANNED_CELL_MISSING_FROM_ALL_RECONCILIATION_ARMS"
    elif not any(math.isfinite(_final_float(x)) for x in (arm_a, arm_b, arm_c, arm_d)):
        status = "ALL_RECONCILIATION_ARM_FITS_UNAVAILABLE"
    elif (not required <= set(comparisons) or
          any(not math.isfinite(_final_float(row.get("right_minus_left"))) for row in comparisons.values())):
        status = "PARTIALLY_PAIRED_RECONCILIATION_ARMS"
    elif replacement:
        status = "PAIRED_A_B_C_D"
    else:
        status = "PAIRED_A_B_C_D_NOT_APPLICABLE"
    return {
        "ambient_arm_a_c": _final_na(arm_a),
        "ambient_arm_b_c": _final_na(arm_b),
        "ambient_arm_c_c": _final_na(arm_c),
        "ambient_arm_d_c": _final_na(arm_d),
        "ambient_roster_effect_b_minus_a": _final_na(roster.get("right_minus_left")),
        "ambient_assignment_effect_c_minus_b": _final_na(assignment.get("right_minus_left")),
        "ambient_replacement_effect_d_minus_c": _final_na(replacement.get("right_minus_left")),
        "ambient_combined_augmented_c_minus_a": _final_na(combined.get("right_minus_left")),
        "ambient_production_arm": production_arm,
        "ambient_production_c": _final_na(production_c),
        "ambient_production_minus_original_c": _final_na(
            combined.get("right_minus_left") if production_arm == "C"
            else 0 if math.isfinite(_final_float(arm_a)) else "NA"),
        "ambient_exact_donor_burden_fields": burden_text,
        "ambient_background_shift_fields": background_text,
        "ambient_evaluation_status": status,
    }


def finalize_main():
    args = finalize_parse_args()
    # Share the assessment writer's aggregate lock from the first ledger read
    # through publication; duplicate launches cannot mix final generations.
    from final_identity_assessment import owned_lock
    with ExitStack() as locks:
        # The preliminary input must also remain one complete generation while
        # joining it; a duplicate reconcile launch uses this same source lock.
        locks.enter_context(owned_lock(args.decisions_root, "reconcile"))
        locks.enter_context(owned_lock(args.output_root))
        from identity_release_receipts import (RECEIPT, input_contract, release_stage, require_current_final,
                                               set_stage_source, validate_final_exports, repair_final_links, final_outputs_current)
        public = Path(args.output_root).absolute()
        numbers = parse_library_spec(args.libraries)
        pin = args.expected_release_sha256
        threshold = args.nn_homotypic_threshold
        if threshold is not None:
            _validated_nn_threshold(threshold)
        if pin and not args.checkpoint_only:
            raise ValueError("--expected-release-sha256 requires --checkpoint-only")
        if args.release_validation_spec and not pin:
            raise ValueError("--release-validation-spec requires a pinned checkpoint replay")
        if pin:
            receipt = public / ".identity_releases" / "current" / "aggregate" / RECEIPT
            if sha256_file(str(receipt)) != pin:
                raise ValueError("Published identity release changed since replay was planned")
        repaired = repair_final_links(public)
        if repaired and not args.checkpoint_only and final_outputs_current(
                public.parent, numbers, args.evidence_mode, candidate_axis_root=args.candidate_axis_root,
                four_arm_root=args.four_arm_root, frozen_ambient_root=args.frozen_ambient_root,
                review_input=args.review_input, auto_apply=args.auto_apply, copy_controls=args.copy_controls,
                demux_root=args.demux_root, candidate_root=args.candidate_root):
            print("Restored public identity exports from the current verified generation", flush=True)
            return 0
        _protect_broader_ledger(public / "identity_reconciliation_final_cells.tsv.gz",
                              {f"lib{n}" for n in numbers})
        from identity_release_receipts import copy_control_binding
        selected_copy = copy_control_binding(args.copy_controls, expected_sha=args.copy_controls_sha256)
        if args.checkpoint_only:
            prior_release = require_current_final(public)
            old = prior_release["source"]
            previous_copy = old.get("copy_controls")
            if selected_copy is None:
                selected_copy = previous_copy
            args.previous_copy_libraries = tuple((previous_copy or {}).get("libraries", {}))
            # The receipt is small. Pin exactly the same published generation
            # under the same lock as its validation, replay and publication.
            predecessor = pin or sha256_file(str(public / RECEIPT))
            args.replay_source_aggregate = (public / ".identity_releases/current").resolve(strict=True) / "aggregate"
            if (old["libraries"] != sorted(numbers) or old["mode"] != args.evidence_mode or
                    str(Path(args.decisions_root).absolute() / "reconciliation_manifest.json") not in old["files"]):
                raise ValueError("Checkpoint scope or decision root differs. Rebuild final evidence.")
            if args.candidate_root and not any(
                    str(Path(args.candidate_root).absolute() / f"lib{n}.identity_candidate_audit.tsv.gz") in old["files"] for n in numbers):
                raise ValueError("Checkpoint candidate root differs")
            if not all(str(Path(demux_prefix(args.demux_root,n)+".assignments").absolute()) in old["files"] for n in numbers):
                raise ValueError("Checkpoint demux root differs")
            auto_apply = old["auto_apply"] if args.auto_apply is None else args.auto_apply
            from identity_release_receipts import replay_source_contract
            if args.donor_repair_scope and not pin:
                raise ValueError("Targeted donor measurements require their pinned source release")
            repair_scope = args.donor_repair_scope = args.donor_repair_scope or old.get("donor_repair_scope")
            from identity_targeted_requests import current_inventory, published_layers, targeted_release_files, VERSION as INVENTORY_VERSION
            if (pin and old.get("donor_release_method") == FINAL_SCHEMA_VERSION and old.get("direct_comparison_applied") is True
                    and selected_copy == previous_copy
                    and (not repair_scope or current_inventory(old))
                    and auto_apply == old["auto_apply"]
                    and (threshold is None or threshold == old.get("release_nn_tetraploid_min"))):
                print("The pinned release already has the current donor policy", flush=True)
                return 0
            if (pin and old.get("donor_release_method") in CAPTURE_DONOR_RELEASE_SCHEMAS
                    and not (args.replay_source_aggregate / "final_identity_assessment_inputs.json").is_file()):
                raise ValueError("This release has no completed all-cell assessment with saved donor comparisons.")
            contract = replay_source_contract(old, FINAL_SCHEMA_VERSION, auto_apply, predecessor)
            if repair_scope:
                args.donor_repair_identity_root = public.parent
                layers = list(published_layers(public.parent, old))
                add_layer = not current_inventory(old)
                if add_layer:
                    repair_files = targeted_release_files(public.parent, predecessor, repair_scope)
                    layers.append([predecessor, INVENTORY_VERSION])
                    contract["files"] = {**old["files"], **repair_files}
                    contract["donor_repair_files"] = sorted(set(old.get("donor_repair_files", ())) | repair_files.keys())
                contract["donor_repair_scope"] = repair_scope
                contract["donor_repair_source"] = layers[-1][0]
                contract["donor_repair_layers"] = layers
                # Earlier publications lack the current copy-state adjudication even
                # where the underlying donor measurements and endpoints are unchanged.
                args.reuse_published_direct = bool(
                    pin and args.release_validation_spec and not add_layer
                    and not selected_copy and not previous_copy
                    and repair_scope == old.get("donor_repair_scope")
                    and old.get("donor_release_method") == FINAL_SCHEMA_VERSION
                    and old.get("direct_comparison_applied") is True
                    and all(f"aggregate/lib{n}.final_identity_assessment.tsv.gz" in prior_release["products"]
                            for n in numbers))
            # The measurements come from the previous release; record the code
            # generating this publication, including helpers added since then.
            from identity_release_receipts import RELEASE_RULE_FILES
            contract["files"] = dict(contract["files"])
            for name in RELEASE_RULE_FILES:
                path = str(Path(__file__).absolute().with_name(name))
                contract["files"][path] = sha256_file(path)
            contract.pop("direct_comparison_applied", None)
            args.release_policy_only_replay = bool(pin and old.get("donor_release_method") in POLICY_REPLAY_SCHEMAS)
            contract["release_policy_only_replay"] = args.release_policy_only_replay
            if threshold is None and old.get("release_nn_tetraploid_min") is not None:
                threshold = args.nn_homotypic_threshold = _validated_nn_threshold(old["release_nn_tetraploid_min"])
        else:
            contract = input_contract(args.decisions_root, numbers, args.evidence_mode,
                args.demux_root, args.candidate_root, candidate_axis_root=args.candidate_axis_root,
                frozen_ambient_root=args.frozen_ambient_root, four_arm_root=args.four_arm_root,
                review_input=args.review_input, auto_apply=args.auto_apply)
            for label, option in (("axis", "candidate_axis_root"), ("controlled", "frozen_ambient_root"),
                                  ("four_arm", "four_arm_root")):
                members = contract["branches"][label]
                if members:
                    setattr(args, option, str(Path(next(iter(members))).parent))
        args.release_copy_controls = (selected_copy or {}).get("libraries", {})
        if selected_copy:
            contract["copy_controls"] = selected_copy
        if threshold is not None:
            contract["release_nn_tetraploid_min"] = threshold
        if not args.figure_root:
            args.figure_root = str(public.parent / "plots")
        args.replay_assessment_figure_present = (Path(args.figure_root) / "A8_final_identity_assessment.png").is_file()
        scratch = os.environ.get("SLURM_TMPDIR") or str(public)
        publish_options = {}
        if args.release_validation_spec:
            from identity_release_replay import validate_staged
            publish_options["before_publish"] = lambda generation: validate_staged(generation, args.release_validation_spec)
        with release_stage(public, inherit=args.checkpoint_only, decisions_root=args.decisions_root, **publish_options) as stage:
            args.output_root = str(stage)
            if args.checkpoint_only and args.release_policy_only_replay:
                from identity_release_replay import preserve_prior_release
                preserve_prior_release(stage, predecessor)
            if args.release_validation_spec:
                args.figure_root = str(stage.parent / "release_figures")
            with TemporaryDirectory(prefix=".finalize.", dir=scratch) as work:
                result = _finalize_main(args, Path(work))
            if getattr(args, "direct_replay_evaluated", False):
                contract["direct_comparison_applied"] = True
            elif pin and old.get("donor_release_method") in CAPTURE_DONOR_RELEASE_SCHEMAS:
                raise ValueError("No saved donor comparison could be verified for the selected release")
            validate_final_exports(stage, numbers)
            set_stage_source(stage, contract)
        return result


def _finalize_capture(number, *, args, work, population_context, cultures=None, axis_by_cell, exclusion_by_cell, axis_fields,
                      event_bearing, controlled, frozen_profile_by_library, controlled_planned,
                      four_pivot, four_strata, four_summaries, four_burdens, review_input,
                      exchange_by_library, amendment_by_key):
    """Join one capture's cells and evidence, and spool its candidate audit in capture order."""
    library = f"lib{number}"
    started = monotonic()
    print(f"FINALIZE {library} evidence joins started", flush=True)
    decisions_root = Path(args.decisions_root)
    candidate_root = Path(args.candidate_root)
    prefix = demux_prefix(args.demux_root, number)
    demux = read_assignments(prefix + ".assignments")
    diagnostic_path = prefix + ".diagnostics.gz"
    (demux_warnings, demux_warning_provenance) = (
        _final_demux_warning_rows(diagnostic_path))
    decision_path = decisions_root / f"{library}.reconciled_cells.tsv.gz"
    rows = _final_read(decision_path)
    from identity_release_receipts import check_source_schema
    check_source_schema(decision_path)
    indexed = {}
    for row in rows:
        barcode = clean(row.get("barcode"))
        if not barcode or barcode in indexed:
            raise ValueError(f"{library} preliminary decision table has a blank or duplicate barcode")
        indexed[barcode] = row
    if set(indexed) != set(demux):
        missing = sorted(set(demux) - set(indexed), key=natural_key)
        extra = sorted(set(indexed) - set(demux), key=natural_key)
        raise ValueError(
            f"{library} preliminary/demux barcode accounting mismatch; "
            f"missing={missing[:10]} extra={extra[:10]}"
        )
    candidate_rows = _final_read(candidate_root / f"{library}.identity_candidate_audit.tsv.gz")
    identity_root = decisions_root.parent
    from identity_release_receipts import assay_evidence_roots
    assay_dirs = assay_evidence_roots(decisions_root)
    evidence_sources = [
        ("nuclear", assay_dirs["nuclear"] /
         f"{library}.identity_hypothesis_scores.tsv.gz"),
        ("rna_fit", assay_dirs["nuclear"] / f"{library}.ambient_candidate_fits.tsv"),
        ("mt", assay_dirs["mt"] /
         f"{library}.mt_identity_scores.tsv.gz"),
    ]
    if args.evidence_mode == "rna-atac":
        evidence_sources.append((
            "atac", assay_dirs["atac"] /
            f"{library}.atac_identity_scores.tsv.gz"))
    targets = defaultdict(list)
    for row in candidate_rows:
        key = clean(row.get("barcode")), clean(row.get("hypothesis_id"))
        if all(key):
            targets[key].append(row)
    # Preserve source precedence and validate every evidence key, including
    # records absent from the audit. Only candidate rows survive the join.
    barcode_index = _assay_barcode_index(demux, library)
    for source, path in evidence_sources:
        seen = set()
        for evidence in iter_tsv(str(path)) if path.is_file() else ():
            barcode = clean(evidence.get("barcode"))
            if source == "atac":
                barcode = barcode_index.get(_assay_barcode_key(barcode, library))
            key = barcode, clean(evidence.get("hypothesis_id"))
            if not all(key):
                continue
            if key in seen:
                raise ValueError(
                    f"{library} {source} candidate evidence has a duplicate "
                    f"barcode/hypothesis key: {key[0]}/{key[1]}")
            seen.add(key)
            for candidate in targets.get(key, ()):
                expected = canonical_genotype(candidate.get("candidate_canonical") or candidate.get("donor_genotype"))
                observed = canonical_genotype(evidence.get("donor_genotype"))
                if source != "mt" and observed and expected and expected != observed:
                    raise ValueError(f"{library}/{key}: {source} candidate identity mismatch")
                if source == "rna_fit":
                    for field in ("log_likelihood", "fit_status", "model_version", "profile_id", "contamination_fraction"):
                        candidate["rna_fitted_" + field] = evidence.get(field, "NA")
                else:
                    _final_merge_candidate_evidence(candidate, evidence, source)
                    if source == "nuclear":
                        candidate["rna_raw_log_likelihood"] = evidence.get("log_likelihood", evidence.get("nuclear_log_likelihood", "NA"))
    candidate_folds = fold_map(str(
        assay_dirs["nuclear"] / f"{library}.identity_site_fold_scores.tsv.gz"))
    for key, fold in candidate_folds.items():
        for candidate in targets.get(key, ()):
            _final_merge_candidate_evidence(candidate, fold, "nuclear_fold")
    candidate_audit_fields = list(dict.fromkeys(chain.from_iterable(candidate_rows)))
    all_candidate_audit = candidate_rows
    del targets, seen, candidate_folds, rows
    selected_axis = {}
    selected_exclusion = {}
    used_review_inputs = set()
    # One digest binds the decided capture (including marker/source annotations).
    # Equivalent replays of these same files can reuse a signed review.
    decision_generation = _final_review_digest([
        sha256_file(str(decision_path)), sha256_file(str(decisions_root / "reconciliation_manifest.json")),
        args.evidence_mode, POLICY_VERSION,
    ])
    final_cells = []
    legacy_challenger_evidence = None
    replay_records = []
    manifest = json.loads((decisions_root / "reconciliation_manifest.json").read_text())
    nn_confidence = getattr(args, "nn_homotypic_threshold", None)
    if nn_confidence is None:
        nn_confidence = published_nn_confidence(manifest)
    local_meta = metadata_map(_decision_roster_root(manifest)).get(library, {})
    if cultures is None:
        cultures = _replay_culture_context(_decision_roster_root(manifest), manifest, [library], require_recorded=False)
    lookup = origin_lookup(cultures, library)
    source_method_current = manifest.get("final_donor_occupancy_method") in CAPTURE_DONOR_RELEASE_SCHEMAS
    for barcode in sorted(demux, key=natural_key):
        preliminary = indexed[barcode]
        demux_raw = clean(demux[barcode].get("assignment"))
        original = canonical_genotype(
            preliminary.get("original_demux_assignment", ""))
        if original != canonical_genotype(demux_raw):
            raise ValueError(
                f"{library}/{barcode} immutable demux assignment mismatch")
        refined = canonical_genotype(
            preliminary.get("current_refined_assignment", ""))
        current = refined or original
        proposal = canonical_genotype(
            preliminary.get("proposed_donor_genotype", ""))
        event_id = clean(preliminary.get("event_id"))
        action = clean(preliminary.get("final_action")).upper()
        prelim_applied = _final_bool(preliminary.get("reassignment_applied"))
        prelim_production = canonical_genotype(
            preliminary.get("reconciled_donor_genotype", "")) or current
        action_class = reconciliation_action_class(action)
        active_proposal = bool(
            proposal and proposal != current
            and action_class in {"CHANGE", "REVIEW", "OCCUPANCY", "UNKNOWN"})

        available_axis = axis_by_cell.get((library, barcode), [])
        matching_axis = [
            row for row in available_axis
            if (not event_id or clean(row.get("selected_supported_event_id")) == event_id)
            and (not proposal or canonical_genotype(row.get("candidate_b", "")) == proposal)
        ]
        axis = sorted(
            matching_axis,
            key=lambda row: natural_key(clean(row.get("score_pair_id"))))[0] \
            if matching_axis else {}
        available_exclusions = exclusion_by_cell.get((library, barcode), [])
        matching_exclusions = [
            row for row in available_exclusions
            if (not event_id or clean(row.get("selected_supported_event_id")) == event_id)
            and (not proposal or canonical_genotype(
                row.get("selected_supported_event_proposal", "")) == proposal)
        ]
        exclusion = sorted(
            matching_exclusions,
            key=lambda row: natural_key(clean(row.get("exclusion_reason"))))[0] \
            if matching_exclusions else {}
        selected_axis[(library, barcode)] = axis
        selected_exclusion[(library, barcode)] = exclusion
        nuclear_status, nuclear_warnings = _final_axis_status(
            axis, exclusion, current, proposal,
            active_proposal and bool(event_id),
        )
        if len(available_axis) > 1:
            nuclear_warnings.add("MULTIPLE_CANDIDATE_AXIS_ROWS")
        if demux_warnings.get(barcode):
            nuclear_warnings.add(demux_warnings[barcode])

        axis_a = canonical_genotype(axis.get("candidate_a", ""))
        axis_b = canonical_genotype(axis.get("candidate_b", ""))
        if axis_a or axis_b:
            relationship = ";".join((
                "A=CURRENT" if axis_a == current else
                "A=ORIGINAL_DEMUX" if axis_a == original else "A=OTHER",
                "B=PROPOSAL" if axis_b == proposal else "B=OTHER",
            ))
        else:
            relationship = "NOT_APPLICABLE" if not active_proposal else "NO_EMITTED_PAIR"

        frozen_candidates = controlled.get((library, barcode), [])
        frozen_matching = [
            row for row in frozen_candidates
            if (not event_id or clean(row.get("event_id")) == event_id)
            and (not proposal or canonical_genotype(row.get("candidate_identity", "")) == proposal)
        ]
        frozen = sorted(
            frozen_matching,
            key=lambda row: natural_key(clean(row.get("condition"))))[0] \
            if frozen_matching else {}
        if len(frozen_matching) > 1:
            raise ValueError(f"Multiple controlled pairs or conditions for {library}/{barcode}/{event_id}; select the intended condition")
        frozen_plan_key = (library, barcode, event_id, proposal)
        if not active_proposal:
            frozen_status = "NOT_APPLICABLE"
        elif frozen:
            frozen_current = canonical_genotype(frozen.get("original_identity", ""))
            frozen_proposal = canonical_genotype(frozen.get("candidate_identity", ""))
            frozen_status = (
                "PAIRED_FIXED_PROFILE_FIT_NOT_EMITTED"
                if frozen_current == current and frozen_proposal == proposal else
                "PAIRED_ENDPOINTS_DO_NOT_MATCH_CURRENT_COMPARISON"
            )
        elif frozen_plan_key in controlled_planned:
            frozen_status = "PLANNED_NOT_EMITTED"
        else:
            frozen_status = "NOT_PLANNED_OR_NOT_APPLICABLE"
        # A fixed/refitted vote is defined only for the planned, matched donor swap.
        matched = (frozen_plan_key in controlled_planned and active_proposal and frozen
                   and canonical_genotype(frozen.get("original_identity")) == current
                   and canonical_genotype(frozen.get("candidate_identity")) == proposal)
        paired = frozen if matched else {}
        if matched:
            frozen_status = ("PAIRED_FIXED_PROFILE" if math.isfinite(_final_float(paired.get("fixed_delta_c")))
                             else "PLANNED_FIXED_PAIR_UNAVAILABLE")
        frozen_fields = {
            "ambient_frozen_current_c": _final_na(paired.get("fixed_original_c")),
            "ambient_frozen_proposal_c": _final_na(paired.get("fixed_proposed_c")),
            "ambient_frozen_proposal_minus_current_c": _final_na(paired.get("fixed_delta_c")),
            "ambient_matched_refit_proposal_minus_current_c": _final_na(paired.get("joint_delta_c")),
            "ambient_frozen_current_fit": "NA",
            "ambient_frozen_proposal_fit": "NA",
            "ambient_frozen_fit_delta": "NA",
            "ambient_frozen_current_exact_candidate_burden": "NA",
            "ambient_frozen_proposal_exact_candidate_burden": "NA",
            "ambient_frozen_profile_id": frozen_profile_by_library.get(library, "NA"),
            "ambient_frozen_evaluation_status": frozen_status,
        }
        # A refresh can change the cells defining a fitted ambient population.
        # Old rates or cohort summaries then refer to a different experiment.
        four_fields = _final_four_arm_fields(
            library, barcode, library in event_bearing, four_pivot,
            four_strata, four_summaries, four_burdens)
        if library in getattr(args, "refresh_changed_ambient_scope", ()):
            frozen_fields = {key: "NA" for key in frozen_fields}
            frozen_fields["ambient_frozen_evaluation_status"] = "REFRESHED_INPUT_POPULATION_DIFFERS"
            # Arm A always uses the unchanged original demux assignment,
            # original donor roster and demux LLR weights. Arm B/C/D, their
            # contrasts and cohort summaries depend on the refreshed capture.
            original_rate = four_fields["ambient_arm_a_c"]
            production_arm = four_fields["ambient_production_arm"]
            four_fields = {key: "NA" for key in four_fields}
            four_fields.update(ambient_arm_a_c=original_rate, ambient_production_arm=production_arm,
                               ambient_evaluation_status="REFRESHED_INPUT_POPULATION_DIFFERS")
            if production_arm == "A" and math.isfinite(_final_float(original_rate)):
                four_fields.update(ambient_production_c=original_rate, ambient_production_minus_original_c="0")

        ploidy_status = _final_ploidy_status(
            preliminary, current, proposal, nn_confidence)
        occupancy = clean(preliminary.get("occupancy_resolution_status")) or "NOT_APPLICABLE"
        technical_state = clean(preliminary.get("competing_technical_state"))
        if (not technical_state and
                clean(preliminary.get("proposed_droplet_state")) ==
                "TECHNICAL_MULTIPLET_CANDIDATE"):
            technical_state = (
                clean(preliminary.get("proposed_droplet_constituents"))
                or "TECHNICAL_MULTIPLET_CANDIDATE")
        technical_state = technical_state or "NOT_APPLICABLE"

        review_reasons = set()
        if active_proposal and nuclear_status in {
                "NUCLEAR_SUPPORTS_CURRENT", "NUCLEAR_UNSTABLE",
                "NUCLEAR_NONDISCRIMINATING", "NUCLEAR_PAIR_INADEQUATE",
                "NUCLEAR_PAIR_DOES_NOT_MATCH_CURRENT_COMPARISON",
                "NUCLEAR_OUTSIDE_PAIR_CONTRACT", "NUCLEAR_UNAVAILABLE"}:
            review_reasons.add(nuclear_status)
        if active_proposal and ploidy_status in {"UNAVAILABLE", "CONFLICTED", "SUPPORTS_CURRENT"}:
            review_reasons.add("PLOIDY_" + ploidy_status)
        if "UNRESOLVED" in occupancy or "AMBIG" in occupancy:
            review_reasons.add("OCCUPANCY_" + occupancy)
        if technical_state != "NOT_APPLICABLE" or _final_bool(
                preliminary.get("explicit_multiplet_evidence")):
            review_reasons.add("TECHNICAL_MIXTURE_OR_MULTIPLET")
        mt_status = clean(preliminary.get("mt_alternative_status")) or "MISSING"
        if active_proposal and mt_status in {"SUPPORTS_CURRENT", "CONTRADICTS"}:
            review_reasons.add("MITOCHONDRIAL_" + mt_status)
        uid_status = clean(preliminary.get("uid_resolution_status")) or "UNAVAILABLE"
        if any(token in uid_status for token in ("CONFLICT", "MISSING")):
            review_reasons.add("METADATA_UID_" + uid_status)
        upstream_warning = demux_warnings.get(barcode)
        if upstream_warning:
            review_reasons.add(upstream_warning)
        event_class = clean(preliminary.get("event_class"))
        if active_proposal and (
                "UNRESOLVED" in event_class
                or clean(preliminary.get("event_confidence")) in {"INSUFFICIENT", "SUGGESTIVE"}):
            review_reasons.add("EVENT_MECHANISM_REQUIRES_REVIEW")
        library_exchange_status = _final_set(exchange_by_library.get(library, [])) or "NONE"
        if active_proposal and any(token in library_exchange_status for token in (
                "PARTIAL_RECIPROCAL", "UNRESOLVED", "ROSTER_EQUIVALENT")):
            review_reasons.add("LIBRARY_EXCHANGE_AMBIGUITY")
        frozen_delta = _final_float(frozen_fields[
            "ambient_frozen_proposal_minus_current_c"])
        refit_delta = _final_float(frozen_fields[
            "ambient_matched_refit_proposal_minus_current_c"])
        if (math.isfinite(frozen_delta) and math.isfinite(refit_delta)
                and frozen_delta != 0 and refit_delta != 0
                and (frozen_delta < 0) != (refit_delta < 0)):
            review_reasons.add(
                "AMBIENT_CONTROLLED_REFITTED_DIRECTION_CONFLICT")

        if not active_proposal:
            recommendation = "NOT_APPLICABLE"
            interpreted = current
            recommendation_basis = "NO_ACTIVE_RECONCILIATION_PROPOSAL"
        elif prelim_applied or action in {"REASSIGN_GENOTYPE", "RECLASSIFY_PLOIDY"}:
            recommendation = "USE_PROPOSAL"
            interpreted = proposal
            recommendation_basis = "PRELIMINARY_RECONCILIATION_ACTION"
        elif action == "KEEP":
            recommendation = "USE_CURRENT"
            interpreted = current
            recommendation_basis = "PRELIMINARY_RECONCILIATION_KEEP"
        else:
            recommendation = "UNRESOLVED"
            interpreted = "UNRESOLVED"
            recommendation_basis = "PRELIMINARY_RECONCILIATION_REVIEW"

        cell_review_key = (library, barcode)
        event_review_key = (library, event_id) if event_id else None
        review_evidence = _final_review_digest([
            decision_generation, library, barcode, current, proposal, event_id, demux[barcode],
            axis, exclusion, frozen_fields, four_fields, library_exchange_status, upstream_warning,
            amendment_by_key.get((library, proposal), []), nuclear_status, sorted(nuclear_warnings),
        ])
        cell_review = review_input.get(cell_review_key, {})
        _verify_review_subject(cell_review, current, proposal, review_evidence, cell_review_key)
        event_review = review_input.get(event_review_key, {}) if event_review_key else {}
        if cell_review:
            used_review_inputs.add(cell_review_key)
        if event_review:
            used_review_inputs.add(event_review_key)
        review = review_input.get(cell_review_key, {})
        review_record_scope = "CELL" if review else "NONE"
        review_record_target = barcode if review else "NA"
        review_key = cell_review_key if review else None
        if not review and event_review_key:
            review = review_input.get(event_review_key, {})
            if review:
                review_record_scope = "EVENT"
                review_record_target = event_id
                review_key = event_review_key
        if review:
            used_review_inputs.add(review_key)
        disposition = review.get("disposition", "")
        rationale = review.get("rationale", "")
        production = prelim_production
        production_source = (
            "PRELIMINARY_RECONCILIATION_APPLIED"
            if prelim_applied else
            "REFINED_ASSIGNMENT" if refined else "DEMUX_ORIGINAL_ASSIGNMENT"
        )
        if disposition == "ACCEPT_PROPOSAL" and cell_review:
            if not active_proposal:
                raise ValueError(
                    f"review ACCEPT_PROPOSAL has no active proposal: {library}/{barcode}")
            recommendation = "USE_PROPOSAL"
            interpreted = proposal
            production = proposal
            production_source = "EXPLICIT_REVIEW_ACCEPT_PROPOSAL"
            application_state = "APPLIED"
            application_reason = rationale or disposition
        elif disposition == "KEEP_CURRENT":
            recommendation = "USE_CURRENT"
            interpreted = current
            production = current
            production_source = "EXPLICIT_REVIEW_KEEP_CURRENT"
            application_state = "NOT_APPLIED"
            application_reason = rationale or disposition
        elif disposition == "LEAVE_UNRESOLVED":
            recommendation = "UNRESOLVED"
            interpreted = "UNRESOLVED"
            application_state = "HELD_FOR_REVIEW"
            application_reason = rationale or disposition
        elif not active_proposal:
            application_state = "NOT_APPLICABLE"
            application_reason = "NO_ACTIVE_RECONCILIATION_PROPOSAL"
        elif prelim_applied:
            application_state = "APPLIED"
            application_reason = "PRESERVED_PRELIMINARY_APPLICATION"
        elif review_reasons or action != "KEEP":
            application_state = "HELD_FOR_REVIEW"
            application_reason = "PRESERVED_PRELIMINARY_NONAPPLICATION"
        else:
            application_state = "NOT_APPLIED"
            application_reason = "PRESERVED_PRELIMINARY_CURRENT_STATE"

        review_required = bool(review_reasons) and not disposition
        current_droplet = _final_resolved_droplet_state(preliminary)
        if current_droplet == "TECHNICAL_MULTIPLET":
            release = "EXCLUDED_TECHNICAL_MULTIPLET"
            exclusion_reason = "TECHNICAL_MULTIPLET"
        elif disposition == "LEAVE_UNRESOLVED" or review_required:
            release = "HELD_FOR_REVIEW"
            exclusion_reason = _final_set(review_reasons) or "UNRESOLVED"
        elif not production:
            release = "EXCLUDED_NO_PRODUCTION_ASSIGNMENT"
            exclusion_reason = "NO_PRODUCTION_ASSIGNMENT"
        else:
            release = "READY"
            exclusion_reason = "NONE"

        proposal_kind = (
            "NOT_APPLICABLE" if not proposal else
            "TECHNICAL_MULTIPLET_HYPOTHESIS"
            if (action == EMPIRICAL_DOUBLET_ACTION or clean(preliminary.get("proposed_droplet_state")) ==
            "TECHNICAL_MULTIPLET_CANDIDATE") else
            "BIOLOGICAL_SINGLE_CELL_IDENTITY")
        row = {
            "library": library, "barcode": barcode,
            **{field: preliminary.get(field, "NA") for field in (*CAPTURE_RELEASE_FIELDS, *NN_RELEASE_FIELDS[:3])},
            "release_nn_tetraploid_min": nn_confidence,
            "explicit_multiplet_evidence": preliminary.get("explicit_multiplet_evidence", "NA"),
            "demux_original_assignment": original,
            "demux_original_assignment_raw": demux_raw,
            "refined_assignment": refined or "NA",
            "comparison_current_assignment": current,
            "nominated_proposal": proposal or "NA", "event_id": event_id or "NA",
            "review_evidence_sha256": review_evidence,
            **{field: preliminary.get(field, "NA") for field in SOURCE_FIELDS},
            "preliminary_reconciliation_action": action or "NA",
            "preliminary_action_applied": "TRUE" if prelim_applied else "FALSE",
            "preliminary_reconciled_assignment": prelim_production,
            "preliminary_decision_confidence": _final_na(
                preliminary.get("decision_confidence")),
            "preliminary_decision_reason_codes": _final_na(
                preliminary.get("decision_reason_codes")),
            "interpreted_identity": interpreted,
            "scientific_recommendation": recommendation,
            "recommendation_basis": recommendation_basis,
            "review_required": "TRUE" if review_required else "FALSE",
            "review_reasons": _final_set(review_reasons) or "NONE",
            "review_disposition": disposition or (
                "PENDING" if review_required else "NONE"),
            "review_rationale": rationale or "NA",
            "review_record_scope": review_record_scope,
            "review_record_target": review_record_target,
            "application_mode": ("AUTO_APPLY" if args.auto_apply is True else
                "REVIEW_ONLY" if args.auto_apply is False else
                clean(preliminary.get("application_mode"))),
            "rna_identity_evidence_state": preliminary.get("rna_identity_evidence_state", ""),
            "donor_challenger_status": preliminary.get("donor_challenger_status", ""),
            "nn_supported_ploidy": nn_supported_ploidy(preliminary, nn_confidence),
            "atac_identity_evidence_state": preliminary.get("atac_identity_evidence_state", ""),
            "rna_best_identity": preliminary.get("rna_best_identity", ""),
            "atac_best_identity": preliminary.get("atac_best_identity", ""),
            "assay_nomination_conflict": preliminary.get("assay_nomination_conflict", "FALSE"),
            "assay_candidate_ambiguity": preliminary.get("assay_candidate_ambiguity", "FALSE"),
            "cell_review_disposition": cell_review.get("disposition", "NONE"),
            "event_review_disposition": event_review.get("disposition", "NONE"),
            "application_state": application_state,
            "application_reason": application_reason,
            "production_assignment": production,
            "production_assignment_source": production_source,
            "candidate_roster_relationship": _final_na(
                preliminary.get("singlet_library_relationship")
                or preliminary.get("proposed_library_expected_status")),
            "proposal_kind": proposal_kind,
            "proposal_components": ",".join(donor_components(proposal)) or "NA",
            "axis_candidate_a_assignment": axis_a or "NA",
            "axis_candidate_b_assignment": axis_b or "NA",
            "axis_pair_relationship_to_current_proposal": relationship,
            "candidate_axis_scope_status": (
                _final_na(axis.get("candidate_axis_status")) if axis else
                "EXCLUDED" if exclusion else
                "NOT_APPLICABLE" if not active_proposal else "UNAVAILABLE"),
            "candidate_axis_exclusion_reason": _final_na(
                exclusion.get("exclusion_reason")),
            "nuclear_reconciliation_status": nuclear_status,
            "nuclear_warning_reasons": _final_set(nuclear_warnings) or "NONE",
            "current_donor_composition": ",".join(donor_components(current)),
            "proposal_donor_composition": ",".join(donor_components(proposal)) or "NA",
            "current_ploidy_state": _final_na(
                preliminary.get("current_ploidy")
                or _final_inferred_ploidy(current)),
            "proposal_ploidy_state": _final_na(
                preliminary.get("proposed_biological_ploidy")
                or (_final_inferred_ploidy(proposal) if proposal else "")),
            "ploidy_evidence_status": ploidy_status,
            "occupancy_state": _final_na(
                preliminary.get("proposed_droplet_state")
                or preliminary.get("reconciled_droplet_state")),
            "reconciled_droplet_state": current_droplet,
            "occupancy_evidence_status": occupancy,
            "current_occupancy_status": preliminary.get("current_occupancy_status", ""),
            **{field: preliminary.get(field, "") for field in OCCUPANCY_FIELDS},
            **{"current_" + field: preliminary.get("current_" + field, "") for field in OCCUPANCY_FIELDS},
            "current_physical_state": preliminary.get("current_physical_state", ""),
            "proposed_physical_state": preliminary.get("proposed_physical_state", ""),
            "known_line_relationship": _final_na("|".join(filter(None, (
                clean(preliminary.get("proposed_global_biological_status")),
                clean(preliminary.get("proposed_library_expected_status")))))),
            "technical_state": technical_state,
            "species_evidence_status": "CURRENT=" + _final_na(
                preliminary.get("species_current_status")) + ";PROPOSAL=" +
                _final_na(preliminary.get("species_alternative_status")),
            "mitochondrial_evidence_status": _final_na(mt_status),
            "mitochondrial_resolution_status": _final_na(
                preliminary.get("mt_haplotype_resolution")
                or preliminary.get("mt_fit_status")),
            "atac_evidence_status": (
                "ATAC_NOT_REQUESTED" if args.evidence_mode == "rna" else
                _final_na(preliminary.get("atac_status"))),
            **frozen_fields, **four_fields,
            "uid_resolution_status": uid_status,
            "uid_or_uid_set": _final_na(
                clean(preliminary.get("reconciled_uid"))
                or clean(preliminary.get("uid_candidates"))),
            "uid_candidate_count": preliminary.get("uid_candidate_count", "NA"),
            "metadata_event_status": event_class or "NO_EVENT",
            "metadata_amendment_proposal": _final_set(
                amendment_by_key.get((library, proposal), [])) or "NONE",
            "library_exchange_status": library_exchange_status,
            "downstream_release_status": release,
            "downstream_exclusion_reason": exclusion_reason,
            "event_identity_evidence_disposition": "NOT_DERIVED",
            "event_review_scope": "NOT_DERIVED",
            "review_scope": "NO_IMMEDIATE_REVIEW",
            "cell_exception_reasons": "NONE",
            "policy_version": _final_na(preliminary.get("policy_version")),
            "run_id": args.run_id or "NA",
            "final_schema_version": FINAL_SCHEMA_VERSION,
        }
        if not source_method_current:
            if legacy_challenger_evidence is None:
                legacy_challenger_evidence = _release_replay_challengers(args)
            _join_replay_evidence(row, legacy_challenger_evidence, replay_records)
        for field in axis_fields:
            if field not in row:
                row[field] = axis.get(field, "NA") if axis else "NA"
        final_cells.append(row)

    prior_members = {barcode: _population_preliminary_member(source, args.evidence_mode)
                     for barcode, source in indexed.items()}
    from identity_measured_endpoint import bind_rows, measure_endpoints
    bind_rows(final_cells, measure_endpoints(decisions_root, library, final_cells))
    populations = _library_population_context(population_context, library, prior_members, final_cells, args.evidence_mode)
    for row in final_cells:
        _bind_population_evidence(row, populations)
        _final_apply_three_state(row, args.evidence_mode, uid_metadata=indexed[row["barcode"]], local_meta=local_meta,
                                 culture_lookup=lookup)
    adjudicated = {row["barcode"]:row for row in final_cells}
    audit_by_cell = defaultdict(list)
    if replay_records:
        write_tsv(str(work / f"{library}.{REPLAY_EVIDENCE}"), replay_records, REPLAY_EVIDENCE_FIELDS)
    for row in all_candidate_audit:
        audit_by_cell[(_final_library(row.get("library")), clean(row.get("barcode")))].append(row)
    for barcode in sorted(demux, key=natural_key):
        key = library, barcode
        rows = audit_by_cell.get(key, [])
        if not rows:
            raise ValueError(
                f"candidate audit has no rows for selected cell: {key[0]}/{key[1]}")
        preliminary = indexed[barcode]
        final_row = adjudicated[barcode]
        current = canonical_genotype(final_row.get("comparison_current_assignment"))
        proposal = canonical_genotype(final_row.get("nominated_proposal"))
        active = bool(proposal and proposal != current and
                      reconciliation_action_class(final_row.get("preliminary_reconciliation_action"))
                      in {"CHANGE", "REVIEW", "UNKNOWN"})
        axis = selected_axis.get(key, {})
        exclusion = selected_exclusion.get(key, {})
        endpoints = {
            "A": canonical_genotype(
                axis.get("candidate_a", "")
                or exclusion.get("original_demux_assignment", "")),
            "B": canonical_genotype(
                axis.get("candidate_b", "")
                or exclusion.get("selected_supported_event_proposal", "")
                or exclusion.get("proposed_donor_genotype", "")),
        }
        for role, endpoint in endpoints.items():
            if not endpoint or any(
                    canonical_genotype(row.get("candidate_canonical", "")) == endpoint
                    for row in rows):
                continue
            source_field = f"candidate_{role.lower()}_origin"
            raw_field = f"candidate_{role.lower()}"
            synthetic = {
                "library": key[0],
                "barcode": key[1],
                "event_id": clean(preliminary.get("event_id")) or "NA",
                "candidate_raw": clean(axis.get(raw_field)) or endpoint,
                "candidate_canonical": endpoint,
                "candidate_kind": (
                    "EXPECTED_LIBRARY_BIOLOGICAL_IDENTITY" if role == "A" else
                    "GLOBALLY_REAL_UNEXPECTED_BIOLOGICAL_IDENTITY"),
                "candidate_components": ",".join(donor_components(endpoint)),
                "candidate_source": (
                    clean(axis.get(source_field))
                    or f"CANDIDATE_AXIS_FIXED_ENDPOINT_{role}"),
                "candidate_tier": "CANDIDATE_AXIS_FIXED_ENDPOINT",
                "candidate_rank_within_source": f"CANDIDATE_AXIS:{role}",
                "candidate_eligibility": "SCORED" if axis else "SET_ASIDE",
                "candidate_set_aside_reason": (
                    "" if axis else
                    clean(exclusion.get("exclusion_reason"))
                    or "CANDIDATE_AXIS_PAIR_EXCLUDED"),
                "selected_as_proposal": "FALSE",
                "selected_for_candidate_axis": "FALSE",
                "axis_endpoint_role": "NA",
                "lower_rank_considered_after_set_aside": "FALSE",
                "candidate_priority": 10**9,
                "score_pair_id": clean(axis.get("score_pair_id")) or "NA",
                "schema_version": FINAL_SCHEMA_VERSION,
            }
            rows.append(synthetic)
            all_candidate_audit.append(synthetic)
        matching_proposal = [
            row for row in rows
            if canonical_genotype(row.get("candidate_canonical", "")) == proposal
        ]
        def audit_selection_key(row):
            return (
                clean(row.get("candidate_eligibility")) != "SCOREABLE",
                "TECHNICAL" in clean(row.get("candidate_kind")),
                fint(row.get("candidate_priority"), 10**9),
                natural_key(clean(row.get("candidate_source"))),
            )

        matching_proposal.sort(key=audit_selection_key)
        chosen_proposal = matching_proposal[0] if active and matching_proposal else None
        chosen_endpoint_roles = defaultdict(list)
        for role, endpoint in endpoints.items():
            matching_endpoint = [
                row for row in rows
                if endpoint and canonical_genotype(
                    row.get("candidate_canonical", "")) == endpoint
            ]
            matching_endpoint.sort(key=audit_selection_key)
            if matching_endpoint:
                chosen_endpoint = (
                    chosen_proposal
                    if endpoint == proposal and chosen_proposal in matching_endpoint
                    else matching_endpoint[0]
                )
                chosen_endpoint_roles[id(chosen_endpoint)].append(role)
        set_aside_priorities = [
            fint(row.get("candidate_priority"), 10**9) for row in rows
            if clean(row.get("candidate_eligibility")) == "SET_ASIDE"
        ]
        for row in rows:
            row["event_id"] = clean(final_row.get("event_id")) or "NA"
            row["selected_as_proposal"] = "TRUE" if row is chosen_proposal else "FALSE"
            roles = chosen_endpoint_roles.get(id(row), [])
            row["selected_for_candidate_axis"] = "TRUE" if roles else "FALSE"
            row["axis_endpoint_role"] = ",".join(roles) or "NA"
            selected_priority = fint(row.get("candidate_priority"), 10**9)
            row["lower_rank_considered_after_set_aside"] = (
                "TRUE" if row is chosen_proposal and any(
                    priority < selected_priority for priority in set_aside_priorities)
                else "FALSE"
            )
        if active and chosen_proposal is None:
            raise ValueError(
                f"selected proposal has no candidate-audit row: {key[0]}/{key[1]} {proposal}")

    all_candidate_audit.sort(key=lambda row: (
        natural_key(clean(row.get("barcode"))),
        fint(row.get("candidate_priority"), 10**9),
        natural_key(clean(row.get("candidate_canonical"))),
        natural_key(clean(row.get("candidate_kind"))),
    ))
    # Capture inputs can carry different optional score columns. Remember both
    # discovery orders, including columns on synthesized endpoints.
    for row in all_candidate_audit:
        if _final_library(row.get("library")) != library:
            raise ValueError(f"{library} candidate audit contains a row from another capture")
    updated_fields = list(dict.fromkeys(chain.from_iterable(all_candidate_audit)))
    fields = list(dict.fromkeys([*CANDIDATE_AUDIT_REQUIRED_FIELDS, *candidate_audit_fields, *updated_fields]))
    _write_reconciled_cells(work / f"{library}.candidate_audit.tsv.gz", all_candidate_audit, fields)
    # Avoid copying hundreds of columns per barcode through the process queue.
    with (work / f"{library}.final.pickle").open("wb") as handle:
        pickle.dump((demux, final_cells, used_review_inputs), handle, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"FINALIZE {library} joined {len(final_cells)} cells, {len(all_candidate_audit)} candidates "
          f"in {monotonic()-started:.1f}s", flush=True)
    return library, demux_warning_provenance, candidate_audit_fields, updated_fields, fields


_FINAL_CAPTURE_OPERATION = None


def _initialize_final_capture(operation):
    global _FINAL_CAPTURE_OPERATION
    _FINAL_CAPTURE_OPERATION = operation


def _run_final_capture(number):
    return _FINAL_CAPTURE_OPERATION(number)


def _finalize_main(args, work):
    global FINAL_FIGURE_ROOT_OVERRIDE
    library_numbers = parse_library_spec(args.libraries)
    libraries = [f"lib{number}" for number in library_numbers]
    require_origin_decision_manifest(Path(args.decisions_root) / "reconciliation_manifest.json")
    output_root = Path(args.output_root)
    output_root.mkdir(parents=True, exist_ok=True)
    _protect_broader_ledger(output_root / "identity_reconciliation_final_cells.tsv.gz", libraries)
    if args.figure_root:
        requested_figure_root = Path(args.figure_root).expanduser()
        if not requested_figure_root.is_absolute():
            raise ValueError("--figure-root must be an absolute path")
        FINAL_FIGURE_ROOT_OVERRIDE = requested_figure_root.resolve(strict=False)
    else:
        FINAL_FIGURE_ROOT_OVERRIDE = None
    assignments_root = output_root.parent / "final_assignments"
    assignments_root.mkdir(parents=True, exist_ok=True)
    if args.checkpoint_only and args.review_input:
        raise ValueError(
            "--checkpoint-only reuses review decisions already embedded in "
            "the completed ledger and cannot ingest a new --review-input")
    resumable = (
        False if args.review_input or not args.checkpoint_only else
        _final_resume_checkpoint_available(
            output_root, assignments_root, libraries,
            force_replay=args.checkpoint_only))
    if args.checkpoint_only and not resumable:
        raise ValueError(
            "--checkpoint-only requires a compatible published "
            "final-cell ledger; evidence joins were not started")
    _final_preserve_prewrite_manifest(
        output_root, assignments_root, libraries)
    if resumable:
        try:
            return _final_resume_from_checkpoint(
                args, library_numbers, libraries, output_root,
                assignments_root)
        except ValueError as exc:
            if args.checkpoint_only:
                raise ValueError(
                    "checkpoint-only finalization could not safely replay the "
                    f"completed ledger; evidence joins were not started: {exc}") \
                    from exc
            print(
                "WARNING: existing partial finalization is not safely "
                f"resumable; rebuilding finalization: {exc}",
                file=sys.stderr,
            )

    decisions_root = Path(args.decisions_root)
    event_rows = _final_read(decisions_root / "all_libraries.identity_events.tsv")
    exchange_rows = _final_read(
        decisions_root / "all_libraries.library_exchange_events.tsv")
    amendment_rows = _final_read(
        decisions_root / "all_libraries.metadata_amendments_proposed.tsv")
    selected_libraries = set(libraries)
    event_rows = [
        row for row in event_rows
        if _final_library(row.get("library")) in selected_libraries
    ]
    final_event_keys = {
        (
            _final_library(row.get("library")),
            clean(row.get("event_id")),
            canonical_genotype(row.get("unexpected_component", "")),
        )
        for row in event_rows
        if clean(row.get("event_id"))
        and canonical_genotype(row.get("unexpected_component", ""))
    }
    event_bearing = {
        _final_library(row.get("library")) for row in event_rows
        if _final_library(row.get("library")) in selected_libraries
    }

    exchange_by_library = defaultdict(list)
    for row in exchange_rows:
        for own, other in (("library_a", "library_b"), ("library_b", "library_a")):
            library = _final_library(row.get(own))
            if library:
                exchange_by_library[library].append(
                    f"{_final_library(row.get(other))}:"
                    f"{_final_na(row.get('exchange_interpretation'))}:"
                    f"{_final_na(row.get('reciprocal_exchange_status'))}"
                )
    amendment_by_key = defaultdict(list)
    for row in amendment_rows:
        key = (
            _final_library(row.get("library")),
            canonical_genotype(row.get("proposed_donor_genotype", "")),
        )
        amendment_by_key[key].append(
            f"{_final_na(row.get('proposed_metadata_event'))}:"
            f"{_final_na(row.get('uid_resolution_status'))}"
        )

    axis_root = Path(args.candidate_axis_root) if args.candidate_axis_root else None
    if axis_root and (axis_root / "aggregate").is_dir():
        axis_root = axis_root / "aggregate"
    axis_rows = _final_read(axis_root / "candidate_axis_cell_scores.tsv.gz") if axis_root else []
    exclusion_rows = _final_read(axis_root / "candidate_axis_pair_exclusions.tsv.gz") if axis_root else []
    axis_rows = [
        row for row in axis_rows
        if (
            _final_library(row.get("library")),
            clean(row.get("selected_supported_event_id")),
            canonical_genotype(
                row.get("selected_supported_event_proposal", "")),
        ) in final_event_keys
    ]
    exclusion_rows = [
        row for row in exclusion_rows
        if (
            _final_library(row.get("library")),
            clean(row.get("selected_supported_event_id")),
            canonical_genotype(
                row.get("selected_supported_event_proposal", "")),
        ) in final_event_keys
    ]
    axis_fields = list(dict.fromkeys(chain.from_iterable(axis_rows)))
    axis_by_cell = defaultdict(list)
    axis_by_library = defaultdict(list)
    for row in axis_rows:
        library = _final_library(row.get("library"))
        axis_by_cell[(library, clean(row.get("barcode")))].append(row)
        axis_by_library[library].append(row)
    exclusion_by_cell = defaultdict(list)
    exclusions_by_library = defaultdict(list)
    for row in exclusion_rows:
        library = _final_library(row.get("library"))
        exclusion_by_cell[(library, clean(row.get("barcode")))].append(row)
        exclusions_by_library[library].append(row)

    controlled, frozen_profile_by_library, controlled_planned = (
        _final_controlled_ambient(args.frozen_ambient_root))
    four_pivot, four_strata, four_summaries, four_burdens = (
        _final_four_arm_ambient(args.four_arm_root))
    changed_ambient = getattr(args, "refresh_changed_ambient_scope", ())
    if changed_ambient:
        controlled = {k: rows for k, rows in controlled.items() if k[0] not in changed_ambient}
        controlled_planned = {k for k in controlled_planned if k[0] not in changed_ambient}
    review_input = _final_review_input(args.review_input)

    capture_manifest = json.loads((decisions_root / "reconciliation_manifest.json").read_text())
    operation = partial(
        _finalize_capture, args=args, work=work, population_context=_release_population_context(decisions_root),
        cultures=_replay_culture_context(_decision_roster_root(capture_manifest), capture_manifest, libraries,
                                         require_recorded=False),
        axis_by_cell=axis_by_cell,
        exclusion_by_cell=exclusion_by_cell, axis_fields=axis_fields, event_bearing=event_bearing,
        controlled=controlled, frozen_profile_by_library=frozen_profile_by_library,
        controlled_planned=controlled_planned, four_pivot=four_pivot, four_strata=four_strata,
        four_summaries=four_summaries, four_burdens=four_burdens, review_input=review_input,
        exchange_by_library=exchange_by_library, amendment_by_key=amendment_by_key)
    workers = min(args.workers, len(libraries))
    if workers < 1:
        raise ValueError("finalization requires at least one worker and one selected library")
    if workers == 1:
        capture_products = [operation(n) for n in library_numbers]
    else:
        # The Linux workers inherit immutable aggregate evidence. Only compact
        # capture metadata goes through the process queue.
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork"),
                                 initializer=_initialize_final_capture, initargs=(operation,)) as pool:
            capture_products = list(_run_capture_tasks(pool, _run_final_capture, library_numbers))
    if changed_ambient:
        # The workers retained the baseline arm A. The old fitted arm
        # contrasts also cannot contribute to the cohort's comparison counts.
        four_pivot = {k: rows for k, rows in four_pivot.items() if k[0] not in changed_ambient}
    demux_by_library, demux_warning_provenance = {}, {}
    used_review_inputs = set()
    final_cells = []
    for library, provenance, _, _, _ in capture_products:
        with (work / f"{library}.final.pickle").open("rb") as handle:
            demux, cells, used = pickle.load(handle)
        (work / f"{library}.final.pickle").unlink()
        demux_by_library[library] = demux
        demux_warning_provenance[library] = provenance
        final_cells.extend(cells)
        used_review_inputs.update(used)

    unused_review_inputs = sorted(
        set(review_input) - used_review_inputs,
        key=lambda key: (natural_key(key[0]), natural_key(key[1])))
    if unused_review_inputs:
        raise ValueError(
            "review input contains targets that do not map to an exact selected "
            "library/barcode-or-event-id: "
            + ", ".join(f"{library}/{target}"
                        for library, target in unused_review_inputs[:10]))

    final_cell_index = {
        (row["library"], row["barcode"]): row for row in final_cells
    }
    if len(final_cell_index) != len(final_cells):
        raise ValueError("canonical final-cell ledger contains duplicate keys")
    invalid_safe_statuses = Counter(
        row["downstream_assignment_status"] for row in final_cells
        if row["downstream_assignment_status"] in {
            "CURRENT_RETAINED_INVALID_PROPOSAL",
            "NO_VALID_CURRENT_ASSIGNMENT",
        }
    )
    if invalid_safe_statuses:
        print(
            "WARNING: downstream-safe assignment fallback states: "
            + ";".join(
                f"{status}={invalid_safe_statuses[status]}"
                for status in sorted(invalid_safe_statuses)
            ),
            file=sys.stderr,
        )

    del operation, axis_by_cell, exclusion_by_cell, final_cell_index

    event_extra_fields = [
        "initial_supporting_barcodes", "initial_supporting_count_from_cells",
        "initial_supporting_count_from_event", "interpreted_barcodes",
        "interpreted_barcode_count", "movement_reason_counts",
        "original_assignment_strata", "comparison_current_assignment_strata",
        "proposal_composition", "nuclear_status_distribution",
        "nuclear_stability_distribution", "ploidy_status_distribution",
        "occupancy_status_distribution", "library_exchange_status_final",
        "ambient_frozen_delta_median", "ambient_assignment_effect_c_minus_b_median", "ambient_matched_refit_delta_median",
        "review_required_cells", "review_reason_counts", "event_review_state",
        "n_nuclear_proposal_direction", "n_nuclear_current_direction",
        "n_nuclear_nondirectional", "nuclear_event_pattern",
        "controlled_ambient_pattern", "refitted_ambient_pattern",
        "identity_evidence_disposition", "evidence_modifiers",
        "mechanism_disposition", "review_scope", "phase3_review_reasons",
        "production_assignment_effect",
        "final_schema_version",
    ]
    voting_rows_by_event = defaultdict(list)
    cells_by_event = defaultdict(list)
    for row in final_cells:
        cells_by_event[(row["library"], row["event_id"])].append(row)
        if clean(row.get("population_votes_in_authoritative_event")).upper() != "TRUE":
            continue
        key = (
            row["library"], clean(row.get("selected_supported_event_id")),
            canonical_genotype(row.get("selected_supported_event_proposal", "")),
        )
        if key in final_event_keys:
            voting_rows_by_event[key].append(row)
    exclusions_by_event = defaultdict(list)
    for row in exclusion_rows:
        key = (
            _final_library(row.get("library")),
            clean(row.get("selected_supported_event_id")),
            canonical_genotype(row.get("selected_supported_event_proposal", "")),
        )
        if key in final_event_keys:
            exclusions_by_event[key].append(row)
    finalized_candidate_axis_event_keys = set(voting_rows_by_event)
    final_events = []
    for event in event_rows:
        event_id = clean(event.get("event_id"))
        event_library = _final_library(event.get("library"))
        event_proposal = canonical_genotype(
            event.get("unexpected_component", ""))
        event_key = (event_library, event_id, event_proposal)
        linked = cells_by_event.get((event_library, event_id), [])
        interpreted = [
            row for row in linked if row["scientific_recommendation"]
            in {"USE_PROPOSAL", "UNRESOLVED", "NO_IDENTITY_PREFERENCE"}
        ]
        movement = []
        for row in linked:
            movement.append({
                "USE_PROPOSAL": "INTERPRETED_AS_PROPOSAL",
                "USE_MEASURED_WINNER": "INTERPRETED_AS_MEASURED_WINNER",
                "USE_CURRENT": "RETAINED_CURRENT",
                "UNRESOLVED": "INTERPRETATION_UNRESOLVED",
                "NO_IDENTITY_PREFERENCE": "NO_IDENTITY_PREFERENCE",
                "NOT_APPLICABLE": "NO_ACTIVE_CELL_PROPOSAL",
            }.get(row["scientific_recommendation"], "OTHER"))
        frozen_values = [
            _final_float(row["ambient_frozen_proposal_minus_current_c"])
            for row in linked
        ]
        frozen_values = [value for value in frozen_values if math.isfinite(value)]
        refit_values = [
            _final_float(row["ambient_matched_refit_proposal_minus_current_c"])
            for row in linked
        ]
        refit_values = [value for value in refit_values if math.isfinite(value)]
        applicable = bool(
            voting_rows_by_event.get(event_key)
            or any(
                canonical_genotype(row.get("nominated_proposal", ""))
                and canonical_genotype(row.get("nominated_proposal", ""))
                != canonical_genotype(row.get("comparison_current_assignment", ""))
                for row in linked
            )
        )
        (nuclear_pattern, nuclear_proposal_count, nuclear_current_count,
         nuclear_nondirectional_count) = _final_nuclear_event_pattern(
            voting_rows_by_event.get(event_key, []),
            exclusions_by_event.get(event_key, []), applicable,
        )
        frozen_median = median(frozen_values) if frozen_values else "NA"
        refit_median = median(refit_values) if refit_values else "NA"
        cohort_shifts = [_final_float(row["ambient_assignment_effect_c_minus_b"]) for row in linked]
        cohort_shifts = [value for value in cohort_shifts if math.isfinite(value)]
        controlled_pattern = _final_ambient_pattern(
            frozen_median, applicable, "CONTROLLED")
        refitted_pattern = _final_ambient_pattern(
            refit_median, applicable, "REFIT")
        identity_disposition = _final_identity_evidence_disposition(
            event.get("event_class"), applicable, nuclear_pattern,
            controlled_pattern,
        )
        mechanism_disposition = _final_mechanism_disposition(
            event, linked, applicable)
        modifiers = _final_evidence_modifiers(
            event, linked, voting_rows_by_event.get(event_key, []),
            nuclear_pattern, controlled_pattern, refitted_pattern,
            mechanism_disposition,
        )
        production_changes = sum(
            row["production_assignment"]
            != row["preliminary_reconciled_assignment"] for row in linked
        )
        production_effect = (
            f"EXPLICIT_REVIEW_CHANGED_CELLS:{production_changes}"
            if production_changes else "NO_CHANGE_FROM_PHASE2_PRELIMINARY"
        )
        augmented = dict(event)
        augmented.update({
            "initial_supporting_barcodes": _final_set(row["barcode"] for row in linked) or "NOT_EMITTED",
            "initial_supporting_count_from_cells": len(linked),
            "initial_supporting_count_from_event": _final_na(event.get("n_implicated_cells")),
            "interpreted_barcodes": _final_set(row["barcode"] for row in interpreted) or "NONE",
            "interpreted_barcode_count": len(interpreted),
            "movement_reason_counts": _final_counter(movement),
            "original_assignment_strata": _final_counter(
                row["demux_original_assignment"] for row in linked),
            "comparison_current_assignment_strata": _final_counter(
                row["comparison_current_assignment"] for row in linked),
            "proposal_composition": _final_counter(
                row["nominated_proposal"] for row in linked),
            "nuclear_status_distribution": _final_counter(
                row["nuclear_reconciliation_status"] for row in linked),
            "nuclear_stability_distribution": _final_counter(
                row.get("candidate_axis_fold_direction_stability_status", "NA")
                for row in linked),
            "ploidy_status_distribution": _final_counter(
                row["ploidy_evidence_status"] for row in linked),
            "occupancy_status_distribution": _final_counter(
                row["occupancy_evidence_status"] for row in linked),
            "library_exchange_status_final": _final_set(
                row["library_exchange_status"] for row in linked) or "NONE",
            "ambient_frozen_delta_median": frozen_median,
            "ambient_matched_refit_delta_median": refit_median,
            "ambient_assignment_effect_c_minus_b_median": median(cohort_shifts) if cohort_shifts else "NA",
            "review_required_cells": sum(
                row["review_required"] == "TRUE" for row in linked),
            "review_reason_counts": _final_counter(
                reason for row in linked
                for reason in row["review_reasons"].split(";")
                if reason and reason != "NONE"),
            "event_review_state": (
                "REVIEW_REQUIRED" if any(
                    row["review_required"] == "TRUE" for row in linked)
                else "NO_PENDING_CELL_REVIEW"),
            "n_nuclear_proposal_direction": nuclear_proposal_count,
            "n_nuclear_current_direction": nuclear_current_count,
            "n_nuclear_nondirectional": nuclear_nondirectional_count,
            "nuclear_event_pattern": nuclear_pattern,
            "controlled_ambient_pattern": controlled_pattern,
            "refitted_ambient_pattern": refitted_pattern,
            "identity_evidence_disposition": identity_disposition,
            "evidence_modifiers": modifiers,
            "mechanism_disposition": mechanism_disposition,
            "production_assignment_effect": production_effect,
            "final_schema_version": FINAL_SCHEMA_VERSION,
        })
        event_review_scope, phase3_review_reasons = _final_event_review_scope(
            augmented, identity_disposition, mechanism_disposition, modifiers,
            (event_library, event_id) in review_input,
        )
        augmented["review_scope"] = event_review_scope
        augmented["phase3_review_reasons"] = phase3_review_reasons
        final_events.append(augmented)

    event_disposition_by_id = {
        (_final_library(row.get("library")), clean(row.get("event_id"))): row
        for row in final_events
    }
    for row in final_cells:
        event = event_disposition_by_id.get((row["library"], row["event_id"]))
        row["event_identity_evidence_disposition"] = (
            event["identity_evidence_disposition"] if event else
            "NOT_APPLICABLE"
        )
        row["event_review_scope"] = (
            event["review_scope"] if event else "NO_IMMEDIATE_REVIEW"
        )
        cell_reasons = _final_cell_exception_reasons(row)
        row["cell_exception_reasons"] = cell_reasons
        row["review_scope"] = (
            "CELL_EXCEPTION_REVIEW" if cell_reasons != "NONE" else
            "NO_IMMEDIATE_REVIEW"
        )

    held_changed_cells = [
        row for row in final_cells if _final_changed_held(row)
    ]
    joint_supported_held_cells = [
        row for row in held_changed_cells if _final_joint_supported_held(row)
    ]
    joint_supported_held_ploidy_not_applicable = [
        row for row in joint_supported_held_cells
        if clean(row.get("ploidy_evidence_status")).upper()
        == "NOT_APPLICABLE"
    ]
    event_by_key = {
        (_final_library(row.get("library")), clean(row.get("event_id"))): row
        for row in final_events
    }
    held_changed_transitions = _final_transition_summary(
        held_changed_cells, event_by_key)
    joint_supported_held_transitions = _final_transition_summary(
        joint_supported_held_cells, event_by_key)

    run_summary_fields = [
        "library", "input_barcodes", "output_ledger_rows", "event_count",
        "candidate_axis_planned", "candidate_axis_scored",
        "candidate_axis_excluded", "candidate_axis_unavailable",
        "candidate_axis_reason_counts", "candidate_axis_frozen_match_status",
        "ambient_frozen_planned", "ambient_frozen_emitted",
        "ambient_frozen_paired", "ambient_frozen_missing",
        "ambient_four_arm_comparison_counts", "evidence_status_counts",
        "review_required_cells", "review_reason_counts",
        "identity_disposition_counts", "mechanism_disposition_counts",
        "event_review_scope_counts", "cell_review_scope_counts",
        "actionable_event_review_rows", "actionable_cell_exception_rows",
        "review_records_present", "review_records_applied",
        "changes_demux_to_refined", "changes_current_to_preliminary_production",
        "changes_preliminary_to_final_production", "zero_event_status",
        "downstream_safe_changes_applied", "held_changed_cells",
        "joint_supported_held_cells",
        "joint_supported_held_ploidy_not_applicable_cells",
        "atac_evidence_mode", "accounting_status", "warnings",
        "final_schema_version",
    ]
    final_cells_by_library = defaultdict(list)
    for row in final_cells:
        final_cells_by_library[row["library"]].append(row)
    controlled_plan_by_library = defaultdict(list)
    for key in controlled_planned:
        controlled_plan_by_library[key[0]].append(key)
    controlled_keys_by_library = defaultdict(list)
    for key in controlled:
        controlled_keys_by_library[key[0]].append(key)
    four_counts_by_library = defaultdict(Counter)
    for (library, _), comparisons in four_pivot.items():
        four_counts_by_library[library].update(comparisons.keys())
    run_summary = []
    for library in libraries:
        rows = final_cells_by_library[library]
        library_events = [
            row for row in final_events
            if _final_library(row.get("library")) == library
        ]
        active = [
            row for row in rows
            if row["nominated_proposal"] not in {"NA", row["comparison_current_assignment"]}
        ]
        scored_keys = {
            (library, clean(row.get("barcode")))
            for row in axis_by_library[library]
        }
        excluded_keys = {
            (library, clean(row.get("barcode")))
            for row in exclusions_by_library[library]
        }
        planned_keys = scored_keys | excluded_keys
        frozen_planned_keys = set(controlled_plan_by_library[library])
        frozen_emitted_keys = {
            (
                key[0], key[1], clean(row.get("event_id")),
                canonical_genotype(row.get("candidate_identity", "")),
            )
            for key in controlled_keys_by_library[library]
            for row in controlled[key]
            if clean(row.get("event_id"))
            and canonical_genotype(row.get("candidate_identity", ""))
        }
        four_counts = four_counts_by_library[library]
        review_reason_values = [
            reason for row in rows for reason in row["review_reasons"].split(";")
            if reason and reason != "NONE"
        ]
        warnings = []
        if demux_warning_provenance[library] != "AVAILABLE":
            warnings.append("DEMUX_MAXIMIN_PROVENANCE_UNAVAILABLE")
        run_summary.append({
            "library": library,
            "input_barcodes": len(demux_by_library[library]),
            "output_ledger_rows": len(rows),
            "event_count": sum(
                _final_library(event.get("library")) == library
                for event in event_rows),
            "candidate_axis_planned": len(planned_keys),
            "candidate_axis_scored": len(scored_keys),
            "candidate_axis_excluded": len(excluded_keys),
            "candidate_axis_unavailable": sum(
                row["nuclear_reconciliation_status"] == "NUCLEAR_UNAVAILABLE"
                for row in active),
            "candidate_axis_reason_counts": _final_counter(
                row.get("exclusion_reason") for row in exclusions_by_library[library]),
            "candidate_axis_frozen_match_status": (
                "RAW_FIELDS_COPIED_VERBATIM"
                if scored_keys else
                "NOT_APPLICABLE_ZERO_EVENT" if library not in event_bearing else
                "NO_SCORE_ROWS_EMITTED"),
            "ambient_frozen_planned": len(frozen_planned_keys),
            "ambient_frozen_emitted": len(frozen_emitted_keys),
            "ambient_frozen_paired": len(frozen_planned_keys & frozen_emitted_keys),
            "ambient_frozen_missing": len(frozen_planned_keys - frozen_emitted_keys),
            "ambient_four_arm_comparison_counts": ";".join(
                f"{key}:{four_counts[key]}" for key in sorted(four_counts)) or "NONE",
            "evidence_status_counts": _final_counter(
                row["nuclear_reconciliation_status"] for row in rows),
            "review_required_cells": sum(
                row["review_required"] == "TRUE" for row in rows),
            "review_reason_counts": _final_counter(review_reason_values),
            "identity_disposition_counts": _final_counter(
                row["identity_evidence_disposition"] for row in library_events),
            "mechanism_disposition_counts": _final_counter(
                row["mechanism_disposition"] for row in library_events),
            "event_review_scope_counts": _final_counter(
                row["review_scope"] for row in library_events),
            "cell_review_scope_counts": _final_counter(
                row["review_scope"] for row in rows),
            "actionable_event_review_rows": sum(
                row["review_scope"] == "EVENT_REVIEW"
                for row in library_events),
            "actionable_cell_exception_rows": sum(
                row["review_scope"] == "CELL_EXCEPTION_REVIEW"
                for row in rows),
            "review_records_present": sum(
                key[0] == library for key in review_input),
            "review_records_applied": sum(
                key[0] == library for key in used_review_inputs),
            "changes_demux_to_refined": sum(
                row["refined_assignment"] != "NA"
                and row["refined_assignment"] != row["demux_original_assignment"]
                for row in rows),
            "changes_current_to_preliminary_production": sum(
                row["preliminary_reconciled_assignment"] !=
                row["comparison_current_assignment"] for row in rows),
            "changes_preliminary_to_final_production": sum(
                row["production_assignment"] !=
                row["preliminary_reconciled_assignment"] for row in rows),
            "downstream_safe_changes_applied": sum(
                row["downstream_safe_change_applied"] == "TRUE"
                for row in rows),
            "held_changed_cells": sum(
                _final_changed_held(row) for row in rows),
            "joint_supported_held_cells": sum(
                _final_joint_supported_held(row) for row in rows),
            "joint_supported_held_ploidy_not_applicable_cells": sum(
                _final_joint_supported_held(row)
                and clean(row.get("ploidy_evidence_status")).upper()
                == "NOT_APPLICABLE"
                for row in rows),
            "zero_event_status": (
                "NOT_APPLICABLE_ZERO_EVENT_SUCCESS" if library not in event_bearing
                else "EVENT_BEARING"),
            "atac_evidence_mode": (
                "ATAC_NOT_REQUESTED" if args.evidence_mode == "rna" else "RNA_ATAC"),
            "accounting_status": "PASS",
            "warnings": _final_set(warnings) or "NONE",
            "final_schema_version": FINAL_SCHEMA_VERSION,
        })

    overall_reasons = [
        reason for row in final_cells for reason in row["review_reasons"].split(";")
        if reason and reason != "NONE"
    ]
    run_summary.append({
        "library": "ALL",
        "input_barcodes": sum(len(value) for value in demux_by_library.values()),
        "output_ledger_rows": len(final_cells),
        "event_count": len(event_rows),
        "candidate_axis_planned": sum(int(row["candidate_axis_planned"]) for row in run_summary),
        "candidate_axis_scored": sum(int(row["candidate_axis_scored"]) for row in run_summary),
        "candidate_axis_excluded": sum(int(row["candidate_axis_excluded"]) for row in run_summary),
        "candidate_axis_unavailable": sum(int(row["candidate_axis_unavailable"]) for row in run_summary),
        "candidate_axis_reason_counts": _final_counter(
            row.get("exclusion_reason") for row in exclusion_rows),
        "candidate_axis_frozen_match_status": (
            "RAW_FIELDS_COPIED_VERBATIM" if axis_rows else "NO_SCORE_ROWS_EMITTED"),
        "ambient_frozen_planned": sum(int(row["ambient_frozen_planned"]) for row in run_summary),
        "ambient_frozen_emitted": sum(int(row["ambient_frozen_emitted"]) for row in run_summary),
        "ambient_frozen_paired": sum(int(row["ambient_frozen_paired"]) for row in run_summary),
        "ambient_frozen_missing": sum(int(row["ambient_frozen_missing"]) for row in run_summary),
        "ambient_four_arm_comparison_counts": _final_counter(
            contrast for (library, _), comparisons in four_pivot.items()
            if library in selected_libraries for contrast in comparisons),
        "evidence_status_counts": _final_counter(
            row["nuclear_reconciliation_status"] for row in final_cells),
        "review_required_cells": sum(
            row["review_required"] == "TRUE" for row in final_cells),
        "review_reason_counts": _final_counter(overall_reasons),
        "identity_disposition_counts": _final_counter(
            row["identity_evidence_disposition"] for row in final_events),
        "mechanism_disposition_counts": _final_counter(
            row["mechanism_disposition"] for row in final_events),
        "event_review_scope_counts": _final_counter(
            row["review_scope"] for row in final_events),
        "cell_review_scope_counts": _final_counter(
            row["review_scope"] for row in final_cells),
        "actionable_event_review_rows": sum(
            row["review_scope"] == "EVENT_REVIEW" for row in final_events),
        "actionable_cell_exception_rows": sum(
            row["review_scope"] == "CELL_EXCEPTION_REVIEW"
            for row in final_cells),
        "review_records_present": len(review_input),
        "review_records_applied": len(used_review_inputs),
        "changes_demux_to_refined": sum(int(row["changes_demux_to_refined"]) for row in run_summary),
        "changes_current_to_preliminary_production": sum(
            int(row["changes_current_to_preliminary_production"]) for row in run_summary),
        "changes_preliminary_to_final_production": sum(
            int(row["changes_preliminary_to_final_production"]) for row in run_summary),
        "downstream_safe_changes_applied": sum(
            int(row["downstream_safe_changes_applied"])
            for row in run_summary),
        "held_changed_cells": len(held_changed_cells),
        "joint_supported_held_cells": len(joint_supported_held_cells),
        "joint_supported_held_ploidy_not_applicable_cells": len(
            joint_supported_held_ploidy_not_applicable),
        "zero_event_status": f"ZERO_EVENT_LIBRARIES={sum(row['zero_event_status'].startswith('NOT_APPLICABLE') for row in run_summary)}",
        "atac_evidence_mode": (
            "ATAC_NOT_REQUESTED" if args.evidence_mode == "rna" else "RNA_ATAC"),
        "accounting_status": "PASS",
        "warnings": _final_set(
            row["warnings"] for row in run_summary if row["warnings"] != "NONE") or "NONE",
        "final_schema_version": FINAL_SCHEMA_VERSION,
    })

    final_cells.sort(key=lambda row: (
        natural_key(row["library"]), natural_key(row["barcode"])))
    final_events.sort(key=lambda row: (
        natural_key(_final_library(row.get("library"))),
        natural_key(clean(row.get("event_id")))))
    # The three-state evidence classifier may safely retain current for a
    # preliminary proposal without a manual review record.  Such changes are
    # traceable through assignment_status/review_reason and the frozen evidence
    # columns; explicit CELL review records remain the only manual overrides.

    review_queue = [row for row in final_cells if row["review_required"] == "TRUE"]
    event_dispositions = []
    for event in final_events:
        event_dispositions.append({
            "library": _final_library(event.get("library")),
            "event_id": clean(event.get("event_id")) or "NA",
            "event_class": _final_na(event.get("event_class")),
            "event_confidence": _final_na(event.get("event_confidence")),
            "n_initial_cells": _final_na(
                event.get("initial_supporting_count_from_event")),
            "n_interpreted_cells": _final_na(
                event.get("interpreted_barcode_count")),
            "n_nuclear_proposal_direction": event[
                "n_nuclear_proposal_direction"],
            "n_nuclear_current_direction": event[
                "n_nuclear_current_direction"],
            "n_nuclear_nondirectional": event["n_nuclear_nondirectional"],
            "nuclear_event_pattern": event["nuclear_event_pattern"],
            "controlled_ambient_pattern": event["controlled_ambient_pattern"],
            "refitted_ambient_pattern": event["refitted_ambient_pattern"],
            "identity_evidence_disposition": event[
                "identity_evidence_disposition"],
            "evidence_modifiers": event["evidence_modifiers"],
            "mechanism_disposition": event["mechanism_disposition"],
            "review_scope": event["review_scope"],
            "review_reasons": event["phase3_review_reasons"],
            "production_assignment_effect": event[
                "production_assignment_effect"],
            "final_schema_version": FINAL_SCHEMA_VERSION,
        })

    actionable_review = []
    for event in final_events:
        key = (_final_library(event.get("library")), clean(event.get("event_id")))
        explicit = review_input.get(key, {})
        reviewed_proposal = canonical_genotype(event.get("unexpected_component", ""))
        members = sorted((r["barcode"], r["review_evidence_sha256"]) for r in cells_by_event.get(key, ()))
        event_evidence = _final_review_digest([key, reviewed_proposal, members])
        _verify_review_subject(explicit, "EVENT_LEVEL", reviewed_proposal, event_evidence, key)
        if event["review_scope"] != "EVENT_REVIEW":
            continue
        actionable_review.append({
            "review_level": "EVENT_REVIEW",
            "library": key[0],
            "event_id": key[1] or "NA",
            "barcode": "NA",
            "identity_evidence_disposition": event[
                "identity_evidence_disposition"],
            "mechanism_disposition": event["mechanism_disposition"],
            "review_scope": "EVENT_REVIEW",
            "review_reasons": event["phase3_review_reasons"],
            "review_disposition": explicit.get("disposition", "PENDING"),
            "review_rationale": explicit.get("rationale") or "NA",
            "comparison_current_assignment": "EVENT_LEVEL",
            "review_evidence_sha256": event_evidence,
            "nominated_proposal": canonical_genotype(
                event.get("unexpected_component", "")) or "NA",
            "production_assignment": "EVENT_LEVEL",
            "production_assignment_effect": event[
                "production_assignment_effect"],
            "final_schema_version": FINAL_SCHEMA_VERSION,
        })
    for row in final_cells:
        if row["review_scope"] != "CELL_EXCEPTION_REVIEW":
            continue
        actionable_review.append({
            "review_level": "CELL_EXCEPTION_REVIEW",
            "library": row["library"],
            "event_id": row["event_id"],
            "barcode": row["barcode"],
            "identity_evidence_disposition": row[
                "event_identity_evidence_disposition"],
            "mechanism_disposition": (
                event_disposition_by_id.get(
                    (row["library"], row["event_id"]), {}
                ).get("mechanism_disposition", "NOT_APPLICABLE")
            ),
            "review_scope": "CELL_EXCEPTION_REVIEW",
            "review_reasons": row["cell_exception_reasons"],
            "review_evidence_sha256": row["review_evidence_sha256"],
            "review_disposition": row["review_disposition"],
            "review_rationale": row["review_rationale"],
            "comparison_current_assignment": row[
                "comparison_current_assignment"],
            "nominated_proposal": row["nominated_proposal"],
            "production_assignment": row["production_assignment"],
            "production_assignment_effect": (
                "CHANGED_FROM_PHASE2_PRELIMINARY"
                if row["production_assignment"]
                != row["preliminary_reconciled_assignment"] else
                "NO_CHANGE_FROM_PHASE2_PRELIMINARY"
            ),
            "final_schema_version": FINAL_SCHEMA_VERSION,
        })
    actionable_review.sort(key=lambda row: (
        0 if row["review_level"] == "EVENT_REVIEW" else 1,
        natural_key(row["library"]), natural_key(row["event_id"]),
        natural_key(row["barcode"]),
    ))

    nonfinalized_worsened = _final_nonfinalized_controlled_worsened(
        controlled, controlled_planned, selected_libraries,
        finalized_candidate_axis_event_keys,
    )

    final_cell_fields = FINAL_CELL_FIELDS + [
        field for field in axis_fields if field not in FINAL_CELL_FIELDS
    ]
    event_fields = RECONCILE_EVENT_FIELDS + [
        field for field in event_extra_fields if field not in RECONCILE_EVENT_FIELDS
    ]
    # Preserve the old cohort's initial numeric-library and final audit-sort
    # field discovery orders, even when optional fields differ across inputs.
    ordered_audits = sorted(capture_products, key=lambda product: natural_key(product[0]))
    replay_paths = [work / f"{product[0]}.{REPLAY_EVIDENCE}" for product in ordered_audits]
    write_tsv(str(output_root / REPLAY_EVIDENCE),
              chain.from_iterable(iter_tsv(str(path)) for path in replay_paths if path.is_file()),
              REPLAY_EVIDENCE_FIELDS)
    candidate_fields = list(dict.fromkeys(chain(
        CANDIDATE_AUDIT_REQUIRED_FIELDS,
        chain.from_iterable(product[2] for product in capture_products),
        chain.from_iterable(product[3] for product in ordered_audits))))
    _write_reconciled_cells(
        output_root / "identity_reconciliation_final_cells.tsv.gz", final_cells, final_cell_fields)
    three_state_metrics = _final_write_three_state_products(
        iter(final_cells), final_cell_fields, output_root, assignments_root,
        libraries, demux_by_library)
    if three_state_metrics["unknown_actions"]:
        print(
            "WARNING: unknown reconciliation actions were safely retained for "
            "review: " + ";".join(
                f"{action}={three_state_metrics['unknown_actions'][action]}"
                for action in sorted(
                    three_state_metrics["unknown_actions"], key=natural_key)),
            file=sys.stderr)
    audit_output = output_root / "identity_reconciliation_candidate_audit.tsv.gz"
    audit_paths = [work / f"{product[0]}.candidate_audit.tsv.gz" for product in ordered_audits]
    if all(product[4] == candidate_fields for product in ordered_audits):
        _merge_reconciled_ledgers(audit_output, audit_paths, candidate_fields)
    else:
        _write_reconciled_cells(audit_output,
            chain.from_iterable(iter_tsv(str(path)) for path in audit_paths), candidate_fields)
    write_tsv(
        str(output_root / "identity_reconciliation_final_events.tsv"),
        final_events, event_fields)
    for field in (
            "fine_no_change_cells", "change_applied_cells",
            "review_needed_cells", "three_state_status_counts",
            "review_required_cells", "review_reason_counts",
            "changes_preliminary_to_final_production",
            "downstream_safe_changes_applied", "held_changed_cells",
            "joint_supported_held_cells",
            "joint_supported_held_ploidy_not_applicable_cells",
            "final_schema_version"):
        if field not in run_summary_fields:
            run_summary_fields.append(field)
    for row in run_summary:
        raw = clean(row.get("library"))
        library = "ALL" if raw.upper() == "ALL" else _final_library(raw)
        counts = three_state_metrics["status_counts"][library]
        row["fine_no_change_cells"] = counts[ASSIGNMENT_STATUS_FINE]
        row["change_applied_cells"] = counts[ASSIGNMENT_STATUS_APPLIED]
        row["review_needed_cells"] = counts[ASSIGNMENT_STATUS_REVIEW]
        row["three_state_status_counts"] = ";".join(
            f"{status}:{counts[status]}" for status in ASSIGNMENT_STATUSES)
        row["review_required_cells"] = three_state_metrics["review_required_counts"][library]
        reason_counts = three_state_metrics[
            "primary_review_reason_counts"][library]
        row["review_reason_counts"] = ";".join(
            f"{reason}:{reason_counts[reason]}"
            for reason in sorted(reason_counts, key=natural_key)) or "NONE"
        row["changes_preliminary_to_final_production"] = (
            three_state_metrics["preliminary_to_final_changes"][library])
        row["downstream_safe_changes_applied"] = counts[
            ASSIGNMENT_STATUS_APPLIED]
        row["held_changed_cells"] = counts[ASSIGNMENT_STATUS_REVIEW]
        row["joint_supported_held_cells"] = sum(
            count for (scope, _, _), count
            in three_state_metrics["joint_review_counts"].items()
            if scope == library)
        row["joint_supported_held_ploidy_not_applicable_cells"] = (
            three_state_metrics[
                "joint_review_ploidy_not_applicable"][library])
        row["final_schema_version"] = FINAL_SCHEMA_VERSION
    write_tsv(
        str(output_root / "identity_reconciliation_run_summary.tsv"),
        run_summary, run_summary_fields)
    write_tsv(
        str(output_root / "identity_reconciliation_event_dispositions.tsv"),
        event_dispositions, FINAL_EVENT_DISPOSITION_FIELDS)
    write_tsv(
        str(output_root / "identity_reconciliation_actionable_review.tsv.gz"),
        actionable_review, FINAL_ACTIONABLE_REVIEW_FIELDS)
    (output_root / "identity_reconciliation_phase3_summary.md").write_text(
        _final_phase3_summary_text(
            libraries, final_cells, final_events, actionable_review,
            review_input, used_review_inputs, args.evidence_mode,
            nonfinalized_worsened,
        ),
        encoding="utf-8",
    )

    status_counts = three_state_metrics["status_counts"]["ALL"]
    print(
        f"Finalized {len(final_cells)} cells, {len(final_events)} events, "
        f"{len(actionable_review)} actionable Phase 3 review rows, and "
        f"{len(review_queue)} legacy pending review rows; "
        + ", ".join(
            f"{status}={status_counts[status]}"
            for status in ASSIGNMENT_STATUSES))
    return 0


# -----------------------------------------------------------------------------
# joint-prepare / joint-aggregate
# -----------------------------------------------------------------------------

JOINT_LEDGER_SCHEMA = "joint_doublet_canonical_cell_ledger_v2"
JOINT_MANIFEST_SCHEMA = "joint_doublet_candidate_manifest_v2"
JOINT_AGGREGATE_SCHEMA = "joint_doublet_ranked_cell_ledger_v3"
JOINT_ANALYSIS_SCHEMA = "joint_doublet_post_gather_analysis_v1"


def _joint_experiment_libraries():
    from run_parameters import load_parameter_file
    experiment = load_parameter_file("joint_doublet_experiment.json")
    return (f"lib{experiment['CALIBRATION_LIBRARY']}",
            tuple(f"lib{value}" for value in experiment["FROZEN_EVALUATION_LIBRARIES"]),
            f"lib{experiment['PATHOLOGICAL_HOLDOUT_LIBRARY']}")


def _joint_open(path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") \
        if str(path).endswith(".gz") else \
        open(path, "r", encoding="utf-8", errors="replace")


def _joint_barcode(value):
    raw = clean(value).upper()
    if not raw:
        return ""
    # Joint score products have one DNA16 cell key per capture. Only the
    # documented group-1 alias may be folded into that key.
    if not re.fullmatch(r"[ACGT]{16}(?:-1)?", raw):
        return ""
    return raw[:16]


def _joint_library(value):
    match = re.search(r"(\d+)", clean(value))
    if not match:
        raise SystemExit(f"invalid library label: {value}")
    return f"lib{int(match.group(1))}"


def _joint_bool(value):
    return clean(value).lower() in {"1", "true", "yes", "y"}


def _joint_finite(value, default=math.nan):
    try:
        result = float(clean(value))
        return result if math.isfinite(result) else default
    except (TypeError, ValueError):
        return default


def _joint_read_barcodes(path):
    result = []
    raw_by_barcode = {}
    with _joint_open(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip():
                continue
            raw = line.split()[0]
            barcode = _joint_barcode(raw)
            if not barcode:
                raise SystemExit(
                    f"{path}: invalid 16-bp barcode at line {line_no}: {raw}")
            prior = raw_by_barcode.setdefault(barcode, raw)
            if prior != raw:
                raise SystemExit(
                    f"{path}: canonical barcode collision: {prior} and {raw}")
            result.append(barcode)
    if len(set(result)) != len(result):
        raise SystemExit(f"{path}: duplicate canonical barcodes")
    return result


def _joint_rows_by_barcode(path):
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return {}
    result = {}
    with _joint_open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            barcode = _joint_barcode(row.get("barcode", ""))
            if barcode:
                result[barcode] = dict(row)
    return result


def _joint_assignments(path):
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return {}
    result = {}
    with _joint_open(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 2:
                continue
            barcode = _joint_barcode(fields[0])
            if not barcode:
                continue
            result[barcode] = {
                "assignment": canonical_genotype(fields[1]),
                "type": clean(fields[2]) if len(fields) > 2 else "",
                "llr": clean(fields[3]) if len(fields) > 3 else "",
                "source_line": line_no,
            }
    return result


def _joint_runnerups(path, maximum):
    result = defaultdict(list)
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return result
    with _joint_open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            barcode = _joint_barcode(row.get("barcode", ""))
            try:
                rank = int(float(clean(row.get("rank", "0"))))
            except ValueError:
                continue
            identity = canonical_genotype(row.get("identity", ""))
            if barcode and identity and 1 <= rank <= maximum:
                result[barcode].append((rank, identity))
    for barcode in result:
        result[barcode].sort()
    return result


def _joint_expression_features(barcodes, features_path, matrix_path):
    feature_names = []
    feature_is_gex = []
    with _joint_open(features_path) as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            name = clean(fields[1] if len(fields) > 1 else fields[0])
            kind = clean(fields[2] if len(fields) > 2 else "Gene Expression")
            feature_names.append(name)
            feature_is_gex.append(kind in {"", "Gene Expression"})
    totals = [0.0] * len(barcodes)
    detected = [0] * len(barcodes)
    mitochondrial = [0.0] * len(barcodes)
    ribosomal = [0.0] * len(barcodes)
    dimensions = None
    with _joint_open(matrix_path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("%"):
                continue
            fields = line.split()
            if dimensions is None:
                if len(fields) != 3:
                    raise SystemExit(
                        f"{matrix_path}: malformed MatrixMarket dimensions")
                dimensions = tuple(int(x) for x in fields)
                if dimensions[0] != len(feature_names) or \
                        dimensions[1] != len(barcodes):
                    raise SystemExit(
                        f"{matrix_path}: dimensions {dimensions[:2]} do not "
                        f"match features/barcodes {(len(feature_names), len(barcodes))}")
                continue
            if len(fields) < 3:
                continue
            feature_index = int(fields[0]) - 1
            barcode_index = int(fields[1]) - 1
            value = float(fields[2])
            if value <= 0 or not feature_is_gex[feature_index]:
                continue
            name = feature_names[feature_index].upper()
            totals[barcode_index] += value
            detected[barcode_index] += 1
            if name.startswith("MT-"):
                mitochondrial[barcode_index] += value
            if name.startswith("RPL") or name.startswith("RPS"):
                ribosomal[barcode_index] += value
    if dimensions is None:
        raise SystemExit(f"{matrix_path}: missing MatrixMarket dimensions")
    return {
        barcode: {
            "rna_total_counts": totals[index],
            "rna_detected_features": detected[index],
            "rna_mitochondrial_counts": mitochondrial[index],
            "rna_ribosomal_counts": ribosomal[index],
            "rna_mitochondrial_fraction": (
                mitochondrial[index] / totals[index]
                if totals[index] > 0 else math.nan),
        }
        for index, barcode in enumerate(barcodes)
    }


def _joint_fragment_features(path, selected_barcodes=None):
    selected = set(selected_barcodes) if selected_barcodes is not None else None
    result = defaultdict(lambda: {
        "atac_fragment_records": 0,
        "atac_fragments": 0.0,
        "atac_cut_sites": 0.0,
        "atac_nucleosome_free_fragments": 0.0,
        "atac_mononucleosome_fragments": 0.0,
    })
    aliases = {}
    with _joint_open(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 4:
                continue
            barcode = _joint_barcode(fields[3])
            if not barcode:
                continue
            if selected is not None and barcode not in selected:
                continue
            raw = clean(fields[3])
            prior = aliases.setdefault(barcode, raw)
            if prior != raw:
                raise SystemExit(
                    f"{path}: canonical barcode collision at line {line_no}: "
                    f"{prior} and {raw}")
            try:
                start, end = int(fields[1]), int(fields[2])
                weight = float(fields[4]) if len(fields) > 4 else 1.0
            except ValueError:
                continue
            if end <= start or weight <= 0 or not math.isfinite(weight):
                continue
            row = result[barcode]
            row["atac_fragment_records"] += 1
            row["atac_fragments"] += weight
            row["atac_cut_sites"] += 2.0 * weight
            length = end - start
            if length < 147:
                row["atac_nucleosome_free_fragments"] += weight
            if 180 <= length <= 247:
                row["atac_mononucleosome_fragments"] += weight
    for row in result.values():
        denominator = row["atac_mononucleosome_fragments"]
        row["atac_nfr_to_mono_ratio"] = (
            row["atac_nucleosome_free_fragments"] / denominator
            if denominator > 0 else math.nan)
    return dict(result)


def _joint_load_rates(path):
    result = {}
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return result
    with _joint_open(path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 2:
                continue
            barcode = _joint_barcode(fields[0])
            rate = _joint_finite(fields[1])
            if barcode and math.isfinite(rate) and 0 <= rate <= 1:
                result[barcode] = min(rate, 0.99)
    return result


def _joint_load_profile(path):
    profile = {}
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return profile
    with _joint_open(path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 2:
                continue
            value = _joint_finite(fields[1])
            if math.isfinite(value) and value > 0 and clean(fields[0]) != "-1":
                profile[clean(fields[0])] = profile.get(clean(fields[0]), 0.0) + value
    total = sum(profile.values())
    return {key: value / total for key, value in profile.items()} \
        if total > 0 else {}


def _joint_load_samples(path):
    samples = []
    with _joint_open(path) as handle:
        for line in handle:
            sample = clean(line.split()[0] if line.split() else "")
            if sample:
                samples.append(sample)
    if not samples or len(samples) != len(set(samples)):
        raise SystemExit(f"{path}: sample vector must be nonempty and unique")
    return samples


def _joint_copy_vector(state):
    components = donor_components(canonical_genotype(state))
    counts = Counter(components)
    return ",".join(
        f"{donor}:{counts[donor]}" for donor in sorted(counts, key=natural_key))


def _joint_weight_vector(profile):
    return ",".join(
        f"{donor}:{profile[donor]:.17g}"
        for donor in sorted(profile, key=natural_key))


def _joint_pool_state_catalog(path, library):
    physical_states = set()
    component_states = set()
    with _joint_open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        library_field = next(
            (field for field in fields
             if re.sub(r"[^a-z0-9]", "", field.lower())
             in {"library", "libraryid", "lib"}), fields[0] if fields else "")
        identity_field = next(
            (field for field in fields
             if re.sub(r"[^a-z0-9]", "", field.lower())
             in {"cellidentities", "identities", "genotypes"}),
            fields[1] if len(fields) > 1 else "")
        for row in reader:
            try:
                row_library = _joint_library(row.get(library_field, ""))
            except SystemExit:
                continue
            if row_library != library:
                continue
            for token in re.split(r"[,;]", clean(row.get(identity_field, ""))):
                state = canonical_genotype(token)
                if state and not state.startswith("M{"):
                    physical_states.add(state)
                    component_states.update(donor_components(state))
    if not physical_states:
        raise SystemExit(
            f"{path}: no legal biological states resolved for {library}")
    return {
        "physical_states": sorted(physical_states, key=natural_key),
        "component_states": sorted(component_states, key=natural_key),
    }


def _joint_pool_states(path, library):
    """Legacy union retained for backward-compatible callers."""
    catalog = _joint_pool_state_catalog(path, library)
    return sorted(
        set(catalog["physical_states"]) | set(catalog["component_states"]),
        key=natural_key)


def _joint_candidate_relationship(locked, candidate, physical_states):
    locked_counts = Counter(donor_components(canonical_genotype(locked)))
    candidate_counts = Counter(donor_components(canonical_genotype(candidate)))
    if not candidate_counts:
        return "UNAVAILABLE"
    new_donors = sorted(set(candidate_counts) - set(locked_counts), key=natural_key)
    if new_donors:
        relationship = "CONTAINS_NEW_DONOR"
    else:
        locked_total = sum(locked_counts.values())
        candidate_total = sum(candidate_counts.values())
        same_proportions = locked_total > 0 and candidate_total > 0 and all(
            locked_counts[donor] * candidate_total ==
            candidate_counts[donor] * locked_total
            for donor in set(locked_counts) | set(candidate_counts))
        relationship = (
            "GENETICALLY_IDENTICAL_NO_CHANGE" if same_proportions else
            "EXISTING_COMPONENT_REWEIGHTING")
    if candidate in physical_states:
        return f"PHYSICAL_POOL_STATE__{relationship}"
    return f"COMPONENT_ONLY_NONPHYSICAL__{relationship}"


def _joint_disposition(row):
    for field in ("assignment_status", "downstream_assignment_status"):
        value = clean(row.get(field, "")).upper()
        if value:
            return value
    if _joint_bool(row.get("reassignment_applied", "")) or \
            _joint_bool(row.get("reconciliation_reassignment_applied", "")):
        return "CHANGE_APPLIED"
    action = clean(
        row.get("final_action", "") or
        row.get("reconciliation_final_action", "")).upper()
    confidence = clean(
        row.get("decision_confidence", "") or
        row.get("reconciliation_decision_confidence", "")).upper()
    if "REVIEW" in action or "CONFLICT" in action or \
            confidence in {"CONFLICTED", "INSUFFICIENT"}:
        return "REVIEW_NEEDED"
    return "FINE_NO_CHANGE"


def _joint_uncertain(assignment, diagnostic, observed, llr_threshold):
    if not observed or not assignment or not assignment.get("assignment"):
        return True
    resolved = clean(diagnostic.get("selection_resolved", ""))
    if resolved and resolved.lower() not in {"1", "true", "yes"}:
        return True
    llr = _joint_finite(
        diagnostic.get("llr_vs_runner_up", assignment.get("llr", "")))
    return not math.isfinite(llr) or llr < llr_threshold


def _joint_modality_relation(rna_assignment, atac_assignment):
    rna = canonical_genotype(rna_assignment)
    atac = canonical_genotype(atac_assignment)
    if not rna and not atac:
        return "BOTH_MISSING"
    if not rna:
        return "RNA_MISSING"
    if not atac:
        return "ATAC_MISSING"
    return "AGREE" if rna == atac else "DISAGREE"


def joint_prepare_parse_args():
    parser = argparse.ArgumentParser(
        description="Build one canonical library+16bp-barcode joint-doublet ledger and candidate manifests.")
    parser.add_argument("--library", required=True)
    parser.add_argument("--rna-barcodes", required=True)
    parser.add_argument("--rna-features", required=True)
    parser.add_argument("--rna-matrix", required=True)
    parser.add_argument("--rna-samples", required=True)
    parser.add_argument("--rna-assignments", required=True)
    parser.add_argument("--rna-diagnostics", required=True)
    parser.add_argument("--rna-runner-ups", default="")
    parser.add_argument("--atac-fragments", required=True)
    parser.add_argument("--atac-samples", required=True)
    parser.add_argument("--atac-assignments", required=True)
    parser.add_argument("--atac-diagnostics", required=True)
    parser.add_argument("--atac-runner-ups", default="")
    parser.add_argument("--reconciled-assignments", required=True)
    parser.add_argument("--reconciled-cells", required=True)
    parser.add_argument("--technical-candidates", default="")
    parser.add_argument("--ploidy-calls", default="")
    parser.add_argument("--ambient-rates", default="")
    parser.add_argument("--ambient-profile", default="")
    parser.add_argument("--pool-combinations", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--max-runner-ups", type=int, default=8)
    parser.add_argument("--uncertain-llr", type=float, default=20.0)
    parser.add_argument(
        "--candidate-policy", choices=["LEGACY_NOMINATED", "DERIVATIVE_COMPLETE"],
        default="LEGACY_NOMINATED",
        help=("Legacy data-dependent nomination or one complete, identical "
              "RNA/ATAC menu built from legal physical pool states and their "
              "component-only states."))
    return parser.parse_args()


def joint_prepare_main():
    args = joint_prepare_parse_args()
    calibration_library, heldout_libraries, pathological_library = _joint_experiment_libraries()
    library = _joint_library(args.library)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rna_barcodes = _joint_read_barcodes(args.rna_barcodes)
    expression = _joint_expression_features(
        rna_barcodes, args.rna_features, args.rna_matrix)
    rna_assignments = _joint_assignments(args.rna_assignments)
    atac_assignments = _joint_assignments(args.atac_assignments)
    frozen_assignments = _joint_assignments(args.reconciled_assignments)
    rna_diagnostics = _joint_rows_by_barcode(args.rna_diagnostics)
    atac_diagnostics = _joint_rows_by_barcode(args.atac_diagnostics)
    reconciled = _joint_rows_by_barcode(args.reconciled_cells)
    ploidy = _joint_rows_by_barcode(args.ploidy_calls)
    rna_runnerups = _joint_runnerups(
        args.rna_runner_ups, args.max_runner_ups)
    atac_runnerups = _joint_runnerups(
        args.atac_runner_ups, args.max_runner_ups)
    # A capture's filtered RNA roster defines the cell rows. Stale or
    # off-roster ATAC calls can never add a droplet to the joint cell menu.
    canonical_barcodes = set(rna_barcodes)
    reported_atac = set(atac_assignments) | set(atac_diagnostics) | set(atac_runnerups)
    atac_observed = canonical_barcodes & reported_atac
    fragments = _joint_fragment_features(
        args.atac_fragments, canonical_barcodes)
    ambient_rates = _joint_load_rates(args.ambient_rates)
    ambient_profile = _joint_load_profile(args.ambient_profile)
    rna_samples = set(_joint_load_samples(args.rna_samples))
    atac_samples = set(_joint_load_samples(args.atac_samples)) \
        if os.path.isfile(args.atac_samples) else set()
    ambient_profile = {
        donor: weight for donor, weight in ambient_profile.items()
        if donor in rna_samples
    }
    ambient_total = sum(ambient_profile.values())
    if ambient_total > 0:
        ambient_profile = {
            donor: weight / ambient_total
            for donor, weight in ambient_profile.items()
        }
    ambient_vector = _joint_weight_vector(ambient_profile)
    state_catalog = _joint_pool_state_catalog(args.pool_combinations, library)
    physical_states = set(state_catalog["physical_states"])
    component_states = set(state_catalog["component_states"])
    legal_states = sorted(physical_states | component_states, key=natural_key)
    candidate_states = sorted(
        set(legal_states) | rna_samples | atac_samples, key=natural_key)
    candidate_state_set = set(candidate_states)

    technical = defaultdict(list)
    if args.technical_candidates and os.path.isfile(args.technical_candidates):
        with _joint_open(args.technical_candidates) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                barcode = _joint_barcode(row.get("barcode", ""))
                if barcode:
                    technical[barcode].append(dict(row))

    barcode_universe = sorted(canonical_barcodes, key=natural_key)
    ledger_rows = []
    rna_called = set(rna_barcodes)
    for barcode in barcode_universe:
        rna_assignment = rna_assignments.get(barcode, {})
        atac_assignment = atac_assignments.get(barcode, {})
        frozen = frozen_assignments.get(barcode, {})
        rec = reconciled.get(barcode, {})
        ploidy_row = ploidy.get(barcode, {})
        expression_row = expression.get(barcode, {})
        fragment_row = fragments.get(barcode, {})
        locked = canonical_genotype(
            frozen.get("assignment", "") or
            rec.get("reconciled_donor_genotype", ""))
        rate = ambient_rates.get(barcode, math.nan)
        ambient_status = (
            "AVAILABLE" if math.isfinite(rate) and ambient_profile else
            "RATE_AVAILABLE_PROFILE_MISSING" if math.isfinite(rate) else
            "PROFILE_AVAILABLE_RATE_MISSING" if ambient_profile else
            "UNAVAILABLE")
        technical_classes = sorted({
            clean(row.get("technical_class", ""))
            for row in technical.get(barcode, [])
            if clean(row.get("technical_class", ""))
        }, key=natural_key)
        ledger_rows.append({
            "schema_version": JOINT_LEDGER_SCHEMA,
            "library": library,
            "barcode": barcode,
            "cohort_role": (
                "CALIBRATION_TUNING_ONLY" if library == calibration_library else
                "HELD_OUT_FROZEN_EVALUATION"
                if library in heldout_libraries else
                "HELD_OUT_PATHOLOGICAL_INTERPRET_LAST"
                if library == pathological_library else
                "ALL40_FEATURE_EXTRACTION_AND_FROZEN_APPLICATION"),
            "rna_called": barcode in rna_called,
            "atac_observed": barcode in atac_observed,
            "rna_modality_status": (
                "OBSERVED" if barcode in rna_called else "MISSING"),
            "atac_modality_status": (
                "OBSERVED" if barcode in atac_observed else
                "FRAGMENTS_ONLY_NOT_CELL_EVIDENCE" if barcode in fragments else
                "MISSING_NOT_SINGLET"),
            "rna_assignment": rna_assignment.get("assignment", ""),
            "rna_assignment_type": rna_assignment.get("type", ""),
            "rna_assignment_llr": rna_assignment.get("llr", ""),
            "rna_selection_resolved": rna_diagnostics.get(
                barcode, {}).get("selection_resolved", ""),
            "rna_runnerup_llr": rna_diagnostics.get(
                barcode, {}).get("llr_vs_runner_up", ""),
            "atac_assignment": atac_assignment.get("assignment", ""),
            "atac_assignment_type": atac_assignment.get("type", ""),
            "atac_assignment_llr": atac_assignment.get("llr", ""),
            "atac_selection_resolved": atac_diagnostics.get(
                barcode, {}).get("selection_resolved", ""),
            "atac_runnerup_llr": atac_diagnostics.get(
                barcode, {}).get("llr_vs_runner_up", ""),
            "demux_modality_relation": _joint_modality_relation(
                rna_assignment.get("assignment", ""),
                atac_assignment.get("assignment", "")),
            "reconciled_identity_locked": locked,
            "identity_disposition": _joint_disposition(rec),
            "identity_source": (
                "FROZEN_RECONCILED_ASSIGNMENT" if locked else "UNAVAILABLE"),
            "ambient_rate": rate,
            "ambient_status": ambient_status,
            "biological_ploidy": clean(
                rec.get("reconciled_biological_ploidy", "")),
            "biological_state": clean(rec.get("reconciled_state", "")),
            "reconciled_droplet_state": clean(
                rec.get("reconciled_droplet_state", "")),
            "current_droplet_flag": clean(rec.get("current_droplet_flag", "")),
            "explicit_multiplet_evidence": clean(
                rec.get("explicit_multiplet_evidence", "")),
            "occupancy_resolution_status": clean(
                rec.get("occupancy_resolution_status", "")),
            "competing_technical_state": clean(
                rec.get("competing_technical_state", "")),
            "biological_fusion_context": clean(
                rec.get("mt_verification_mode", "") or
                rec.get("species_relation", "")),
            "reconciliation_action": clean(
                rec.get("reconciliation_final_action", "") or
                rec.get("final_action", "")),
            "reconciliation_confidence": clean(
                rec.get("reconciliation_decision_confidence", "") or
                rec.get("decision_confidence", "")),
            "ploidy_call": clean(
                ploidy_row.get("ploidy_call", "") or
                rec.get("nn_ploidy_call", "")),
            "ploidy_probability": clean(
                ploidy_row.get("ploidy_probability", "") or
                rec.get("nn_prob_tetraploid", "")),
            "ploidy_qc_pass": clean(
                ploidy_row.get("qc_pass", "") or rec.get("nn_qc_pass", "")),
            "technical_occupancy_candidate_count": len(technical.get(barcode, [])),
            "technical_occupancy_candidate_classes": (
                ",".join(technical_classes) if technical_classes else "NONE"),
            **{
                field: expression_row.get(
                    field,
                    (0 if field != "rna_mitochondrial_fraction" else math.nan)
                    if barcode in rna_called else math.nan)
                for field in (
                    "rna_total_counts", "rna_detected_features",
                    "rna_mitochondrial_counts", "rna_ribosomal_counts",
                    "rna_mitochondrial_fraction")
            },
            **{
                field: fragment_row.get(field, 0 if barcode in fragments else math.nan)
                for field in (
                    "atac_fragment_records", "atac_fragments", "atac_cut_sites",
                    "atac_nucleosome_free_fragments",
                    "atac_mononucleosome_fragments", "atac_nfr_to_mono_ratio")
            },
        })

    ledger_fields = list(ledger_rows[0]) if ledger_rows else [
        "schema_version", "library", "barcode"]
    write_tsv(
        str(output_dir / f"{library}.cell_ledger.tsv.gz"),
        ledger_rows, ledger_fields)
    write_headerless_tsv(
        str(output_dir / f"{library}.atac_union_barcodes.tsv"),
        ([barcode] for barcode in barcode_universe))

    manifest_rows = []
    exhaustive_cells = set()
    ledger_by_barcode = {row["barcode"]: row for row in ledger_rows}
    for barcode in barcode_universe:
        ledger = ledger_by_barcode[barcode]
        locked = canonical_genotype(ledger["reconciled_identity_locked"])
        if not locked or locked.startswith("M{") or not _joint_copy_vector(locked):
            continue
        nominations = defaultdict(lambda: {"origins": set(), "modalities": set()})

        def nominate(raw_state, origin, modality):
            state = canonical_genotype(raw_state)
            if not state or state.startswith("M{"):
                return
            candidates = []
            if state in candidate_state_set:
                candidates.append(state)
            locked_components = Counter(donor_components(locked))
            for donor in donor_components(state):
                if donor in candidate_state_set:
                    candidates.append(donor)
                if locked_components[donor] > 0:
                    locked_components[donor] -= 1
            for candidate in candidates:
                nominations[candidate]["origins"].add(origin)
                nominations[candidate]["modalities"].add(modality)

        if args.candidate_policy == "DERIVATIVE_COMPLETE":
            for state in legal_states:
                nominations[state]["origins"].add(
                    "DERIVATIVE_COMPLETE_LEGAL_STATE_POLICY")
                nominations[state]["modalities"].add("RNA_AND_ATAC_COMPLETE_MENU")

        nominate(locked, "SAME_STATE_OCCUPANCY", "OCCUPANCY")
        for modality, assignment, diagnostic, runnerups in (
                ("RNA", rna_assignments.get(barcode, {}),
                 rna_diagnostics.get(barcode, {}), rna_runnerups.get(barcode, [])),
                ("ATAC", atac_assignments.get(barcode, {}),
                 atac_diagnostics.get(barcode, {}), atac_runnerups.get(barcode, []))):
            if args.candidate_policy == "LEGACY_NOMINATED":
                nominate(assignment.get("assignment", ""),
                         f"{modality}_WINNER", modality)
                nominate(diagnostic.get("candidate_identity", ""),
                         f"{modality}_DIAGNOSTIC_WINNER", modality)
                nominate(diagnostic.get("worst_competitor", ""),
                         f"{modality}_WORST_COMPETITOR", modality)
                for rank, identity in runnerups:
                    nominate(identity, f"{modality}_RUNNER_UP_{rank}", modality)
        if args.candidate_policy == "LEGACY_NOMINATED":
            for row in technical.get(barcode, []):
                nominate(row.get("donor_composition", ""),
                         "TECHNICAL_MULTIPLET_CANDIDATE", "OCCUPANCY")
                nominate(row.get("additional_donor", ""),
                         "TECHNICAL_ADDITIONAL_DONOR", "OCCUPANCY")

        rna_uncertain = _joint_uncertain(
            rna_assignments.get(barcode, {}), rna_diagnostics.get(barcode, {}),
            barcode in rna_called, args.uncertain_llr)
        atac_uncertain = _joint_uncertain(
            atac_assignments.get(barcode, {}), atac_diagnostics.get(barcode, {}),
            barcode in atac_observed, args.uncertain_llr)
        exhaustive = rna_uncertain or atac_uncertain or \
            ledger["demux_modality_relation"] == "DISAGREE"
        if exhaustive and args.candidate_policy == "LEGACY_NOMINATED":
            exhaustive_cells.add(barcode)
            for state in candidate_states:
                nominations[state]["origins"].add("UNCERTAINTY_EXHAUSTIVE_FALLBACK")
                nominations[state]["modalities"].add("FALLBACK")

        for second_state in sorted(nominations, key=natural_key):
            info = nominations[second_state]
            common = {
                "schema_version": JOINT_MANIFEST_SCHEMA,
                "library": library,
                "barcode": barcode,
                "candidate_id": f"{library}:{barcode}:K2:{second_state}",
                "locked_state": locked,
                "locked_copy_vector": _joint_copy_vector(locked),
                "second_state": second_state,
                "second_copy_vector": _joint_copy_vector(second_state),
                "candidate_origin": ",".join(
                    sorted(info["origins"], key=natural_key)),
                "exhaustive_fallback": exhaustive,
                "nomination_modalities": ",".join(
                    sorted(info["modalities"], key=natural_key)),
                "candidate_policy": args.candidate_policy,
                "physical_pool_state": second_state in physical_states,
                "component_only_state": (
                    second_state in component_states and
                    second_state not in physical_states),
                "structural_added_state_relationship":
                    _joint_candidate_relationship(
                        locked, second_state, physical_states),
            }
            rate = ambient_rates.get(barcode, math.nan)
            rna_row = dict(common)
            rna_row.update({
                "rho": rate if math.isfinite(rate) else 0.0,
                "ambient_copy_vector": ambient_vector,
                "ambient_status": (
                    "AVAILABLE" if math.isfinite(rate) and ambient_vector else
                    "UNAVAILABLE_RHO_ZERO"),
            })
            atac_row = dict(common)
            atac_row.update({
                "rho": 0.0,
                "ambient_copy_vector": "",
                "ambient_status": "ATAC_AMBIENT_NOT_ESTIMATED",
            })
            manifest_rows.append((rna_row, atac_row))

    manifest_fields = [
        "schema_version", "library", "barcode", "candidate_id",
        "locked_state", "locked_copy_vector", "second_state",
        "second_copy_vector", "candidate_origin", "exhaustive_fallback",
        "nomination_modalities", "rho", "ambient_copy_vector", "ambient_status",
        "candidate_policy", "physical_pool_state", "component_only_state",
        "structural_added_state_relationship",
    ]
    write_tsv(
        str(output_dir / f"{library}.rna_joint_manifest.tsv.gz"),
        (rows[0] for rows in manifest_rows), manifest_fields)
    write_tsv(
        str(output_dir / f"{library}.atac_joint_manifest.tsv.gz"),
        (rows[1] for rows in manifest_rows), manifest_fields)
    summary = [{
        "schema_version": JOINT_LEDGER_SCHEMA,
        "library": library,
        "canonical_cells": len(barcode_universe),
        "rna_called_cells": len(rna_called),
        "atac_observed_cells": len(atac_observed),
        "rna_called_missing_atac": len(rna_called - atac_observed),
        "atac_observed_not_rna_called": len(reported_atac - rna_called),
        "frozen_identity_available": sum(
            bool(row["reconciled_identity_locked"]) for row in ledger_rows),
        "candidate_rows": len(manifest_rows),
        "exhaustive_fallback_cells": len(exhaustive_cells),
        "ambient_rates_available": len(ambient_rates),
        "ambient_profile_donors": len(ambient_profile),
        "candidate_second_states": len(candidate_states),
        "candidate_policy": args.candidate_policy,
        "physical_pool_states": len(physical_states),
        "component_only_states": len(component_states - physical_states),
        "atac_observed_basis": (
            "ATAC_DEMUX_ASSIGNMENT_OR_DIAGNOSTIC_OR_RUNNER_UP"),
        "canonical_cells_with_fragment_qc": len(fragments),
    }]
    write_tsv(
        str(output_dir / f"{library}.prepare_summary.tsv"),
        summary, list(summary[0]))
    print(
        f"Prepared {library}: {len(barcode_universe)} cells, "
        f"{len(manifest_rows)} K2 candidates")
    return 0


def _joint_quantile(values, probability):
    ordered = sorted(value for value in values if math.isfinite(value))
    if not ordered:
        return math.nan
    position = probability * (len(ordered) - 1)
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    if lower == upper:
        return ordered[lower]
    fraction = position - lower
    return ordered[lower] * (1 - fraction) + ordered[upper] * fraction


def _joint_robust_parameters(values):
    finite = sorted(value for value in values if math.isfinite(value))
    if not finite:
        return math.nan, math.nan
    median = statistics.median(finite)
    mad = statistics.median(abs(value - median) for value in finite)
    scale = 1.4826 * mad
    if not math.isfinite(scale) or scale <= 0:
        scale = statistics.pstdev(finite) if len(finite) > 1 else 1.0
    if not math.isfinite(scale) or scale <= 0:
        scale = 1.0
    return median, scale


def _joint_percentile(value, reference):
    if not math.isfinite(value) or not reference:
        return math.nan
    return bisect.bisect_right(reference, value) / len(reference)


def _joint_score_rows(path, modality):
    if not path.is_file() or path.stat().st_size == 0:
        return
    for row in read_tsv(str(path)):
        base = {
            key: row.get(key, "")
            for key in (
                "schema_version", "library", "barcode", "candidate_id",
                "locked_state", "locked_copy_vector", "second_state",
                "second_copy_vector", "candidate_origin", "exhaustive_fallback",
                "nomination_modalities", "candidate_policy",
                "physical_pool_state", "component_only_state",
                "structural_added_state_relationship")
        }
        for key, value in row.items():
            if key not in base and key not in {"library", "barcode", "candidate_id"}:
                base[f"{modality}_{key}"] = value
        yield base


def joint_aggregate_parse_args():
    calibration_library, _, _ = _joint_experiment_libraries()
    parser = argparse.ArgumentParser(
        description=f"Calibrate on Library {calibration_library[3:]} and build the frozen all-library ranked joint-doublet ledger.")
    parser.add_argument("--input-root", default="")
    parser.add_argument(
        "--input-manifest", default="",
        help=("Optional explicit per-library source roster with cell_ledger, "
              "RNA/ATAC manifest, and RNA/ATAC score paths."))
    parser.add_argument("--output-root", required=True)
    parser.add_argument("--libraries", nargs="+", required=True)
    parser.add_argument("--calibration-library", default=calibration_library[3:])
    parser.add_argument(
        "--allow-missing", action="store_true",
        help=("Warn and preserve incomplete scientific status when an expected "
              "input is absent instead of aborting the remaining aggregation."))
    return parser.parse_args()


JOINT_AGGREGATE_SOURCE_FIELDS = (
    "library", "cell_ledger", "rna_manifest", "atac_manifest",
    "rna_scores", "atac_scores",
)


def _joint_aggregate_sources(args, libraries):
    """Resolve explicit inputs without assuming they share one stage root."""
    if args.input_manifest:
        manifest_path = Path(args.input_manifest)
        if not manifest_path.is_file():
            raise SystemExit(f"missing joint-aggregate input manifest: {manifest_path}")
        sources = {}
        for row in read_tsv(str(manifest_path)):
            library = _joint_library(row.get("library", ""))
            if library in sources:
                raise SystemExit(
                    f"{manifest_path}: duplicate source row for {library}")
            sources[library] = {
                field: Path(row.get(field, "")) if row.get(field, "") else None
                for field in JOINT_AGGREGATE_SOURCE_FIELDS[1:]
            }
        return sources
    if not args.input_root:
        raise SystemExit("joint-aggregate requires --input-root or --input-manifest")
    input_root = Path(args.input_root)
    return {
        library: {
            "cell_ledger": input_root / library /
                f"{library}.cell_ledger.tsv.gz",
            "rna_manifest": input_root / library /
                f"{library}.rna_joint_manifest.tsv.gz",
            "atac_manifest": input_root / library /
                f"{library}.atac_joint_manifest.tsv.gz",
            "rna_scores": input_root / library /
                f"{library}.rna_joint_scores.tsv.gz",
            "atac_scores": input_root / library /
                f"{library}.atac_joint_scores.tsv.gz",
        }
        for library in libraries
    }


def joint_aggregate_main():
    args = joint_aggregate_parse_args()
    _, heldout_libraries, pathological_library = _joint_experiment_libraries()
    output_root = Path(args.output_root)
    output_root.mkdir(parents=True, exist_ok=True)
    libraries = [_joint_library(value) for value in args.libraries]
    calibration_library = _joint_library(args.calibration_library)
    if calibration_library not in libraries:
        raise SystemExit(
            "joint-aggregate requires the selected calibration library in --libraries")

    sources = _joint_aggregate_sources(args, libraries)
    warnings = []

    def expected_path(library, field):
        path = sources.get(library, {}).get(field)
        if path is not None and path.is_file() and path.stat().st_size > 0:
            return path
        message = {
            "library": library, "input_role": field,
            "path": str(path) if path is not None else "UNRESOLVED",
            "warning": "MISSING_OR_EMPTY_EXPECTED_INPUT",
        }
        warnings.append(message)
        if not args.allow_missing:
            raise SystemExit(
                f"missing or empty {field} for {library}: {message['path']}")
        return None

    ledgers = []
    ledger_by_key = {}
    candidate_by_key = {}
    for library in libraries:
        ledger_path = expected_path(library, "cell_ledger")
        if ledger_path is not None:
            for row in read_tsv(str(ledger_path)):
                row = dict(row)
                key = (library, row.get("barcode", ""))
                if key in ledger_by_key:
                    raise SystemExit(
                        f"{ledger_path}: duplicate canonical cell {library}:{key[1]}")
                ledgers.append(row)
                ledger_by_key[key] = row
        for modality in ("rna", "atac"):
            score_path = expected_path(library, f"{modality}_scores")
            if score_path is not None:
                seen_score_keys = set()
                for row in _joint_score_rows(score_path, modality):
                    key = (library, row["barcode"], row["candidate_id"])
                    if key in seen_score_keys:
                        raise SystemExit(
                            f"{score_path}: duplicate candidate key "
                            f"{library}:{row['barcode']}:{row['candidate_id']}")
                    seen_score_keys.add(key)
                    candidate_by_key.setdefault(key, {}).update(row)
            manifest_path = expected_path(library, f"{modality}_manifest")
            if manifest_path is None:
                continue
            seen_manifest_keys = set()
            for row in read_tsv(str(manifest_path)):
                key = (library, row["barcode"], row["candidate_id"])
                if key in seen_manifest_keys:
                    raise SystemExit(
                        f"{manifest_path}: duplicate candidate key "
                        f"{library}:{row['barcode']}:{row['candidate_id']}")
                seen_manifest_keys.add(key)
                target = candidate_by_key.setdefault(key, {})
                for field in (
                        "library", "barcode", "candidate_id", "locked_state",
                        "locked_copy_vector", "second_state", "second_copy_vector",
                        "candidate_origin", "exhaustive_fallback",
                        "nomination_modalities", "candidate_policy",
                        "physical_pool_state", "component_only_state",
                        "structural_added_state_relationship"):
                    value = row.get(field, "")
                    prior = target.get(field, "")
                    if prior and value and prior != value:
                        warnings.append({
                            "library": library,
                            "input_role": f"{modality}_manifest",
                            "path": str(manifest_path),
                            "warning": (
                                "RNA_ATAC_OR_SCORE_MANIFEST_FIELD_MISMATCH:"
                                f"{field}:{row['barcode']}:{row['candidate_id']}"),
                        })
                    if value or not prior:
                        target[field] = value

    warning_fields = ("library", "input_role", "path", "warning")
    write_tsv(
        str(output_root / "joint_doublet_aggregate_warnings.tsv"),
        warnings, warning_fields)

    calibration_cells = [
        row for row in ledgers
        if row.get("library") == calibration_library and
        donor_components(canonical_genotype(
            row.get("reconciled_identity_locked", "")))]
    if not calibration_cells:
        message = {
            "library": calibration_library,
            "input_role": "cell_ledger",
            "path": str(sources.get(calibration_library, {}).get(
                "cell_ledger") or "UNRESOLVED"),
            "warning": "NO_CALIBRATION_CELLS_WITH_FROZEN_IDENTITY",
        }
        warnings.append(message)
        if not args.allow_missing:
            raise SystemExit(
                f"{calibration_library} has no canonical cells with a frozen identity")
    feature_names = (
        "rna_total_counts", "rna_detected_features",
        "atac_fragments", "atac_fragment_records")
    feature_values = {
        feature: [
            math.log1p(max(_joint_finite(row.get(feature, ""), 0.0), 0.0))
            for row in calibration_cells
            if math.isfinite(_joint_finite(row.get(feature, "")))
        ]
        for feature in feature_names
    }
    feature_parameters = {
        feature: _joint_robust_parameters(feature_values[feature])
        for feature in feature_names
    }

    occupancy_by_cell = {}
    for row in ledgers:
        z_values = {}
        for feature in feature_names:
            value = _joint_finite(row.get(feature, ""))
            median, scale = feature_parameters[feature]
            z_values[feature] = (
                (math.log1p(max(value, 0.0)) - median) / scale
                if math.isfinite(value) and math.isfinite(median) else math.nan)
        rna_z = statistics.mean([
            z_values[name] for name in feature_names[:2]
            if math.isfinite(z_values[name])]) if any(
                math.isfinite(z_values[name]) for name in feature_names[:2]) else math.nan
        atac_z = statistics.mean([
            z_values[name] for name in feature_names[2:]
            if math.isfinite(z_values[name])]) if any(
                math.isfinite(z_values[name]) for name in feature_names[2:]) else math.nan
        available = [value for value in (rna_z, atac_z) if math.isfinite(value)]
        combined = statistics.mean(available) if available else math.nan
        occupancy_by_cell[(row["library"], row["barcode"])] = (
            rna_z, atac_z, combined)
    occupancy_reference = sorted(
        occupancy_by_cell[(calibration_library, row["barcode"])][2]
        for row in calibration_cells
        if math.isfinite(occupancy_by_cell[(calibration_library, row["barcode"])][2]))

    # The calibration distribution is one best nested-model improvement per
    # Library-25 cell and assay. Candidate multiplicity therefore cannot make
    # the reference distribution artificially more extreme.
    calibration_channels = {
        "site": {
            "status_suffix": "score_status",
            "delta_suffix": "delta_site_balanced_log_likelihood_k2_minus_k1",
        },
        "molecule": {
            "status_suffix": "molecule_score_status",
            "delta_suffix": "molecule_balanced_delta_log_likelihood_k2_minus_k1",
        },
    }
    best_calibration_delta = {
        evidence: {
            modality: defaultdict(lambda: -math.inf)
            for modality in ("rna", "atac")
        }
        for evidence in calibration_channels
    }
    for row in candidate_by_key.values():
        if row.get("library") != calibration_library:
            continue
        for evidence, channel in calibration_channels.items():
            for modality in ("rna", "atac"):
                status = clean(row.get(
                    f"{modality}_{channel['status_suffix']}", "")).upper()
                delta = _joint_finite(row.get(
                    f"{modality}_{channel['delta_suffix']}", ""))
                if status == "AVAILABLE" and math.isfinite(delta):
                    barcode = row["barcode"]
                    best_calibration_delta[evidence][modality][barcode] = max(
                        best_calibration_delta[evidence][modality][barcode], delta)
    delta_reference = {
        evidence: {
            modality: sorted(
                value for value in
                best_calibration_delta[evidence][modality].values()
                if math.isfinite(value))
            for modality in ("rna", "atac")
        }
        for evidence in calibration_channels
    }
    if not delta_reference["site"]["rna"] and not delta_reference["site"]["atac"]:
        warnings.append({
            "library": calibration_library,
            "input_role": "rna_scores,atac_scores",
            "path": "SEE_EXPLICIT_SOURCE_ROSTER",
            "warning": "NO_AVAILABLE_SITE_CALIBRATION_SCORES",
        })
        if not args.allow_missing:
            raise SystemExit(
                f"{calibration_library} has no available RNA or ATAC joint-doublet scores")
    if not delta_reference["molecule"]["rna"] or \
            not delta_reference["molecule"]["atac"]:
        warnings.append({
            "library": calibration_library,
            "input_role": "rna_scores,atac_scores",
            "path": "SEE_EXPLICIT_SOURCE_ROSTER",
            "warning": "MOLECULE_CALIBRATION_REFERENCE_INCOMPLETE",
        })

    candidate_rows = []
    candidates_by_cell = defaultdict(list)
    for key in sorted(candidate_by_key, key=lambda item: (
            natural_key(item[0]), natural_key(item[1]), natural_key(item[2]))):
        row = dict(candidate_by_key[key])
        library, barcode, _ = key
        percentiles = {"site": {}, "molecule": {}}
        for modality in ("rna", "atac"):
            site_status = clean(
                row.get(f"{modality}_score_status", "")).upper()
            site_delta = _joint_finite(row.get(
                f"{modality}_delta_site_balanced_log_likelihood_k2_minus_k1", ""))
            molecule_status = clean(
                row.get(f"{modality}_molecule_score_status", "")).upper()
            molecule_delta = _joint_finite(row.get(
                f"{modality}_molecule_balanced_delta_log_likelihood_k2_minus_k1", ""))
            percentiles["site"][modality] = _joint_percentile(
                site_delta, delta_reference["site"][modality]) \
                if site_status == "AVAILABLE" else math.nan
            percentiles["molecule"][modality] = _joint_percentile(
                molecule_delta, delta_reference["molecule"][modality]) \
                if molecule_status == "AVAILABLE" else math.nan
            row[f"{modality}_library25_empirical_percentile"] = \
                percentiles["site"][modality]
            row[f"{modality}_molecule_library25_empirical_percentile"] = \
                percentiles["molecule"][modality]
        available_snp = [
            value for value in percentiles["site"].values()
            if math.isfinite(value)]
        snp_score = statistics.mean(available_snp) if available_snp else math.nan
        available_molecule = [
            value for value in percentiles["molecule"].values()
            if math.isfinite(value)]
        molecule_score = statistics.mean(available_molecule) \
            if available_molecule else math.nan
        rna_z, atac_z, occupancy = occupancy_by_cell.get(
            (library, barcode), (math.nan, math.nan, math.nan))
        occupancy_percentile = _joint_percentile(
            occupancy, occupancy_reference)
        genotype_equivalent_evidence = any(
            clean(row.get(f"{modality}_score_status", "")).upper() ==
            "GENOTYPE_EQUIVALENT" or
            _joint_bool(row.get(f"{modality}_genotype_equivalent", ""))
            for modality in ("rna", "atac"))
        locked_copy_vector = clean(row.get("locked_copy_vector", ""))
        second_copy_vector = clean(row.get("second_copy_vector", ""))
        genotype_equivalent = (
            bool(locked_copy_vector) and
            locked_copy_vector == second_copy_vector or
            (not available_snp and genotype_equivalent_evidence))
        rank_score = occupancy_percentile if genotype_equivalent else snp_score
        row.update({
            "schema_version": "joint_doublet_candidate_aggregate_v2",
            "calibration_library": calibration_library,
            "rna_expression_occupancy_z": rna_z,
            "atac_chromatin_occupancy_z": atac_z,
            "technical_occupancy_combined_z": occupancy,
            "technical_occupancy_library25_empirical_percentile": occupancy_percentile,
            "genotype_equivalent_candidate": genotype_equivalent,
            "combined_snp_library25_empirical_percentile": snp_score,
            "combined_molecule_library25_empirical_percentile": molecule_score,
            "candidate_rank_score": rank_score,
            "ranking_evidence_basis": (
                "OCCUPANCY_GENOTYPE_EQUIVALENT" if genotype_equivalent else
                "RNA_ATAC_SNP_ASSAY_CALIBRATED" if len(available_snp) == 2 else
                "RNA_SNP_ASSAY_CALIBRATED" if math.isfinite(
                    percentiles["site"]["rna"]) else
                "ATAC_SNP_ASSAY_CALIBRATED" if math.isfinite(
                    percentiles["site"]["atac"]) else
                "UNAVAILABLE"),
            "discovery_priority_tier": (
                "PRIORITY_P99" if math.isfinite(rank_score) and rank_score >= 0.99 else
                "REVIEW_P95" if math.isfinite(rank_score) and rank_score >= 0.95 else
                "BACKGROUND" if math.isfinite(rank_score) else "UNRANKED"),
        })
        candidate_rows.append(row)
        candidates_by_cell[(library, barcode)].append(row)

    rna_top = {}
    atac_top = {}
    rna_molecule_top = {}
    atac_molecule_top = {}
    for cell_key, rows in candidates_by_cell.items():
        for modality, target, percentile_field in (
                ("rna", rna_top, "rna_library25_empirical_percentile"),
                ("atac", atac_top, "atac_library25_empirical_percentile"),
                ("rna", rna_molecule_top,
                 "rna_molecule_library25_empirical_percentile"),
                ("atac", atac_molecule_top,
                 "atac_molecule_library25_empirical_percentile")):
            scored = [
                row for row in rows
                if math.isfinite(_joint_finite(
                    row.get(percentile_field, "")))]
            if scored:
                target[cell_key] = max(
                    scored, key=lambda row: (
                        _joint_finite(row[percentile_field]),
                        natural_key(row["candidate_id"])))

    cell_rows = []
    for ledger in ledgers:
        library, barcode = ledger["library"], ledger["barcode"]
        rows = candidates_by_cell.get((library, barcode), [])
        best = max(rows, key=lambda row: (
            _joint_finite(row.get("candidate_rank_score", ""), -math.inf),
            natural_key(row.get("candidate_id", "")))) if rows else None
        rna_best = rna_top.get((library, barcode))
        atac_best = atac_top.get((library, barcode))
        rna_molecule_best = rna_molecule_top.get((library, barcode))
        atac_molecule_best = atac_molecule_top.get((library, barcode))
        if rna_best and atac_best:
            modality_conflict = (
                "AGREE_TOP_SECOND_CONTRIBUTOR"
                if rna_best["second_state"] == atac_best["second_state"] else
                "CONFLICT_TOP_SECOND_CONTRIBUTOR")
        elif rna_best:
            modality_conflict = "ATAC_EVIDENCE_MISSING"
        elif atac_best:
            modality_conflict = "RNA_EVIDENCE_MISSING"
        else:
            modality_conflict = "BOTH_SNP_EVIDENCE_MISSING"
        rna_z, atac_z, occupancy = occupancy_by_cell.get(
            (library, barcode), (math.nan, math.nan, math.nan))
        technical_parts = [
            clean(ledger.get(field, ""))
            for field in (
                "reconciled_droplet_state", "current_droplet_flag",
                "explicit_multiplet_evidence",
                "technical_occupancy_candidate_classes")
            if clean(ledger.get(field, "")).lower()
            not in {"", "na", "none", "unavailable"}
        ]
        row = dict(ledger)
        row.update({
            "schema_version": JOINT_AGGREGATE_SCHEMA,
            "interpretation_order": (
                1 if library == calibration_library else
                2 if library in heldout_libraries else
                4 if library == pathological_library else 3),
            "best_candidate_id": best.get("candidate_id", "") if best else "",
            "best_second_state": best.get("second_state", "") if best else "",
            "best_second_copy_vector": best.get("second_copy_vector", "") if best else "",
            "best_candidate_origin": best.get("candidate_origin", "") if best else "",
            "best_candidate_policy": best.get("candidate_policy", "") if best else "",
            "best_physical_pool_state": best.get(
                "physical_pool_state", "") if best else "",
            "best_component_only_state": best.get(
                "component_only_state", "") if best else "",
            "best_structural_added_state_relationship": best.get(
                "structural_added_state_relationship", "") if best else "",
            "candidate_rank_score": best.get("candidate_rank_score", math.nan) if best else math.nan,
            "ranking_evidence_basis": best.get("ranking_evidence_basis", "UNAVAILABLE") if best else "UNAVAILABLE",
            "discovery_priority_tier": best.get("discovery_priority_tier", "UNRANKED") if best else "UNRANKED",
            "rna_top_second_state": rna_best.get("second_state", "") if rna_best else "",
            "rna_top_candidate_id": rna_best.get("candidate_id", "") if rna_best else "",
            "rna_top_empirical_percentile": rna_best.get(
                "rna_library25_empirical_percentile", math.nan) if rna_best else math.nan,
            "atac_top_second_state": atac_best.get("second_state", "") if atac_best else "",
            "atac_top_candidate_id": atac_best.get("candidate_id", "") if atac_best else "",
            "atac_top_empirical_percentile": atac_best.get(
                "atac_library25_empirical_percentile", math.nan) if atac_best else math.nan,
            "rna_molecule_top_second_state": rna_molecule_best.get(
                "second_state", "") if rna_molecule_best else "",
            "rna_molecule_top_candidate_id": rna_molecule_best.get(
                "candidate_id", "") if rna_molecule_best else "",
            "rna_molecule_top_empirical_percentile": rna_molecule_best.get(
                "rna_molecule_library25_empirical_percentile", math.nan)
                if rna_molecule_best else math.nan,
            "atac_molecule_top_second_state": atac_molecule_best.get(
                "second_state", "") if atac_molecule_best else "",
            "atac_molecule_top_candidate_id": atac_molecule_best.get(
                "candidate_id", "") if atac_molecule_best else "",
            "atac_molecule_top_empirical_percentile": atac_molecule_best.get(
                "atac_molecule_library25_empirical_percentile", math.nan)
                if atac_molecule_best else math.nan,
            "modality_conflict": modality_conflict,
            "rna_expression_occupancy_z": rna_z,
            "atac_chromatin_occupancy_z": atac_z,
            "technical_occupancy_combined_z": occupancy,
            "technical_occupancy_library25_empirical_percentile":
                _joint_percentile(occupancy, occupancy_reference),
            "donor_composition_field": (
                f"K1[{ledger.get('reconciled_identity_locked', '')}]"
                + (f"|K2_SECOND[{best.get('second_state', '')}]" if best else "")),
            "biological_tetraploidy_field": ledger.get("biological_ploidy", ""),
            "technical_occupancy_field": (
                "|".join(technical_parts) if technical_parts else "NONE"),
            "ploidy_field": ledger.get("ploidy_call", ""),
        })
        cell_rows.append(row)

    ranked = sorted(
        [row for row in cell_rows if math.isfinite(
            _joint_finite(row.get("candidate_rank_score", "")))],
        key=lambda row: (-_joint_finite(row["candidate_rank_score"]),
                         natural_key(row["library"]), natural_key(row["barcode"])))
    global_rank = {
        (row["library"], row["barcode"]): rank
        for rank, row in enumerate(ranked, 1)}
    within_library_rank = {}
    library_rank_counts = Counter()
    selected_libraries = set(libraries)
    for row in ranked:
        library = row["library"]
        if library in selected_libraries:
            library_rank_counts[library] += 1
            within_library_rank[(library, row["barcode"])] = library_rank_counts[library]
    for row in cell_rows:
        key = (row["library"], row["barcode"])
        row["global_candidate_doublet_rank"] = global_rank.get(key, "")
        row["within_library_candidate_doublet_rank"] = within_library_rank.get(key, "")
    cell_rows.sort(key=lambda row: (
        int(row["interpretation_order"]),
        int(row["within_library_candidate_doublet_rank"])
        if str(row["within_library_candidate_doublet_rank"]).isdigit()
        else 10**12,
        natural_key(row["library"]), natural_key(row["barcode"])))

    candidate_fields = []
    candidate_field_set = set()
    for row in candidate_rows:
        for field in row:
            if field not in candidate_field_set:
                candidate_fields.append(field)
                candidate_field_set.add(field)
    cell_fields = []
    cell_field_set = set()
    for row in cell_rows:
        for field in row:
            if field not in cell_field_set:
                cell_fields.append(field)
                cell_field_set.add(field)
    write_tsv(
        str(output_root / "joint_doublet_candidate_scores.tsv.gz"),
        candidate_rows, candidate_fields)
    write_tsv(
        str(output_root / "joint_doublet_cell_ledger.tsv.gz"),
        cell_rows, cell_fields)

    calibration_rows = []
    for feature, (median, scale) in feature_parameters.items():
        calibration_rows.append({
            "schema_version": "joint_doublet_calibration_v3",
            "calibration_library": calibration_library,
            "channel": feature,
            "reference_count": len(feature_values[feature]),
            "median": median,
            "robust_scale": scale,
            "p95": "",
            "p99": "",
            "calibration_interpretation":
                "LIB25_FROZEN_ROBUST_NORMALIZATION;EMPIRICAL_DISCOVERY_REFERENCE_NOT_TRUTH_LABELS_OR_FDR",
        })
    for evidence in ("site", "molecule"):
        for modality in ("rna", "atac"):
            reference = delta_reference[evidence][modality]
            calibration_rows.append({
                "schema_version": "joint_doublet_calibration_v3",
                "calibration_library": calibration_library,
                "channel": (
                    f"{modality}_best_cell_site_balanced_delta"
                    if evidence == "site" else
                    f"{modality}_best_cell_molecule_balanced_delta"),
                "reference_count": len(reference),
                "median": _joint_quantile(reference, 0.5),
                "robust_scale": "",
                "p95": _joint_quantile(reference, 0.95),
                "p99": _joint_quantile(reference, 0.99),
                "calibration_interpretation":
                    "EMPIRICAL_DISCOVERY_REFERENCE_NOT_TRUTH_LABELS_OR_FDR;"
                    "SITE_AND_MOLECULE_REFERENCES_NEVER_INTERCHANGED",
            })
    calibration_rows.append({
        "schema_version": "joint_doublet_calibration_v3",
        "calibration_library": calibration_library,
        "channel": "technical_occupancy_combined_z",
        "reference_count": len(occupancy_reference),
        "median": _joint_quantile(occupancy_reference, 0.5),
        "robust_scale": "",
        "p95": _joint_quantile(occupancy_reference, 0.95),
        "p99": _joint_quantile(occupancy_reference, 0.99),
        "calibration_interpretation":
            "EMPIRICAL_DISCOVERY_REFERENCE_NOT_TRUTH_LABELS_OR_FDR",
    })
    write_tsv(
        str(output_root / f"library{calibration_library.removeprefix('lib')}_calibration.tsv"),
        calibration_rows, list(calibration_rows[0]))

    cells_by_library = defaultdict(list)
    for row in cell_rows:
        cells_by_library[row["library"]].append(row)
    summary_rows = []
    for library in libraries:
        rows = cells_by_library[library]
        tiers = Counter(row["discovery_priority_tier"] for row in rows)
        conflicts = Counter(row["modality_conflict"] for row in rows)
        summary_rows.append({
            "schema_version": JOINT_AGGREGATE_SCHEMA,
            "library": library,
            "cohort_role": rows[0].get("cohort_role", "") if rows else "",
            "interpretation_order": rows[0].get("interpretation_order", "") if rows else "",
            "canonical_cells": len(rows),
            "ranked_cells": sum(
                row["discovery_priority_tier"] != "UNRANKED" for row in rows),
            "priority_p99": tiers["PRIORITY_P99"],
            "review_p95": tiers["REVIEW_P95"],
            "background": tiers["BACKGROUND"],
            "unranked": tiers["UNRANKED"],
            "rna_atac_top_conflicts": conflicts["CONFLICT_TOP_SECOND_CONTRIBUTOR"],
            "atac_evidence_missing": conflicts["ATAC_EVIDENCE_MISSING"],
            "rna_evidence_missing": conflicts["RNA_EVIDENCE_MISSING"],
            "rna_molecule_evaluable_cells": sum(
                math.isfinite(_joint_finite(
                    row.get("rna_molecule_top_empirical_percentile", "")))
                for row in rows),
            "atac_molecule_evaluable_cells": sum(
                math.isfinite(_joint_finite(
                    row.get("atac_molecule_top_empirical_percentile", "")))
                for row in rows),
        })
    write_tsv(
        str(output_root / "joint_doublet_library_summary.tsv"),
        summary_rows, list(summary_rows[0]))
    write_tsv(
        str(output_root / "joint_doublet_aggregate_warnings.tsv"),
        warnings, warning_fields)
    print(
        f"Aggregated {len(cell_rows)} cells and {len(candidate_rows)} candidates; "
        f"{calibration_library} alone supplied calibration references")
    return 0


# -----------------------------------------------------------------------------
# joint-analyze
# -----------------------------------------------------------------------------

def joint_analyze_parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Analyze an existing joint-doublet gather without rerunning "
            "preparation, BAM/fragment counting, or RNA/ATAC scoring."))
    parser.add_argument("--input-root", required=True)
    parser.add_argument("--output-root", required=True)
    return parser.parse_args()


def _joint_analysis_candidate_value(row, modality, suffix, default=math.nan):
    return _joint_finite(row.get(f"{modality}_{suffix}", ""), default)


def _joint_analysis_candidate_record(row, modality, evidence="site"):
    if evidence not in {"site", "molecule"}:
        raise ValueError(f"unsupported joint evidence basis: {evidence}")
    percentile_field = (
        f"{modality}_library25_empirical_percentile"
        if evidence == "site" else
        f"{modality}_molecule_library25_empirical_percentile")
    status_field = (
        f"{modality}_score_status" if evidence == "site" else
        f"{modality}_molecule_score_status")
    percentile = _joint_finite(row.get(percentile_field, ""))
    status = clean(row.get(status_field, "")).upper()
    if status != "AVAILABLE" or not math.isfinite(percentile):
        return None
    prefix = "" if evidence == "site" else "molecule_balanced_"
    return {
        "candidate_id": clean(row.get("candidate_id", "")),
        "second_state": clean(row.get("second_state", "")),
        "second_copy_vector": clean(row.get("second_copy_vector", "")),
        "percentile": percentile,
        "delta": _joint_analysis_candidate_value(
            row, modality,
            ("delta_site_balanced_log_likelihood_k2_minus_k1"
             if evidence == "site" else
             "molecule_balanced_delta_log_likelihood_k2_minus_k1")),
        "fitted_second_fraction": _joint_analysis_candidate_value(
            row, modality, prefix + "fitted_second_fraction"),
        "fitted_second_fraction_profile_low": _joint_analysis_candidate_value(
            row, modality, prefix + "fitted_second_fraction_profile_low"),
        "fitted_second_fraction_profile_high": _joint_analysis_candidate_value(
            row, modality, prefix + "fitted_second_fraction_profile_high"),
        "n_discriminating_sites": _joint_analysis_candidate_value(
            row, modality, (
                "n_discriminating_sites" if evidence == "site" else
                "n_discriminating_linked_units")),
        "discriminating_depth": _joint_analysis_candidate_value(
            row, modality, "discriminating_depth"),
        "fold_support_fraction": _joint_analysis_candidate_value(
            row, modality, (
                "leave_one_fold_out_support_fraction" if evidence == "site" else
                "molecule_heldout_fold_support_fraction")),
        "minimum_fold_delta": _joint_analysis_candidate_value(
            row, modality, (
                "minimum_leave_one_fold_out_balanced_delta" if evidence == "site" else
                "molecule_heldout_minimum_fold_mean_delta")),
        "top_site_fraction": _joint_analysis_candidate_value(
            row, modality,
            ("maximum_single_site_absolute_balanced_delta_fraction"
             if evidence == "site" else
             "maximum_single_linked_unit_absolute_contribution_fraction")),
        "effective_linked_unit_count": _joint_analysis_candidate_value(
            row, modality, "effective_linked_unit_count"),
        "umi_gene_basis_fraction": _joint_analysis_candidate_value(
            row, modality, "rna_umi_gene_basis_fraction"),
        "query_name_fallback_basis_fraction": _joint_analysis_candidate_value(
            row, modality, "query_name_fallback_basis_fraction"),
        "warnings": clean(row.get(
            f"{modality}_{'warnings' if evidence == 'site' else 'molecule_warnings'}",
            "")),
        "candidate_origin": clean(row.get("candidate_origin", "")),
        "exhaustive_fallback": clean(row.get("exhaustive_fallback", "")),
        "candidate_policy": clean(row.get("candidate_policy", "")),
        "physical_pool_state": clean(row.get("physical_pool_state", "")),
        "component_only_state": clean(row.get("component_only_state", "")),
        "structural_added_state_relationship": clean(
            row.get("structural_added_state_relationship", "")),
        "evidence_basis": evidence.upper(),
    }


def _joint_analysis_push_top(top_records, record):
    if record is None:
        return
    top_records.append(record)
    top_records.sort(
        key=lambda item: (
            item["percentile"], natural_key(item["candidate_id"])),
        reverse=True)
    del top_records[2:]


def _joint_analysis_strength(rna_percentile, atac_percentile):
    rna = rna_percentile if math.isfinite(rna_percentile) else None
    atac = atac_percentile if math.isfinite(atac_percentile) else None
    if rna is None and atac is None:
        return "BOTH_MISSING"
    if rna is None:
        return "ATAC_P99_ONLY" if atac >= 0.99 else \
            "ATAC_P95_ONLY" if atac >= 0.95 else "ATAC_BELOW_P95_ONLY"
    if atac is None:
        return "RNA_P99_ONLY" if rna >= 0.99 else \
            "RNA_P95_ONLY" if rna >= 0.95 else "RNA_BELOW_P95_ONLY"
    if rna >= 0.99 and atac >= 0.99:
        return "BOTH_P99"
    if rna >= 0.95 and atac >= 0.95:
        return "BOTH_P95"
    if rna >= 0.99 or atac >= 0.99:
        return "ONE_P99"
    if rna >= 0.95 or atac >= 0.95:
        return "ONE_P95"
    return "BOTH_BELOW_P95"


def _joint_analysis_quantile(values, probability):
    return _joint_quantile(
        [value for value in values if math.isfinite(value)], probability)


def joint_analyze_main():
    args = joint_analyze_parse_args()
    calibration_library, heldout_libraries, pathological_library = _joint_experiment_libraries()
    input_root = Path(args.input_root).resolve()
    output_root = Path(args.output_root).resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    ledger_path = input_root / "joint_doublet_cell_ledger.tsv.gz"
    candidates_path = input_root / "joint_doublet_candidate_scores.tsv.gz"
    calibration_path = input_root / f"library{calibration_library[3:]}_calibration.tsv"
    library_summary_path = input_root / "joint_doublet_library_summary.tsv"
    for path in (
            ledger_path, candidates_path, calibration_path,
            library_summary_path):
        if not path.is_file() or path.stat().st_size == 0:
            raise SystemExit(f"missing or empty gathered input: {path}")

    ledger_by_key = {}
    library_metadata = {}
    library_counts = defaultdict(Counter)
    library_rank_scores = defaultdict(list)
    strata = Counter()
    compact_ranked_rows = []
    ledger_fields_needed = (
        "library", "barcode", "reconciled_identity_locked",
        "cohort_role", "interpretation_order", "discovery_priority_tier",
        "candidate_rank_score", "ranking_evidence_basis",
        "best_candidate_id", "best_second_state",
        "rna_top_second_state", "rna_top_empirical_percentile",
        "atac_top_second_state", "atac_top_empirical_percentile",
        "modality_conflict", "technical_occupancy_combined_z",
        "technical_occupancy_library25_empirical_percentile",
        "technical_occupancy_field", "biological_tetraploidy_field",
        "ploidy_field", "demux_modality_relation", "ambient_status",
        "global_candidate_doublet_rank",
        "within_library_candidate_doublet_rank")
    with _joint_open(ledger_path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [field for field in ("library", "barcode")
                   if field not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(
                f"{ledger_path}: missing fields: {', '.join(missing)}")
        for row in reader:
            library = clean(row.get("library", ""))
            barcode = clean(row.get("barcode", ""))
            key = (library, barcode)
            if key in ledger_by_key:
                raise SystemExit(
                    f"{ledger_path}: duplicate cell {library}:{barcode}")
            compact = {field: clean(row.get(field, ""))
                       for field in ledger_fields_needed}
            ledger_by_key[key] = compact
            library_metadata.setdefault(library, {
                "cohort_role": compact.get("cohort_role", ""),
                "interpretation_order": compact.get(
                    "interpretation_order", ""),
            })
            counts = library_counts[library]
            counts["ledger_cells"] += 1
            tier = compact["discovery_priority_tier"] or "UNAVAILABLE"
            basis = compact["ranking_evidence_basis"] or "UNAVAILABLE"
            conflict = compact["modality_conflict"] or "UNAVAILABLE"
            counts[f"tier::{tier}"] += 1
            counts[f"basis::{basis}"] += 1
            counts[f"ledger_conflict::{conflict}"] += 1
            score = _joint_finite(compact["candidate_rank_score"])
            if math.isfinite(score):
                library_rank_scores[library].append(score)
            for dimension in (
                    "ranking_evidence_basis", "modality_conflict",
                    "technical_occupancy_field",
                    "biological_tetraploidy_field", "ploidy_field",
                    "demux_modality_relation", "ambient_status"):
                value = compact.get(dimension, "") or "MISSING"
                strata[(library, dimension, value, tier)] += 1
            if tier in {"PRIORITY_P99", "REVIEW_P95"}:
                compact_ranked_rows.append(compact)

    candidate_status = Counter()
    cell_diagnostic_fields = [
        "schema_version", "library", "barcode", "cohort_role",
        "interpretation_order", "discovery_priority_tier",
        "candidate_rank_score", "ranking_evidence_basis",
        "ledger_modality_conflict", "recomputed_modality_relation",
        "cross_modality_strength", "conflict_strength_class",
        "rna_top_candidate_id", "rna_top_second_state",
        "rna_top_percentile", "rna_runner_up_percentile",
        "rna_top_minus_runner_up_percentile", "rna_top_delta",
        "rna_top_fitted_second_fraction", "rna_top_profile_low",
        "rna_top_profile_high", "rna_top_discriminating_sites",
        "rna_top_discriminating_depth", "rna_top_fold_support_fraction",
        "rna_top_minimum_fold_delta", "rna_top_site_fraction",
        "rna_top_warnings", "atac_top_candidate_id",
        "atac_top_second_state", "atac_top_percentile",
        "atac_runner_up_percentile",
        "atac_top_minus_runner_up_percentile", "atac_top_delta",
        "atac_top_fitted_second_fraction", "atac_top_profile_low",
        "atac_top_profile_high", "atac_top_discriminating_sites",
        "atac_top_discriminating_depth", "atac_top_fold_support_fraction",
        "atac_top_minimum_fold_delta", "atac_top_site_fraction",
        "atac_top_warnings", "technical_occupancy_combined_z",
        "technical_occupancy_library25_empirical_percentile",
        "technical_occupancy_field", "biological_tetraploidy_field",
        "ploidy_field", "reconciled_identity_locked"]
    cell_diagnostics_path = (
        output_root / "joint_doublet_cell_diagnostics.tsv.gz")
    library_gaps = defaultdict(lambda: defaultdict(list))
    candidate_cell_keys = set()

    def empty_top_state():
        return {"rna": [], "atac": []}

    def emit_cell(handle, key, top):
        if key is None:
            return
        library, barcode = key
        ledger = ledger_by_key.get(key)
        if ledger is None:
            raise SystemExit(
                f"{candidates_path}: candidate cell absent from ledger: "
                f"{library}:{barcode}")
        candidate_cell_keys.add(key)
        rna = top["rna"][0] if top["rna"] else None
        atac = top["atac"][0] if top["atac"] else None
        rna_second = top["rna"][1] if len(top["rna"]) > 1 else None
        atac_second = top["atac"][1] if len(top["atac"]) > 1 else None
        rna_pct = rna["percentile"] if rna else math.nan
        atac_pct = atac["percentile"] if atac else math.nan
        rna_gap = (rna_pct - rna_second["percentile"]
                   if rna and rna_second else math.nan)
        atac_gap = (atac_pct - atac_second["percentile"]
                    if atac and atac_second else math.nan)
        if math.isfinite(rna_gap):
            library_gaps[library]["rna"].append(rna_gap)
        if math.isfinite(atac_gap):
            library_gaps[library]["atac"].append(atac_gap)
        if rna and atac:
            relation = ("AGREE_TOP_SECOND_CONTRIBUTOR"
                        if rna["second_state"] == atac["second_state"] else
                        "CONFLICT_TOP_SECOND_CONTRIBUTOR")
        elif rna:
            relation = "ATAC_EVIDENCE_MISSING"
        elif atac:
            relation = "RNA_EVIDENCE_MISSING"
        else:
            relation = "BOTH_SNP_EVIDENCE_MISSING"
        strength = _joint_analysis_strength(rna_pct, atac_pct)
        if relation == "CONFLICT_TOP_SECOND_CONTRIBUTOR":
            conflict_class = (
                "CONFLICT_BOTH_P95" if
                math.isfinite(rna_pct) and rna_pct >= 0.95 and
                math.isfinite(atac_pct) and atac_pct >= 0.95 else
                "CONFLICT_BELOW_OR_ASYMMETRIC_P95")
        elif relation == "AGREE_TOP_SECOND_CONTRIBUTOR":
            conflict_class = (
                "AGREE_BOTH_P95" if
                math.isfinite(rna_pct) and rna_pct >= 0.95 and
                math.isfinite(atac_pct) and atac_pct >= 0.95 else
                "AGREE_BELOW_OR_ASYMMETRIC_P95")
        else:
            conflict_class = relation
        counts = library_counts[library]
        counts["candidate_cells"] += 1
        counts[f"recomputed::{relation}"] += 1
        counts[f"strength::{strength}"] += 1
        counts[f"conflict_class::{conflict_class}"] += 1
        if math.isfinite(rna_gap) and rna_gap <= 0.01:
            counts["rna_top_gap_le_0.01"] += 1
        if math.isfinite(atac_gap) and atac_gap <= 0.01:
            counts["atac_top_gap_le_0.01"] += 1
        if ledger.get("modality_conflict", "") != relation:
            counts["ledger_relation_mismatches"] += 1

        result = {
            "schema_version": JOINT_ANALYSIS_SCHEMA,
            "library": library,
            "barcode": barcode,
            "cohort_role": ledger.get("cohort_role", ""),
            "interpretation_order": ledger.get("interpretation_order", ""),
            "discovery_priority_tier": ledger.get(
                "discovery_priority_tier", ""),
            "candidate_rank_score": ledger.get("candidate_rank_score", ""),
            "ranking_evidence_basis": ledger.get(
                "ranking_evidence_basis", ""),
            "ledger_modality_conflict": ledger.get("modality_conflict", ""),
            "recomputed_modality_relation": relation,
            "cross_modality_strength": strength,
            "conflict_strength_class": conflict_class,
            "technical_occupancy_combined_z": ledger.get(
                "technical_occupancy_combined_z", ""),
            "technical_occupancy_library25_empirical_percentile": ledger.get(
                "technical_occupancy_library25_empirical_percentile", ""),
            "technical_occupancy_field": ledger.get(
                "technical_occupancy_field", ""),
            "biological_tetraploidy_field": ledger.get(
                "biological_tetraploidy_field", ""),
            "ploidy_field": ledger.get("ploidy_field", ""),
            "reconciled_identity_locked": ledger.get(
                "reconciled_identity_locked", ""),
        }
        for modality, first, second in (
                ("rna", rna, rna_second), ("atac", atac, atac_second)):
            result.update({
                f"{modality}_top_candidate_id": (
                    first["candidate_id"] if first else ""),
                f"{modality}_top_second_state": (
                    first["second_state"] if first else ""),
                f"{modality}_top_percentile": (
                    first["percentile"] if first else math.nan),
                f"{modality}_runner_up_percentile": (
                    second["percentile"] if second else math.nan),
                f"{modality}_top_minus_runner_up_percentile": (
                    (first["percentile"] - second["percentile"])
                    if first and second else math.nan),
                f"{modality}_top_delta": (
                    first["delta"] if first else math.nan),
                f"{modality}_top_fitted_second_fraction": (
                    first["fitted_second_fraction"] if first else math.nan),
                f"{modality}_top_profile_low": (
                    first["fitted_second_fraction_profile_low"]
                    if first else math.nan),
                f"{modality}_top_profile_high": (
                    first["fitted_second_fraction_profile_high"]
                    if first else math.nan),
                f"{modality}_top_discriminating_sites": (
                    first["n_discriminating_sites"] if first else math.nan),
                f"{modality}_top_discriminating_depth": (
                    first["discriminating_depth"] if first else math.nan),
                f"{modality}_top_fold_support_fraction": (
                    first["fold_support_fraction"] if first else math.nan),
                f"{modality}_top_minimum_fold_delta": (
                    first["minimum_fold_delta"] if first else math.nan),
                f"{modality}_top_site_fraction": (
                    first["top_site_fraction"] if first else math.nan),
                f"{modality}_top_warnings": (
                    first["warnings"] if first else ""),
            })
        handle.write("\t".join(format_value(result.get(field, ""))
                               for field in cell_diagnostic_fields) + "\n")

    with gzip.open(cell_diagnostics_path, "wt", encoding="utf-8", newline="") as output:
        output.write("\t".join(cell_diagnostic_fields) + "\n")
        with _joint_open(candidates_path) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            required = {"library", "barcode", "candidate_id"}
            missing = sorted(required - set(reader.fieldnames or []))
            if missing:
                raise SystemExit(
                    f"{candidates_path}: missing fields: {', '.join(missing)}")
            current_key = None
            top = empty_top_state()
            for row in reader:
                key = (clean(row.get("library", "")),
                       clean(row.get("barcode", "")))
                if current_key is not None and key != current_key:
                    emit_cell(output, current_key, top)
                    top = empty_top_state()
                current_key = key
                for modality in ("rna", "atac"):
                    status = clean(
                        row.get(f"{modality}_score_status", "")).upper()
                    candidate_status[(key[0], modality,
                                      status or "MISSING")] += 1
                    _joint_analysis_push_top(
                        top[modality],
                        _joint_analysis_candidate_record(row, modality))
            emit_cell(output, current_key, top)

    def library_analysis_key(library):
        raw_order = clean(
            library_metadata.get(library, {}).get(
                "interpretation_order", ""))
        try:
            order = int(float(raw_order))
        except ValueError:
            order = 10**6
        return order, natural_key(library)

    libraries = sorted(library_counts, key=library_analysis_key)
    library_position = {
        library: position for position, library in enumerate(libraries)}
    summary_rows = []
    for library in libraries:
        counts = library_counts[library]
        cells = counts["ledger_cells"]
        conflict = counts["recomputed::CONFLICT_TOP_SECOND_CONTRIBUTOR"]
        both_p95_conflict = counts[
            "conflict_class::CONFLICT_BOTH_P95"]
        p99 = counts["tier::PRIORITY_P99"]
        p95 = counts["tier::REVIEW_P95"]
        summary_rows.append({
            "schema_version": JOINT_ANALYSIS_SCHEMA,
            "library": library,
            "cohort_role": library_metadata.get(
                library, {}).get("cohort_role", ""),
            "ledger_cells": cells,
            "candidate_cells": counts["candidate_cells"],
            "priority_p99": p99,
            "priority_p99_fraction": p99 / cells if cells else math.nan,
            "review_p95": p95,
            "review_p95_fraction": p95 / cells if cells else math.nan,
            "raw_top_contributor_conflicts": conflict,
            "raw_top_contributor_conflict_fraction": (
                conflict / cells if cells else math.nan),
            "both_p95_top_contributor_conflicts": both_p95_conflict,
            "both_p95_top_contributor_conflict_fraction": (
                both_p95_conflict / cells if cells else math.nan),
            "weak_or_asymmetric_p95_conflicts": counts[
                "conflict_class::CONFLICT_BELOW_OR_ASYMMETRIC_P95"],
            "both_p95_top_contributor_agreements": counts[
                "conflict_class::AGREE_BOTH_P95"],
            "rna_top_gap_le_0.01": counts["rna_top_gap_le_0.01"],
            "rna_top_gap_median": _joint_analysis_quantile(
                library_gaps[library]["rna"], 0.5),
            "atac_top_gap_le_0.01": counts["atac_top_gap_le_0.01"],
            "atac_top_gap_median": _joint_analysis_quantile(
                library_gaps[library]["atac"], 0.5),
            "atac_evidence_missing": counts[
                "recomputed::ATAC_EVIDENCE_MISSING"],
            "rna_evidence_missing": counts[
                "recomputed::RNA_EVIDENCE_MISSING"],
            "both_snp_evidence_missing": counts[
                "recomputed::BOTH_SNP_EVIDENCE_MISSING"],
            "ledger_relation_mismatches": counts[
                "ledger_relation_mismatches"],
        })
    write_tsv(
        str(output_root / "joint_doublet_library_diagnostics.tsv"),
        summary_rows, list(summary_rows[0]) if summary_rows else [])

    status_rows = [{
        "schema_version": JOINT_ANALYSIS_SCHEMA,
        "library": library,
        "modality": modality.upper(),
        "score_status": status,
        "candidate_rows": count,
    } for (library, modality, status), count in sorted(
        candidate_status.items(), key=lambda item: (
            library_position.get(item[0][0], 10**6),
            item[0][1], item[0][2]))]
    write_tsv(
        str(output_root / "joint_doublet_candidate_status_summary.tsv"),
        status_rows, list(status_rows[0]) if status_rows else [])

    strata_rows = [{
        "schema_version": JOINT_ANALYSIS_SCHEMA,
        "library": library,
        "dimension": dimension,
        "value": value,
        "discovery_priority_tier": tier,
        "cells": count,
    } for (library, dimension, value, tier), count in sorted(
        strata.items(), key=lambda item: (
            library_position.get(item[0][0], 10**6), item[0][1],
            natural_key(item[0][2]), item[0][3]))]
    write_tsv(
        str(output_root / "joint_doublet_stratified_summary.tsv"),
        strata_rows, list(strata_rows[0]) if strata_rows else [])

    compact_ranked_rows.sort(key=lambda row: (
        int(row.get("global_candidate_doublet_rank", "") or 10**12),
        natural_key(row.get("library", "")),
        natural_key(row.get("barcode", ""))))
    compact_fields = list(ledger_fields_needed)
    write_tsv(
        str(output_root / "joint_doublet_ranked_review_cells.tsv.gz"),
        compact_ranked_rows, compact_fields)

    total_cells = sum(row["ledger_cells"] for row in summary_rows)
    total_candidates = sum(candidate_status.values()) // 2
    selected_libraries = ", ".join(libraries)
    heldout_present = [library for library in heldout_libraries
                       if library in library_counts]
    heldout_numbers = " and ".join(library[3:] for library in heldout_libraries)
    report_lines = [
        "# Joint RNA/ATAC doublet post-gather diagnostics",
        "",
        f"Schema: `{JOINT_ANALYSIS_SCHEMA}`",
        "",
        "## Scope and interpretation",
        "",
        f"- Gathered libraries: {selected_libraries}",
        f"- Cells in ranked ledger: {total_cells:,}",
        f"- Candidate hypotheses represented: {total_candidates:,}",
        f"- Library {calibration_library[3:]} is the only empirical calibration reference.",
        "- P95/P99 are discovery percentiles, not truth labels, posterior "
        "probabilities, FDR estimates, or final singlet/doublet calls.",
        "- Raw RNA/ATAC top-contributor conflict includes weak and nearly "
        "tied hypotheses; use the both-P95 and top-gap diagnostics below "
        "before interpreting conflict biologically.",
        f"- Library {pathological_library[3:]} remains the pathological holdout and must be "
        "interpreted after the ordinary libraries.",
        (f"- Frozen held-out Libraries {heldout_numbers} are present."
         if len(heldout_present) == len(heldout_libraries) else
         f"- Frozen held-out Libraries {heldout_numbers} are not both present, so "
         "the planned held-out evaluation is not yet possible."),
        "",
        "## Library diagnostics",
        "",
        "| Library | Cells | P99 | P95 review | Raw conflict | Both-P95 conflict | RNA median top gap | ATAC median top gap |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in summary_rows:
        report_lines.append(
            f"| {row['library']} | {row['ledger_cells']:,} | "
            f"{100 * row['priority_p99_fraction']:.2f}% | "
            f"{100 * row['review_p95_fraction']:.2f}% | "
            f"{100 * row['raw_top_contributor_conflict_fraction']:.2f}% | "
            f"{100 * row['both_p95_top_contributor_conflict_fraction']:.2f}% | "
            f"{format_value(row['rna_top_gap_median'])} | "
            f"{format_value(row['atac_top_gap_median'])} |")
    report_lines += [
        "",
        "## Output guide",
        "",
        "- `joint_doublet_library_diagnostics.tsv`: library-level ranking, "
        "conflict-strength, missing-evidence, and ambiguity summary.",
        "- `joint_doublet_cell_diagnostics.tsv.gz`: one row per scored cell "
        "with the best and runner-up hypothesis in each modality.",
        "- `joint_doublet_candidate_status_summary.tsv`: candidate score "
        "availability and failure/status counts by assay and library.",
        "- `joint_doublet_stratified_summary.tsv`: tier counts kept separate "
        "by occupancy, ploidy, biological tetraploidy, modality relation, "
        "and evidence basis.",
        "- `joint_doublet_ranked_review_cells.tsv.gz`: compact P95/P99 review "
        "roster; it is not a final doublet callset.",
        "",
    ]
    (output_root / "joint_doublet_post_gather_report.md").write_text(
        "\n".join(report_lines), encoding="utf-8")

    manifest = {
        "schema_version": JOINT_ANALYSIS_SCHEMA,
        "created_utc": datetime.now(timezone.utc).strftime(
            "%Y-%m-%dT%H:%M:%SZ"),
        "input_root": str(input_root),
        "output_root": str(output_root),
        "libraries": libraries,
        "ledger_cells": total_cells,
        "candidate_hypotheses": total_candidates,
        "candidate_cells": len(candidate_cell_keys),
        "library25_calibration_only": True,
        "heldout_35_38_complete": len(heldout_present) == len(heldout_libraries),
        "pathological_library19_interpret_last": pathological_library in library_counts,
        "source_files": {
            path.name: path.stat().st_size for path in (
                ledger_path, candidates_path, calibration_path,
                library_summary_path)},
        "outputs": [
            "joint_doublet_post_gather_report.md",
            "joint_doublet_library_diagnostics.tsv",
            "joint_doublet_cell_diagnostics.tsv.gz",
            "joint_doublet_candidate_status_summary.tsv",
            "joint_doublet_stratified_summary.tsv",
            "joint_doublet_ranked_review_cells.tsv.gz",
        ],
    }
    (output_root / "joint_doublet_analysis_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8")
    (output_root / "JOINT_DOUBLET_ANALYSIS_COMPLETE").write_text(
        "complete\n", encoding="utf-8")
    print(
        f"Analyzed {total_cells} cells and {total_candidates} candidate "
        f"hypotheses across {len(libraries)} libraries")
    return 0


_COMMANDS = {
    "metadata": metadata_main,
    "candidates": candidates_main,
    "rna-cached-audit": rna_cached_audit_main,
    "doublet-context": doublet_context_main,
    "reconcile": reconcile_main,
    "optional-status": optional_status_main,
    "score-pairs": score_pairs_main,
    "candidate-axis-pairs": candidate_axis_pairs_main,
    "finalize": finalize_main,
    "atac-barcode-map": atac_barcode_map_main,
    "atac-finalize": atac_finalize_main,
    "joint-prepare": joint_prepare_main,
    "joint-aggregate": joint_aggregate_main,
    "joint-analyze": joint_analyze_main,
}

def main():
    if len(sys.argv) < 2 or sys.argv[1] in {"-h", "--help"}:
        print("usage: identity_reconciliation.py <command> [options]")
        print("commands: " + ", ".join(_COMMANDS))
        return 0
    command = sys.argv[1]
    func = _COMMANDS.get(command)
    if func is None:
        print(f"unknown command: {command}", file=sys.stderr)
        print("commands: " + ", ".join(_COMMANDS), file=sys.stderr)
        return 2
    sys.argv = [f"{sys.argv[0]} {command}"] + sys.argv[2:]
    return func()

if __name__ == "__main__":
    raise SystemExit(main())
