#!/usr/bin/env python3
"""Validate structural invariants of an identity-reconciliation run."""
from __future__ import annotations

import argparse
import csv
import hashlib
from identity_measured_endpoint import MEASURED_ENDPOINT_FIELDS
import json
import math
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial, lru_cache
from operator import itemgetter
from time import monotonic
from contextlib import ExitStack
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import NamedTemporaryFile

from occupancy_cassette_support import check_origin_decision_fields
from identity_assay_evidence import _genotype_expectation_key, nn_pass
from identity_direct_comparison import DIRECT_FIELDS
from occupancy_empirical import assay_support, EmpiricalOccupancy, EMPIRICAL_FIELDS, EMPIRICAL_DOUBLET, EMPIRICAL_FUSION
from occupancy_population import CapturePopulations, HELD_STATUSES, POPULATION_RULE, POPULATION_FIELDS, adjudicate_endpoints, nn_call_agrees

from identity_reconciliation_common import (
    EMPIRICAL_DOUBLET_ACTION, confirmed_doublet_proposal,
    ASSIGNMENT_STATUSES, ASSIGNMENT_STATUS_APPLIED, ASSIGNMENT_STATUS_FINE,
    ASSIGNMENT_STATUS_REVIEW, DEFAULT_IDENTITY_POLICY, DEMUX_BASELINE_RETENTION, DIPLOID_SOURCE_BASIS,
    DIRECT_DIPLOID_ORIGIN_BASES,
    DOWNSTREAM_SAFE_ASSIGNMENT_FIELDS, POLICY_VERSION, SCHEMA_VERSION,
    RULED_OUT_DONOR_RELEASE, historical_donor_ruled_out,
    THREE_STATE_ASSIGNMENT_FIELDS, canonical_genotype as _canonical_genotype, canonical_uid_set, clean,
    derive_downstream_safe_assignment, derive_three_state_assignment, direct_diploid_origin, direct_release_endpoint,
    nn_supported_ploidy, published_nn_confidence, released_biological_ploidy,
    RETENTION_FIELDS, published_retention_incumbent, release_masks_single_uid, retention_incumbent,
    POPULATION_RELEASE_FIELDS, _population_gate_reason,
    capture_barcode_key, donor_components as _donor_components, has_explicit_multiplet_evidence, parse_library_spec, iter_tsv, read_assignments,
    read_tsv, write_tsv, open_text, format_value,
)

SUMMARY_FIELDS = ["check", "status", "n_failures", "detail"]
FAIL_FIELDS = ["check", "library", "barcode", "detail"]

PRIMARY_CHANGE_ACTIONS = {"REASSIGN_GENOTYPE", "RECLASSIFY_PLOIDY"}
CONTEXT_OR_DIAGNOSTIC_ACTIONS = {
    "", "KEEP", "KEEP_CURRENT_CONFLICTED", EMPIRICAL_DOUBLET_ACTION,
    "REVIEW_CELLULAR_ORIGIN", "REVIEW_UNEXPECTED_IDENTITY",
    "REVIEW_HOMOTET_OCCUPANCY", "UNRESOLVED_INSUFFICIENT_EVIDENCE",
}
TRUE_VALUES = {"1", "true", "yes", "y"}
NONDECISIONAL_MT_TOKEN = (
    "MITOCHONDRIA_SUPPORT_DISJOINT_CURRENT_LINE_COMPONENT_NONDECISIONAL")


READABLE_IDENTITY_FIELDS = (
    "identity_disposition", "original_assignment", "recommended_assignment",
    "change_applied", "strongest_competitor", "assessment_status",
    "rna_candidate_axis", "atac_candidate_axis", "joint_candidate_axis",
    "assessment_reason", "identity_limitations", "downstream_eligibility",
    "donor_challenger_status", "released_donor_identity", "reconciled_droplet_state", "reconciled_biological_ploidy",
    "donor_release_basis", "historical_ruled_out_donor", "biological_ploidy_basis", "review_required", "capture_ploidy_context", "capture_expected_genotypes",
    "residual_origin_fusion_genotypes",
    "nn_prob_tetraploid", "nn_qc_pass", "nn_ploidy_call", "release_nn_tetraploid_min", "nominated_proposal",
    *DIRECT_FIELDS, *POPULATION_RELEASE_FIELDS, *MEASURED_ENDPOINT_FIELDS,
)


# Each capture has a small number of distinct genotype strings across millions
# of hypothesis rows. Cache only these immutable, donor-level values.
canonical_genotype = lru_cache(maxsize=8192)(_canonical_genotype)


@lru_cache(maxsize=8192)
def donor_components(genotype):
    return tuple(_donor_components(genotype))


def projected_rows(path, fields):
    """Read selected columns with the quoting and missing-value rules of DictReader."""
    with open_text(str(path)) as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, ())
        columns = {name: index for index, name in enumerate(header)}
        indices = [columns.get(field, len(header)) for field in fields]
        any_missing = len(header) in indices
        get = itemgetter(*indices)
        for row in reader:
            if not row:
                continue
            if len(row) < len(header):
                row += [None] * (len(header) - len(row))
            # An absent named column is missing even if the row has extra fields.
            if any_missing:
                row[len(header):] = [None]
            yield get(row)


def semicolon_set(value: str):
    return {clean(x) for x in clean(value).split(";") if clean(x)}


def numeric_float(value):
    try:
        x = float(clean(value))
        return x if math.isfinite(x) else math.nan
    except Exception:
        return math.nan


def numeric_int(value):
    try:
        return int(float(clean(value)))
    except Exception:
        return 0


def enum_value(value):
    return "" if value is None else str(value).strip()


def ledger_payload_digest(row, fields):
    # Both callers compare raw CSV fields (strings or missing), for which
    # format_value maps the empty string and None to NA.
    values = [row.get(field) or "NA" for field in fields]
    return hashlib.sha256(json.dumps(values, ensure_ascii=False,
                                    separators=(",", ":")).encode("utf-8")).digest()


OCCUPANCY_ENDPOINT_FIELDS = (
    "current_physical_state", "proposed_physical_state", "current_occupancy_status",
    "occupancy_evidence_status", *POPULATION_FIELDS, *EMPIRICAL_FIELDS,
    *("current_" + name for name in (*POPULATION_FIELDS, *EMPIRICAL_FIELDS)))
REPLAY_EVIDENCE_FILE = "identity_donor_replay_evidence.tsv.gz"
REPLAY_EVIDENCE_FIELDS = ("library", "barcode", "previous_proposal", "nominated_proposal",
                          "donor_challenger_status", "native_evidence_sha256")
REPLAY_ENDPOINT_FIELDS = (
    "comparison_current_assignment", "nominated_proposal", "donor_challenger_status",
    "rna_identity_evidence_state", "atac_identity_evidence_state", "technical_state",
    "nuclear_reconciliation_status", "atac_evidence_status", "species_evidence_status",
    "mitochondrial_evidence_status", "mitochondrial_resolution_status", "ploidy_evidence_status",
    "proposed_uid", "proposed_uid_candidates", "proposed_uid_candidate_count", "proposed_uid_resolution_status",
    *OCCUPANCY_ENDPOINT_FIELDS)


def replay_endpoint_digest(row):
    """Bind native evidence before release interpretation, using its serialized values."""
    values = [format_value(row.get(field)) for field in REPLAY_ENDPOINT_FIELDS]
    return hashlib.sha256(json.dumps(values, separators=(",", ":"), ensure_ascii=False).encode()).hexdigest()


def verified_nn_score(row):
    score = numeric_float(row.get("nn_prob_tetraploid"))
    return score if nn_pass(row.get("nn_qc_pass")) and nn_call_agrees(row.get("nn_ploidy_call"), score) else math.nan


def confirmed_capture_ploidy(ploidy, direction, parents):
    """Recalculate the published tail tests using observed class counts and ties."""
    diploids = ploidy.get("diploid") or {}
    fusions = ploidy.get("exact_fusion") or ploidy.get("fusion") or {}
    if len(diploids) < 2 or not fusions or ploidy.get("per_class_cutoff") != 0.05:
        return False
    if ploidy.get("exact_fusion"):
        if ploidy.get("comparison_scope") != "callable_parent_absence_fusion_proxy" or set(fusions) != {"measured_parent_absence_proxy"}:
            return False
    else:
        partners = [set(donor_components(g)) - set(parents) for g in fusions]
        if (ploidy.get("comparison_scope") != "held_out_pair_distinct_reference_partners" or not all(partners)
                or not any(a.isdisjoint(b) for i,a in enumerate(partners) for b in partners[i+1:])):
            return False
    for group, target_fusion in ((diploids, False), (fusions, True)):
        for rank in group.values():
            n, le, ge = (rank.get(k) for k in ("n", "le", "ge"))
            if (any(type(i) is not int for i in (n, le, ge)) or not 0 <= min(le, ge) <= max(le, ge) <= n
                    or le + ge < n or 2 / (n + 1) > 0.05):
                return False
            p = min(1., 2 * (min(le, ge) + 1) / (n + 1))
            if p != rank.get("two_sided_p"):
                return False
            compatible = target_fusion == (direction == "FUSION_PROXY_LIKE")
            if compatible != (p > 0.05) or (not compatible and (ge <= le if target_fusion else le <= ge)):
                return False
    return True


def empirical_conclusion_errors(row, genotype, prefix, status, physical_state, explicit_multiplet, *,
                                documented=False, current="", score=math.nan, source_mt=None, evidence_mode="rna-atac",
                                tetraploid_min=DEFAULT_IDENTITY_POLICY["nn_homotypic_prob_tet"]):
    """Check the scientific evidence a published physical endpoint claims to use."""
    if explicit_multiplet and physical_state != "TECHNICAL_MULTIPLET":
        return ["explicit technical multiplet flag was lost"]
    if physical_state == "SINGLE_CELL" and status in HELD_STATUSES:
        return ["unresolved occupancy was released as a single cell"]
    concluded = status in {EMPIRICAL_DOUBLET, EMPIRICAL_FUSION}
    if not documented and not concluded:
        return []
    parents = donor_components(genotype)
    if len(set(parents)) != 2 or len(parents) != 2:
        return ["empirical pair conclusion needs two distinct parents"]
    doublet = status == EMPIRICAL_DOUBLET
    if concluded and physical_state != ("TECHNICAL_MULTIPLET" if doublet else "SINGLE_CELL"):
        return ["empirical classification disagrees with physical endpoint"]
    if doublet:
        counts = [numeric_float(row.get(prefix + "local_population_" + suffix)) for suffix in
                  ("donor_a_count", "donor_b_count", "min_cells")]
        if not all(math.isfinite(n) and n.is_integer() for n in counts) or min(counts[:2]) < counts[2] or counts[2] < 2:
            return ["two-diploid occupancy lacks both observed same-capture parent populations"]
    try:
        proof = json.loads(clean(row.get(prefix + "empirical_occupancy_control_tests")))
        if not isinstance(proof, dict):
            raise ValueError()
    except (TypeError, ValueError):
        return ["pair has no recorded occupancy comparison"]
    if documented:
        endpoint = "CURRENT" if genotype == current else "PROPOSAL"
        if (proof.get("method") != "documented_fusion_and_observed_cocapture_v1" or proof.get("genotype") != genotype
                or proof.get("endpoint") != endpoint or proof.get("donor_challenger_status") != row.get("donor_challenger_status")):
            return ["documented fusion diagnostics do not identify the tested donor endpoint"]
        species_field = "species_current_status" if endpoint == "CURRENT" else "species_alternative_status"
        if species_field in row:
            species = row[species_field]
        else:
            species = dict(item.split("=", 1) for item in clean(row.get("species_evidence_status")).split(";")
                           if "=" in item).get(endpoint)
        if species is not None and clean(species) != clean(proof.get("species_status")):
            return ["documented pair species evidence disagrees with its selected endpoint"]
        names = ("donor_a_count", "donor_b_count", "donor_a_callable", "donor_b_callable", "min_cells")
        recorded = [numeric_float(row.get(prefix + "local_population_" + name)) for name in names]
        if not all(math.isfinite(n) and n.is_integer() and n >= 0 for n in recorded):
            return ["documented pair is missing local parental population measurements"]
        a, b, callable_a, callable_b, threshold = recorded
        if threshold < 2 or a > callable_a or b > callable_b:
            return ["invalid local counts or parental callability for documented pair"]
        baseline = ("DONOR_PAIR_CELLULAR_ORIGIN_UNRESOLVED" if min(a,b) >= threshold else
                    "LOCAL_DIPLOID_POPULATION_EVIDENCE_UNRESOLVED" if min(callable_a,callable_b) < threshold else
                    "OBSERVED_PARENT_POPULATION_BELOW_MINIMUM" if min(a,b) > 0 else
                    "NO_OBSERVED_DIPLOID_PAIR_POPULATIONS")
        if baseline != proof.get("baseline_parent_population_status"):
            return ["recorded parent availability disagrees with capture counts"]
        try:
            ploidy = json.loads(clean(row.get(prefix + "empirical_ploidy_reference_tests")))
            local = ploidy["capture_proxy_direction"]
        except (TypeError, KeyError, ValueError):
            return ["documented pair lacks its capture-specific ploidy comparison"]
        if (ploidy.get("reference_source") != "OBSERVED_SAME_LIBRARY_GEM_DEPTH_MATCHED_CELLS"
                or local not in {"FUSION_PROXY_LIKE", "DIPLOID_PROXY_LIKE", "OVERLAP_OR_INSUFFICIENT"}
                or local != proof.get("ploidy_direction")
                or local != row.get(prefix + "empirical_ploidy_compatibility")):
            return ["documented pair ploidy direction must follow matched cells from this capture"]
        if local == "FUSION_PROXY_LIKE" and not tetraploid_min <= score <= 1:
            return ["positive NN ploidy evidence does not meet the recorded threshold"]
        if local != "OVERLAP_OR_INSUFFICIENT" and not confirmed_capture_ploidy(ploidy, local, parents):
            return ["reported ploidy direction disagrees with native diploid and fusion reference ranks"]
        if not concluded:
            return [] if proof.get("limitation") else ["documented pair held without a comparison outcome"]
        if (row.get("donor_challenger_status") != endpoint + "_SUPPORTED" or proof.get("limitation")
                or proof.get("species_status") == "CONTRADICTS"):
            return ["documented fusion conclusion conflicts with donor or species evidence"]
        mt = proof.get("parental_mt_native_comparison", {})
        if not isinstance(mt, dict) or mt.get("outside_donors_supported_over_both"):
            return ["external mitochondrial donor opposes both contributors"]
        direct = source_mt(genotype) if source_mt is not None else None
        if direct is not None:
            per_molecule, depth, shared, distinct, catalogued = direct
            if (mt.get("tier") != "DIRECT" or mt.get("eligible") is not True or mt.get("shared_molecules") != depth
                    or mt.get("shared_sites") != shared or mt.get("distinguishing_sites") != distinct
                    or mt.get("metadata_distinguishing_sites") != catalogued
                    or not math.isclose(numeric_float(mt.get("nominal_delta")), per_molecule * depth, rel_tol=1e-8, abs_tol=1e-8)):
                return ["signed mitochondrial comparison disagrees with archived exact-pair evidence"]
        if mt.get("tier") != "UNAVAILABLE":
            if [mt.get("parent_a"), mt.get("parent_b")] != sorted(parents):
                return ["mitochondrial comparison differs from the two reported parents"]
            preferred = mt.get("preferred_parent")
            lower = numeric_float(mt.get("lower_delta"))
            upper = numeric_float(mt.get("upper_delta"))
            thresholds = [numeric_float(mt.get(k)) for k in ("minimum_log_bf", "min_log_bf")]
            if preferred:
                limit = lower if preferred == mt["parent_a"] else -upper
                if (preferred not in parents or mt.get("eligible") is not True
                        or not all(math.isfinite(v) and v >= 0 for v in thresholds)
                        or not math.isfinite(limit) or limit <= 0 or limit < max(thresholds)):
                    return ["reported parental mitochondrial preference lacks a conservative signed margin"]
        matched = proof.get("matched_fusion_cocapture_result")
        if not matched:
            if (doublet or baseline == "DONOR_PAIR_CELLULAR_ORIGIN_UNRESOLVED" or
                    proof.get("matched_comparison_limitation") == "MATCHED_REFERENCE_DISTRIBUTIONS_OVERLAP_OR_CHANNELS_DISAGREE"
                    or capture_barcode_key(row.get("barcode"), row.get("library"))[1] is None):
                return ["the capture references cannot distinguish the recorded competing hypotheses"]
            basis = row.get(prefix + "empirical_occupancy_basis")
            if basis == "DOCUMENTED_PAIR_WITH_CALLABLE_PARENT_ABSENCE_AND_CONCORDANT_ASSAYS":
                view = dict(row, current_refined_assignment=current,
                            proposed_donor_genotype=row.get("proposed_donor_genotype") or row.get("nominated_proposal"))
                if baseline != "NO_OBSERVED_DIPLOID_PAIR_POPULATIONS" or not assay_support(view, genotype, evidence_mode, all_requested=True):
                    return ["documented pair lacks measured parent absence or concordance in each requested assay"]
            elif basis != "DOCUMENTED_PAIR_WITH_CAPTURE_REFERENCE_FUSION_PLOIDY" or local != "FUSION_PROXY_LIKE":
                return ["fusion conclusion lacks its reported capture reference evidence"]
            return []
        if matched != status or (doublet and local == "FUSION_PROXY_LIKE"):
            return ["matched occupancy result and reported physical state disagree"]
    if documented or proof.get("method") == "within_GEM_independent_compositions_rank_test":
        eligible = [s for s in proof.get("reference_strata", {}).values() if s.get("eligible") is True]
        expected = "TWO_DIPLOID_COCAPTURE" if doublet else "FUSION_SINGLET"
        if not eligible or any(s.get("compatible_class") != expected for s in eligible) or proof.get("limitation"):
            return ["matched reference strata do not support the reported conclusion"]
        if proof.get("library") != row.get("library"):
            return ["occupancy references do not belong to the query library"]
        if doublet and any(not (set(s.get("separating_channels", ())) - {"nn"}) for s in eligible):
            return ["two-diploid occupancy lacks independent separating evidence"]
        return []
    return ["unrecognized empirical occupancy comparison method"]


def assay_projection_errors(row, assay, ambient=False):
    """Validate a published axis independently of the production aggregator."""
    prefix = assay + ("_ambient" if ambient else "")
    axis_text = enum_value(row.get(prefix + "_candidate_axis"))
    axis = numeric_float(axis_text)
    status = enum_value(row.get(prefix + "_assessment_status"))
    errors = []
    if axis_text.upper() not in {"", "NA", "."} and not math.isfinite(axis):
        errors.append("numeric_or_explicitly_unavailable")
    if status != "AVAILABLE":
        if math.isfinite(axis):
            errors.append("unavailable_status_has_projection")
        if ambient and status == "INSUFFICIENT_CANDIDATE_SEPARATION":
            n, d, w = (numeric_float(row.get(prefix + "_axis_" + key))
                       for key in ("N", "D", "W"))
            if not (all(math.isfinite(value) for value in (n, d, w))
                    and w > 0 and 0 <= d <= 64 * sys.float_info.epsilon * max(w, 1.0)):
                errors.append("insufficient_separation_statistics")
        return errors
    n, d, w = (numeric_float(row.get(prefix + "_axis_" + key))
               for key in ("N", "D", "W"))
    if not (all(math.isfinite(value) for value in (axis, n, d, w))
            and d > 0 and w > 0
            and math.isclose(axis, 100*n/d, rel_tol=1e-9, abs_tol=1e-9)):
        errors.append("projection_algebra")
    if ambient and math.isfinite(d) and math.isfinite(w) and w > 0 \
            and d <= 64 * sys.float_info.epsilon * max(w, 1.0):
        errors.append("available_requires_candidate_separation")
    return errors


def read_exported_assignments(path, *, check_type=False):
    """Reject malformed or repeated rows instead of collapsing them in a dict."""
    records = {}
    with open_text(str(path), "rt") as handle:
        for line_number, raw in enumerate(handle, 1):
            parts = raw.rstrip("\r\n").split("\t")
            if len(parts) != 4 or not clean(parts[0]):
                raise ValueError(f"Malformed assignment row {line_number}: {path}")
            barcode = clean(parts[0])
            if barcode in records:
                raise ValueError(f"Duplicate assignment barcode {barcode}: {path}")
            genotype = canonical_genotype(parts[1])
            if check_type:
                expected_type = "D" if genotype.startswith("M{") or len(donor_components(genotype)) >= 2 else "S"
                if parts[2] != expected_type:
                    raise ValueError(f"Wrong assignment type at row {line_number}: {path}")
            records[barcode] = genotype
    return records


def joint_projection_errors(row, ambient=False):
    """Check the declared model from sufficient statistics, not axis averages."""
    suffix = "_ambient" if ambient else ""
    expected_model = ("equal_assay_mean_site_brier_candidate_ambient_v1" if ambient
                      else "equal_assay_mean_site_brier_v1")
    axis = numeric_float(row.get("joint" + suffix + "_candidate_axis"))
    n, d, w = (numeric_float(row.get("joint" + suffix + "_axis_" + key))
               for key in ("N", "D", "W"))
    available_inputs = [assay for assay in ("rna", "atac")
                        if row.get(assay + suffix + "_assessment_status") == "AVAILABLE"]
    if not math.isfinite(axis):
        return ["missing_projection_with_positive_design"] if (
            available_inputs and math.isfinite(d) and d > 0) else []
    errors = []
    if not available_inputs:
        errors.append("requires_available_input_axis")
    if row.get("joint" + suffix + "_axis_model") != expected_model:
        errors.append("requires_declared_model")
    if not (all(math.isfinite(value) for value in (n, d, w)) and d > 0 and w > 0
            and math.isclose(axis, 100*n/d, rel_tol=1e-9, abs_tol=1e-9)):
        errors.append("projection_algebra")
    terms = []
    for assay in ("rna", "atac"):
        an, ad, aw = (numeric_float(row.get(assay + suffix + "_axis_" + key))
                      for key in ("N", "D", "W"))
        weight = numeric_float(row.get(assay + "_assay_weight"))
        assay_status = row.get(assay + suffix + "_assessment_status")
        include = not ambient or (
            assay_status == "AVAILABLE"
            and math.isfinite(ad) and math.isfinite(aw) and aw > 0
            and ad > 64 * sys.float_info.epsilon * max(aw, 1.0))
        if include and all(math.isfinite(value) for value in (an, ad, aw)) and aw > 0 and ad >= 0:
            if not math.isfinite(weight) or weight <= 0:
                errors.append("positive_assay_weight")
            else:
                terms.append((weight*an/aw, weight*ad/aw, weight))
    expected = tuple(sum(term[i] for term in terms) for i in range(3))
    if not terms or any(not math.isclose(actual, target, rel_tol=1e-9, abs_tol=1e-12)
                        for actual, target in zip((n, d, w), expected)):
        errors.append("assay_normalization")
    return errors


def independent_primary_change_question(row):
    """Distinguish an active cell-level change from a comparison-only nomination."""
    current = canonical_genotype(row.get("comparison_current_assignment", ""))
    proposal = canonical_genotype(row.get("nominated_proposal", ""))
    if not current or not proposal or current == proposal:
        return False
    scope = clean(row.get("review_record_scope", "")).upper()
    disposition = clean(row.get("review_disposition", "")).upper()
    cell_disposition = clean(row.get("cell_review_disposition")).upper() or (disposition if scope == "CELL" else "")
    if cell_disposition in {
            "ACCEPT_PROPOSAL", "KEEP_CURRENT", "LEAVE_UNRESOLVED",
            "PENDING"}:
        return True
    action = (
        clean(row.get("preliminary_reconciliation_action", ""))
        or clean(row.get("reconciliation_final_action", ""))).upper()
    if action in PRIMARY_CHANGE_ACTIONS or action in {
            "REVIEW_CELLULAR_ORIGIN", "REVIEW_UNEXPECTED_IDENTITY", "REVIEW_HOMOTET_OCCUPANCY",
            "KEEP_CURRENT_CONFLICTED", "UNRESOLVED_INSUFFICIENT_EVIDENCE", EMPIRICAL_DOUBLET_ACTION}:
        return True
    if (set(donor_components(proposal)) != set(donor_components(current))
            and donor_components(proposal)
            and (clean(row.get("donor_challenger_status")).upper() in {"PROPOSAL_SUPPORTED", "CONFLICT"}
                 or direct_release_endpoint(row) == "PROPOSAL")):
        return True
    # Compatibility for an older selected change whose action field is absent.
    preliminary = canonical_genotype(
        row.get("preliminary_reconciled_assignment", ""))
    preliminary_applied = clean(
        row.get("preliminary_action_applied", "")).lower() in TRUE_VALUES
    return bool(
        not action and (preliminary_applied
                        or (preliminary and preliminary != current)))


def independent_evidence_blockers(row, evidence_mode):
    """Return primary evidence blockers without using finalizer helpers."""
    blockers = []
    current = canonical_genotype(row.get("comparison_current_assignment", ""))
    proposal = canonical_genotype(row.get("nominated_proposal", ""))
    current_components = donor_components(current)
    proposal_components = donor_components(proposal)
    donor_change = set(current_components) != set(proposal_components)
    structure_change = len(current_components) != len(proposal_components)
    nuclear = clean(row.get("nuclear_reconciliation_status", "")).upper()
    atac = clean(row.get("atac_evidence_status", "")).upper()
    mito = clean(row.get("mitochondrial_evidence_status", "")).upper()
    ploidy = clean(row.get("ploidy_evidence_status", "")).upper()
    occupancy = clean(row.get("occupancy_evidence_status", "")).upper()
    technical = clean(row.get("technical_state", "")).upper()

    if donor_change:
        aliases = {
            "NUCLEAR_SUPPORTS_PROPOSAL": "STRONG_PROPOSAL",
            "ATAC_SUPPORTS_ALTERNATIVE": "STRONG_PROPOSAL",
            "ATAC_SUPPORTS_PROPOSAL": "STRONG_PROPOSAL",
            "NUCLEAR_SUPPORTS_CURRENT": "STRONG_CURRENT",
            "ATAC_SUPPORTS_CURRENT": "STRONG_CURRENT",
        }
        rna_state = clean(row.get("rna_identity_evidence_state")).upper()
        atac_state = clean(row.get("atac_identity_evidence_state")).upper()
        states = [rna_state or aliases.get(nuclear, nuclear or "MISSING")]
        if evidence_mode == "rna-atac":
            states.append(atac_state or aliases.get(atac, atac or "MISSING"))
        compatible = {"STRONG_PROPOSAL", "WEAK_PROPOSAL", "INSUFFICIENT", "MISSING", "NOT_REQUESTED"}
        if clean(row.get("donor_challenger_status")).upper() == "PROPOSAL_SUPPORTED":
            # A failed or unevaluable native comparison supplies no direction.
            # An informative ambiguity or measured preference for current still blocks.
            compatible.update({"NO_ADEQUATE_FIT", "MODEL_FAILED", "UNKNOWN"})
        if "STRONG_PROPOSAL" not in states:
            blockers.append("NO_STRONG_PROPOSAL_SUPPORT")
        if any(state not in compatible for state in states):
            blockers.append("OPPOSING_OR_FAILED_ASSAY=" + ";".join(states))
    # A change of donor composition does not establish the biological copy state.
    copy_change_only = structure_change and not donor_change
    if copy_change_only and ploidy != "SUPPORTS_PROPOSAL":
        blockers.append("PLOIDY=" + (ploidy or "MISSING"))
    if copy_change_only and ("UNRESOLVED" in occupancy or "AMBIG" in occupancy):
        blockers.append("OCCUPANCY=" + occupancy)
    if copy_change_only and technical not in {"", "NA", "NOT_APPLICABLE"}:
        blockers.append("TECHNICAL=" + technical)

    reason_tokens = {
        clean(token).upper()
        for source in (
            row.get("preliminary_decision_reason_codes", ""),
            row.get("decision_reason_codes", ""))
        for token in str(source or "").replace(";", ",").split(",")
        if clean(token)
    }
    if (donor_change and len(proposal_components) == 1 and mito in {
            "SUPPORTS_CURRENT", "CONTRADICTS", "CONTRADICTS_ALTERNATIVE",
            "MITO_SUPPORTS_CURRENT", "MITO_CONTRADICTS"}
            and NONDECISIONAL_MT_TOKEN not in reason_tokens):
        blockers.append("MITO=" + mito)

    frozen = numeric_float(row.get("ambient_frozen_proposal_minus_current_c"))
    refitted = numeric_float(row.get("ambient_matched_refit_proposal_minus_current_c"))
    if (math.isfinite(frozen) and math.isfinite(refitted)
            and frozen != 0 and refitted != 0
            and (frozen < 0) != (refitted < 0)):
        blockers.append("AMBIENT_DIRECTION_CONFLICT")
    return blockers


def expected_context_from_metadata(metadata):
    explicit = {}
    components = {}
    composites = {}
    for lib, by_genotype in metadata.items():
        explicit[lib] = set()
        components[lib] = set()
        composites[lib] = defaultdict(set)
        for genotype in by_genotype:
            comps = donor_components(genotype)
            if not comps:
                continue
            components[lib].update(comps)
            if len(comps) == 1:
                explicit[lib].add(comps[0])
            else:
                for donor in set(comps):
                    composites[lib][donor].add(genotype)
    return explicit, components, composites


def expected_singlet_relationship(lib, genotype, explicit, components, composites, global_donors):
    comps = donor_components(genotype)
    if len(comps) != 1:
        return "NOT_SINGLET", set()
    donor = comps[0]
    if donor not in global_donors:
        return "UNRESOLVED", set()
    if donor in explicit.get(lib, set()):
        return "EXPECTED_SINGLET", set()
    if donor in components.get(lib, set()):
        return "EXPECTED_COMPOSITE_COMPONENT_SINGLET", set(composites.get(lib, {}).get(donor, set()))
    return "UNEXPECTED_SINGLET", set()


def expected_pair_roster(library_a, library_b, components):
    a = set(components.get(library_a, set()))
    b = set(components.get(library_b, set()))
    shared = a & b
    a_specific = a - b
    b_specific = b - a
    total = len(a_specific) + len(b_specific)
    if not a_specific and not b_specific:
        relation = "ROSTER_EQUIVALENT_NONDISCRIMINATING"
        discriminability = "NONE"
    else:
        if not shared:
            relation = "DISTINCT_DONOR_ROSTERS"
        elif not a_specific or not b_specific:
            relation = "NESTED_DONOR_ROSTERS"
        else:
            relation = "PARTIALLY_OVERLAPPING_DONOR_ROSTERS"
        discriminability = "WEAK" if total <= 2 else ("MODERATE" if total <= 5 else "STRONG")
    return relation, discriminability, shared, a_specific, b_specific


def expected_directional_strength(n_detected, n_diagnostic):
    if n_diagnostic <= 0 or n_detected <= 0:
        return "NONE"
    coverage = n_detected / n_diagnostic
    if n_detected == 1:
        return "WEAK"
    if n_detected >= 3 and coverage >= 0.75:
        return "STRONG"
    return "MODERATE"


def expected_exchange_classification(
    roster_relation, pair_discriminability, a_to_b_strength, b_to_a_strength,
    a_native_retention, b_native_retention,
):
    if roster_relation == "ROSTER_EQUIVALENT_NONDISCRIMINATING":
        return "NONDISCRIMINATING", "ROSTER_EQUIVALENT_NONDISCRIMINATING", "NONDISCRIMINATING"
    a_to_b = a_to_b_strength != "NONE"
    b_to_a = b_to_a_strength != "NONE"
    if not a_to_b and not b_to_a:
        return "NONE", "NO_LIBRARY_EXCHANGE_SIGNAL", "NONE"
    if a_to_b and b_to_a:
        a_disp = 1.0 - a_native_retention if math.isfinite(a_native_retention) else 0.0
        b_disp = 1.0 - b_native_retention if math.isfinite(b_native_retention) else 0.0
        strong_reciprocal_signature = (
            pair_discriminability in {"MODERATE", "STRONG"}
            and "STRONG" in {a_to_b_strength, b_to_a_strength}
        )
        interpretation = (
            "LIKELY_RECIPROCAL_LIBRARY_SWAP"
            if strong_reciprocal_signature and a_disp >= 0.75 and b_disp >= 0.75
            else "RECIPROCAL_LIBRARY_MIXING"
        )
        confidence = (
            "SUGGESTIVE" if pair_discriminability == "WEAK"
            else "STRONG" if interpretation == "LIKELY_RECIPROCAL_LIBRARY_SWAP" and pair_discriminability == "STRONG"
            else "STRONG" if a_to_b_strength == "STRONG" and b_to_a_strength == "STRONG"
            else "MODERATE"
        )
        return "RECIPROCAL", interpretation, confidence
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
    confidence = "SUGGESTIVE" if pair_discriminability == "WEAK" or strength == "WEAK" else ("STRONG" if strength == "STRONG" else "MODERATE")
    return reciprocal, interpretation, confidence


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=1, help="Maximum simultaneous capture validation processes")
    p.add_argument("--libraries", nargs="+", required=True)
    p.add_argument("--demux-root", required=True)
    p.add_argument("--metadata-root", required=True)
    p.add_argument("--candidate-root", required=True)
    p.add_argument("--doublet-context-root", default="")
    p.add_argument("--nuclear-root", required=True)
    p.add_argument("--mt-root", required=True)
    p.add_argument("--atac-root", required=True)
    p.add_argument("--decisions-root", required=True)
    p.add_argument("--reports-root", required=True)
    p.add_argument("--evidence-mode", choices=("rna", "rna-atac"), default="rna")
    p.add_argument(
        "--final-root", default="",
        help=("Optional canonical identity-reconciliation root. When supplied, "
              "validate the finalized aggregate and downstream assignment "
              "exports in addition to upstream scientific invariants."))
    p.add_argument(
        "--figure-root", default="",
        help=("Optional physical reconciliation-figure directory. When "
              "omitted, use the historical <final-root>/plots directory."))
    p.add_argument("--output-root", required=True)
    return p.parse_args()


def _validate_downstream_safe_exports_v3_legacy(
        final_root, libs, expected_keys=None, figure_root=""):
    failures = []
    summaries = []

    def fail(check, lib="", bc="", detail=""):
        failures.append({
            "check": check, "library": lib, "barcode": bc,
            "detail": detail,
        })

    def finish(check, before, detail=""):
        count = len(failures) - before
        summaries.append({
            "check": check,
            "status": "PASS" if count == 0 else "FAIL",
            "n_failures": count,
            "detail": detail,
        })

    root = Path(final_root)
    aggregate = root / "aggregate"
    ledger_path = aggregate / "identity_reconciliation_final_cells.tsv.gz"
    selected = {f"lib{number}" for number in libs}
    projected_fields = {
        "library", "barcode", "comparison_current_assignment",
        "production_assignment", "downstream_release_status",
        "downstream_safe_assignment", "downstream_safe_assignment_source",
        "downstream_safe_change_applied", "downstream_assignment_status",
        "nuclear_reconciliation_status", "atac_evidence_status",
        "ploidy_evidence_status", "mitochondrial_evidence_status",
    }
    try:
        rows = []
        ledger_fields = set()
        for raw in iter_tsv(str(ledger_path)):
            if not ledger_fields:
                ledger_fields = set(raw)
            if clean(raw.get("library")) in selected:
                rows.append({field: raw.get(field, "") for field in projected_fields})
    except Exception as exc:
        fail("downstream_final_ledger_readable", detail=str(exc))
        finish("downstream_final_ledger_readable", 0, str(ledger_path))
        return failures, summaries

    by_key = defaultdict(list)
    for row in rows:
        by_key[(clean(row.get("library")), clean(row.get("barcode")))].append(row)

    before = len(failures)
    for key, linked in by_key.items():
        if not all(key) or len(linked) != 1:
            fail(
                "downstream_unique_library_barcode", key[0], key[1],
                f"rows={len(linked)}")
    finish(
        "downstream_unique_library_barcode", before,
        f"selected_rows={len(rows)} unique_keys={len(by_key)}")

    if expected_keys is not None:
        before = len(failures)
        expected_selected = {
            key for key in expected_keys if key[0] in selected
        }
        if set(by_key) != expected_selected:
            fail(
                "downstream_all_input_barcodes_once", detail=(
                    f"expected={len(expected_selected)} "
                    f"observed={len(by_key)}"))
        finish(
            "downstream_all_input_barcodes_once", before,
            f"expected={len(expected_selected)} observed={len(by_key)}")

    before = len(failures)
    missing_fields = sorted(
        set(DOWNSTREAM_SAFE_ASSIGNMENT_FIELDS) - ledger_fields)
    if missing_fields:
        fail(
            "downstream_safe_fields_present", detail=",".join(missing_fields))
    finish("downstream_safe_fields_present", before)

    before = len(failures)
    changed_ready = 0
    changed_held = 0
    for row in rows:
        expected = derive_downstream_safe_assignment(row)
        for field, value in expected.items():
            if enum_value(row.get(field)) != value:
                fail(
                    "downstream_safe_derivation",
                    clean(row.get("library")), clean(row.get("barcode")),
                    f"{field}: observed={enum_value(row.get(field))} expected={value}")
        current = canonical_genotype(
            row.get("comparison_current_assignment", ""))
        production = canonical_genotype(row.get("production_assignment", ""))
        safe = canonical_genotype(row.get("downstream_safe_assignment", ""))
        assignment_status = expected["downstream_assignment_status"]
        if assignment_status == "RECONCILED_CHANGE_READY":
            changed_ready += 1
            if safe != production:
                fail(
                    "changed_ready_exports_proposal",
                    clean(row.get("library")), clean(row.get("barcode")),
                    f"current={current} production={production} safe={safe}")
        elif assignment_status == "CURRENT_RETAINED_HELD_CHANGE":
            changed_held += 1
            if safe != current:
                fail(
                    "held_change_never_leaks",
                    clean(row.get("library")), clean(row.get("barcode")),
                    f"current={current} production={production} safe={safe}")
    finish(
        "downstream_safe_derivation", before,
        f"changed_ready={changed_ready} changed_held={changed_held}")

    before = len(failures)
    expected_assignments = {library: {} for library in selected}
    for row in rows:
        expected_assignments[clean(row.get("library"))][
            clean(row.get("barcode"))
        ] = canonical_genotype(row.get("downstream_safe_assignment", ""))
    for library in sorted(selected):
        expected = expected_assignments[library]
        path = root / "final_assignments" / f"{library}.reconciled.assignments"
        try:
            observed = {
                barcode: canonical_genotype(record.get("assignment", ""))
                for barcode, record in read_assignments(str(path)).items()
            }
        except Exception as exc:
            fail("final_assignment_matches_safe_ledger", library, detail=str(exc))
            continue
        if set(observed) != set(expected):
            fail(
                "final_assignment_matches_safe_ledger", library,
                detail=(f"barcode_sets_differ expected={len(expected)} "
                        f"observed={len(observed)}"))
        for barcode in sorted(set(observed) & set(expected)):
            if observed[barcode] != expected[barcode]:
                fail(
                    "final_assignment_matches_safe_ledger", library, barcode,
                    f"observed={observed[barcode]} expected={expected[barcode]}")
    finish("final_assignment_matches_safe_ledger", before)

    compact_fields = (
        "comparison_current_assignment", "production_assignment",
        "downstream_release_status", "downstream_safe_assignment",
        "downstream_assignment_status", "downstream_safe_change_applied",
        "downstream_safe_assignment_source",
    )
    before = len(failures)
    compact_path = aggregate / (
        "identity_reconciliation_downstream_safe_cells.tsv.gz")
    try:
        compact = read_tsv(str(compact_path))
        compact_selected = [
            row for row in compact
            if clean(row.get("library")) in selected
        ]
        compact_map = {
            (clean(row.get("library")), clean(row.get("barcode"))): row
            for row in compact_selected
        }
        if (set(compact_map) != set(by_key)
                or len(compact_selected) != len(compact_map)):
            fail(
                "downstream_compact_matches_ledger",
                detail=(f"key_sets_differ ledger={len(by_key)} "
                        f"compact_rows={len(compact_selected)} "
                        f"compact_keys={len(compact_map)}"))
        for key in set(compact_map) & set(by_key):
            ledger = by_key[key][0]
            for field in compact_fields:
                if enum_value(compact_map[key].get(field)) != enum_value(
                        ledger.get(field)):
                    fail(
                        "downstream_compact_matches_ledger", key[0], key[1],
                        field)
    except Exception as exc:
        fail("downstream_compact_matches_ledger", detail=str(exc))
    finish("downstream_compact_matches_ledger", before)

    held = {
        key for key, linked in by_key.items()
        for row in linked
        if (canonical_genotype(row.get("comparison_current_assignment", ""))
            != canonical_genotype(row.get("production_assignment", ""))
            and clean(row.get("downstream_release_status")).upper()
            == "HELD_FOR_REVIEW")
    }
    joint = {
        key for key in held for row in by_key[key]
        if (clean(row.get("nuclear_reconciliation_status")).upper()
            == "NUCLEAR_SUPPORTS_PROPOSAL"
            and clean(row.get("atac_evidence_status")).upper()
            == "ATAC_SUPPORTS_ALTERNATIVE"
            and clean(row.get("ploidy_evidence_status")).upper()
            != "SUPPORTS_CURRENT"
            and clean(row.get("mitochondrial_evidence_status")).upper()
            != "SUPPORTS_CURRENT")
    }
    joint_ploidy_not_applicable = {
        key for key in joint for row in by_key[key]
        if clean(row.get("ploidy_evidence_status")).upper()
        == "NOT_APPLICABLE"
    }
    summaries.append({
        "check": "joint_supported_held_subset_counts",
        "status": "PASS",
        "n_failures": 0,
        "detail": (
            f"joint_supported_held={len(joint)} "
            "ploidy_not_applicable_and_mito_not_current="
            f"{len(joint_ploidy_not_applicable)}"),
    })

    before = len(failures)
    try:
        held_keys = set()
        held_selected_count = 0
        for row in iter_tsv(str(
                aggregate /
                "identity_reconciliation_held_changed_audit.tsv.gz")):
            if clean(row.get("library")) not in selected:
                continue
            held_selected_count += 1
            held_keys.add((
                clean(row.get("library")), clean(row.get("barcode"))))
        if held_keys != held or held_selected_count != len(held_keys):
            fail(
                "held_changed_audit_exact", detail=(
                    f"expected={len(held)} observed_rows={held_selected_count} "
                    f"observed_keys={len(held_keys)}"))
    except Exception as exc:
        fail("held_changed_audit_exact", detail=str(exc))
    finish("held_changed_audit_exact", before)

    def expected_transitions(keys):
        counts = Counter()
        for key in keys:
            row = by_key[key][0]
            counts[(
                canonical_genotype(row.get("comparison_current_assignment", "")),
                canonical_genotype(row.get("production_assignment", "")),
            )] += 1
        return counts

    for check, filename, keys in (
            ("held_transition_summary_exact",
             "identity_reconciliation_held_changed_transition_summary.tsv",
             held),
            ("joint_supported_held_transition_summary_exact",
             "identity_reconciliation_joint_supported_held_transitions.tsv",
             joint)):
        before = len(failures)
        try:
            transition_rows = read_tsv(str(aggregate / filename))
            observed = Counter()
            observed_fractions = {}
            for row in transition_rows:
                pair = (
                    canonical_genotype(
                        row.get("comparison_current_assignment", "")),
                    canonical_genotype(row.get("production_assignment", "")),
                )
                if pair in observed:
                    fail(check, detail=f"duplicate transition row: {pair}")
                observed[pair] += numeric_int(row.get("n_cells"))
                observed_fractions[pair] = numeric_float(
                    row.get("fraction_of_subset"))
            expected = expected_transitions(keys)
            if observed != expected:
                fail(
                    check,
                    detail=(f"expected_cells={sum(expected.values())} "
                            f"observed_cells={sum(observed.values())}"))
            for pair, count in expected.items():
                expected_fraction = count / len(keys) if keys else 0.0
                observed_fraction = observed_fractions.get(pair, math.nan)
                if (not math.isfinite(observed_fraction)
                        or not math.isclose(
                            observed_fraction, expected_fraction,
                            rel_tol=1e-9, abs_tol=1e-12)):
                    fail(
                        check,
                        detail=(f"fraction mismatch {pair}: "
                                f"observed={observed_fraction} "
                                f"expected={expected_fraction}"))
        except Exception as exc:
            fail(check, detail=str(exc))
        finish(check, before, f"subset_cells={len(keys)}")

    before = len(failures)
    plot = (Path(figure_root) if figure_root else root / "plots") / (
        "identity_reconciliation_joint_supported_held_transitions.png")
    if not plot.is_file() or plot.stat().st_size == 0:
        fail("joint_supported_held_transition_plot_present", detail=str(plot))
    finish("joint_supported_held_transition_plot_present", before)
    return failures, summaries


def _check_released_metadata(task):
    root, library, ledger_fields, metadata_compare_fields, exports, expected_metadata = task
    checks = ValidationChecks()
    warn = checks.fail
    for product, eligible in exports:
        path = root / "final_assignments" / f"{library}.{product}_cells.tsv.gz"
        observed_keys = set()
        try:
            with open_text(str(path), "rt") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                fields = reader.fieldnames or []
                required = ledger_fields | {"library_id", "reconciled_donor_genotype",
                    "reconciled_droplet_state", "reconciled_uid", "uid_candidate_count", "uid_resolution_status"}
                if len(fields) != len(set(fields)) or not required.issubset(fields):
                    warn("released_metadata_schema", library,
                         detail="Missing or duplicate full-ledger/consumer columns")
                for row in reader:
                    barcode = clean(row.get("barcode"))
                    if (row.get("library") != library or row.get("library_id") != library
                            or not barcode or barcode in observed_keys or barcode not in eligible):
                        warn("released_metadata_key_contract", library, barcode)
                        continue
                    observed_keys.add(barcode)
                    expected_digest, expected_uid, expected_state = expected_metadata[barcode]
                    if ledger_payload_digest(row, metadata_compare_fields) != expected_digest:
                        warn("released_metadata_matches_full_ledger", library, barcode)
                    if canonical_genotype(row.get("reconciled_donor_genotype")) != eligible[barcode]:
                        warn("released_metadata_uses_actual_final_identity", library, barcode)
                    if enum_value(row.get("reconciled_uid")) != expected_uid:
                        warn("released_metadata_uses_final_uid", library, barcode)
                    if enum_value(row.get("reconciled_droplet_state")) != expected_state:
                        warn("released_metadata_uses_final_droplet_state", library, barcode)
            if observed_keys != set(eligible):
                warn("released_metadata_exact_ready_keys", library,
                     detail=f"expected={len(eligible)} observed={len(observed_keys)}")
        except Exception as exc:
            warn("released_metadata_readable", library, detail=str(exc))
    return checks.failures


@lru_cache(maxsize=4096)
def _tested_genotypes(text):
    return frozenset(canonical_genotype(g) for g in text.split("|") if clean(g))


_TRACE_AXIS_GRADES = {"TIED", "UNAVAILABLE"} | {
    f"{strength}_{side}" for strength in ("QUALIFIED", "STABLE", "WEAK") for side in ("LEFT", "RIGHT")
}


def _signed_copy_nomination_provider(library, receipt, marker):
    """Read the original signed nomination and fit summaries once for a capture with a copy claim."""
    from final_identity_assessment import _candidate_audit
    from identity_assay_evidence import release_pair_votes
    from identity_release_receipts import _verify_files
    source = receipt["source"]
    decisions = Path(source["decisions"])
    audit = _candidate_audit(source, library)
    if audit is None:
        raise ValueError(f"{library}: a bilateral copy claim needs the signed candidate audit")
    paths = [decisions / "reconciliation_manifest.json", decisions / f"{library}.reconciled_cells.tsv.gz", audit]
    _verify_files({str(path): source["files"][str(path)] for path in paths}, marker, receipt.get("source_stamps"))
    return release_pair_votes(decisions, library, candidate_audit=audit)


def _signed_copy_nomination_error(row, provider):
    """Compare serialized scope to independently reconstructed per-assay nominations for the cell."""
    winner = _genotype_expectation_key(row["direct_comparison_winner"])
    if (provider.capture_ploidy_context != "DIPLOID_ONLY" or not winner
            or winner != _genotype_expectation_key(provider.baseline_anchor)
            or winner != _genotype_expectation_key(row["direct_score_reference"])
            or not hasattr(provider, "nomination_sources")):
        return "copy requalification does not match its authenticated capture and retained donor"
    expected = {g: sorted(labels) for g, labels in provider.nomination_sources.items()
                if _genotype_expectation_key(g) != winner}
    trace = json.loads(row["direct_comparison_trace"])
    proof = trace.get("copy_nomination_proof")
    if not isinstance(proof, dict) or proof.get("nomination_sources") != expected:
        return "copy proof differs from the independently reconstructed current assay nominations"
    return ""


def _copy_nomination_proof_error(row, trace, tested, winner):
    """Require actual two-assay wins on every current nominee and both copy controls."""
    warnings = set(clean(row.get("direct_comparison_warning")).split("|"))
    proof = trace.get("copy_nomination_proof")
    tag = "BILATERAL_EXACT_COPY_CONTROLS"
    archive_tag = "DEMUX_BASELINE_REQUALIFIED_WITH_ARCHIVED_COPY_CONTROLS"
    if tag not in warnings:
        return "unexpected baseline copy proof" if proof is not None or archive_tag in warnings else ""

    from identity_direct_comparison import _both_assays_support_copy_winner
    if (not isinstance(proof, dict) or trace["reason"] != "DIRECT_DIPLOID_CONTROLS"
            or row.get("capture_ploidy_context") != "DIPLOID_ONLY"
            or row.get("direct_diploid_comparison") != "PASS" or row.get("direct_comparison_status") != "SUPPORTED"
            or DEMUX_BASELINE_RETENTION in warnings or "DEMUX_RETENTION_ON_PARTIAL_COMPARISON" not in warnings):
        return "bilateral copy proof requires a supported diploid-only singleton with its prior retention warning"
    sources = proof.get("nomination_sources")
    pairs = proof.get("nominee_pairs")
    if (not isinstance(sources, dict) or not isinstance(pairs, list)
            or any(not name or not isinstance(labels, list) or not labels
                   or not all(isinstance(label, str) and label for label in labels) for name, labels in sources.items())):
        return "bilateral copy proof lacks its signed nomination scope"
    if archive_tag in warnings and "VERIFIED_ARCHIVED_COPY_CONTROLS" not in warnings:
        return "archived copy proof lacks its archived-control provenance"
    old = proof.get("previous_warnings")
    old_decision = proof.get("previous_decision")
    if (not isinstance(old, list) or not all(isinstance(v, str) for v in old)
            or DEMUX_BASELINE_RETENTION not in old or set(old) - {DEMUX_BASELINE_RETENTION} - warnings
            or not isinstance(old_decision, dict) or not old_decision.get("reason") or not old_decision.get("pairs")):
        return "bilateral copy proof lost the prior donor-only decision or its warnings"
    roster = set(clean(row.get("capture_expected_genotypes")).split("|"))
    if (winner not in roster or any(len(donor_components(g)) != 1 for g in roster)
            or "QUALIFIED_COPY_CONTROL_OPPOSITION" in warnings):
        return "bilateral copy proof requires a rostered donor in a singleton-only capture without qualified opposition"
    winner_key = _genotype_expectation_key(winner)
    menu = {_genotype_expectation_key(g) for g in tested}
    required = {_genotype_expectation_key(name) for name in sources}
    if winner_key in required or not required <= menu or len(trace["pairs"]) != 2:
        return "bilateral copy proof is inconsistent with the measured donor menu"
    observed = set()
    for i, pair in enumerate(pairs + trace["pairs"]):
        if not isinstance(pair, dict) or pair.get("winner") not in {"LEFT", "RIGHT"}:
            return "bilateral copy proof lacks an oriented win"
        side = pair["winner"]
        other = "RIGHT" if side == "LEFT" else "LEFT"
        if not all(isinstance(pair.get(k), str) and pair[k] for k in ("left", "right")):
            return "bilateral copy proof lacks donor endpoints"
        rival = _genotype_expectation_key(pair[other.lower()])
        assays = pair.get("assays")
        if (_genotype_expectation_key(pair[side.lower()]) != winner_key or rival not in menu or rival == winner_key
                or not isinstance(assays, dict) or not all(isinstance(v, dict) and isinstance(v.get("native"), str)
                                                           and v["native"] for v in assays.values())
                or not _both_assays_support_copy_winner(assays, 1 if side == "LEFT" else -1)):
            return "bilateral copy proof lacks qualified raw and adjusted RNA and ATAC support for the stated donor"
        if i < len(pairs):
            if rival in observed:
                return "duplicate nominee in bilateral copy proof"
            observed.add(rival)
    return "" if observed == required else "bilateral copy proof omits or adds a nominated rival"


def _decision_trace_error(row, tested, remaining, winner):
    try:
        trace = json.loads(row.get("direct_comparison_trace") or "null")
    except (ValueError, TypeError):
        return "invalid direct decision trace JSON"
    if not isinstance(trace, dict) or not isinstance(trace.get("reason"), str) or not trace["reason"].strip():
        return "direct decision trace lacks a reason"
    pairs = trace.get("pairs")
    if not isinstance(pairs, list) or len(pairs) > 2:
        return "invalid number of decisive pairs"
    menu = {_genotype_expectation_key(g) for g in tested | remaining}
    if "tested_donor_mixtures" in trace:
        from identity_reconciliation_common import exclusive_mixture_contrasts
        if (row.get("direct_comparison_status") != "SUPPORTED" or row.get("capture_ploidy_context") != "TETRAPLOID_POSSIBLE"
                or trace["reason"] != "DIRECT_DONOR_WINNER" or DEMUX_BASELINE_RETENTION in clean(row.get("direct_comparison_warning")).split("|")
                or not exclusive_mixture_contrasts(winner, tested, trace["tested_donor_mixtures"])):
            return "mixed-capture copy evidence is inconsistent with the donor decision or its tested mixtures"
    if "eliminated_retained_donor" in trace:
        eliminated = _genotype_expectation_key(trace["eliminated_retained_donor"])
        survivors = {_genotype_expectation_key(g) for g in remaining}
        if (not eliminated or eliminated not in menu or eliminated in survivors or not survivors
                or row.get("direct_comparison_complete") != "TRUE"
                or row.get("direct_comparison_status") not in {"CONFLICT", "INSUFFICIENT"}):
            return "retained donor elimination requires a completed unresolved comparison that tested and excluded the donor"
    contrast_winners = set()
    defeated_by_winner = []
    winner_key = _genotype_expectation_key(winner) if winner else ()
    seen = set()
    for pair in pairs:
        if not isinstance(pair, dict) or pair.get("winner") not in ("LEFT", "RIGHT", "NONE"):
            return "direct decision trace lacks an oriented pair result"
        if any(not isinstance(pair.get(key), str) for key in ("left", "right")):
            return "direct decision trace lacks donor endpoints"
        endpoints = {_genotype_expectation_key(name) for name in (pair["left"], pair["right"])}
        edge = frozenset(endpoints)
        if len(edge) != 2 or not all(edge) or not edge <= menu or edge in seen:
            return "decisive pair is duplicated or outside the stated donor comparisons"
        seen.add(edge)
        assays = pair.get("assays")
        if not isinstance(assays, dict) or assays.keys() - {"rna", "atac"}:
            return "invalid assay in direct decision trace"
        for grade in assays.values():
            if not isinstance(grade, dict) or not all(isinstance(grade.get(key), str) and grade[key]
                    for key in ("native", "raw", "adjusted")):
                return "decisive assay lacks its native, raw or adjusted evidence grade"
            if grade["raw"] not in _TRACE_AXIS_GRADES or grade["adjusted"] not in _TRACE_AXIS_GRADES:
                return "invalid oriented evidence grade in direct decision trace"
        side = pair["winner"]
        if side != "NONE":
            if not assays:
                return "decisive pair winner lacks per-assay evidence"
            pair_winner = _genotype_expectation_key(pair[side.lower()])
            contrast_winners.add(pair_winner)
            if winner_key == pair_winner:
                other = pair["right"] if side == "LEFT" else pair["left"]
                defeated_by_winner.append(set(donor_components(other)))
    if winner and winner_key not in contrast_winners:
        return "supported donor is missing from the winning evidence in its decision trace"
    nominated_diploid = (row.get("capture_ploidy_context") == "DIPLOID_ONLY"
                         and row.get("direct_diploid_comparison") == "PASS"
                         and "NOMINATED_DONOR_COMPARISONS" in clean(row.get("direct_comparison_warning")).split("|"))
    if nominated_diploid or trace["reason"] == "DIRECT_DIPLOID_CONTROLS":
        donor = set(donor_components(winner))
        if (row.get("direct_diploid_comparison") != "PASS" or len(donor) != 1
                or not any(len(g) == 1 and g != donor for g in defeated_by_winner)
                or not any(len(g) == 2 and donor <= g for g in defeated_by_winner)):
            return "diploid assignment lacks winning contrasts against a different donor and a donor-containing mixture"
    return _copy_nomination_proof_error(row, trace, tested, winner)


def direct_comparison_error(row):
    status = clean(row.get("direct_comparison_status"))
    winner = canonical_genotype(row.get("direct_comparison_winner"))
    complete = clean(row.get("direct_comparison_complete")).upper()
    diploid = clean(row.get("direct_diploid_comparison"))
    tested = _tested_genotypes(clean(row.get("direct_comparison_tested")))
    remaining = _tested_genotypes(clean(row.get("direct_comparison_remaining")))
    reference = canonical_genotype(row.get("direct_score_reference"))
    if not status:
        if clean(row.get("direct_comparison_trace")):
            return "direct decision trace exists without a comparison status"
        return "direct comparison fields lack a status" if any((winner, complete, diploid, tested, remaining, reference)) else ""
    if status not in {"SUPPORTED", "CONFLICT", "INSUFFICIENT", "INCOMPLETE_MENU"} or complete not in {"TRUE", "FALSE"}:
        return "invalid direct comparison status or completeness"
    if diploid not in {"PASS", "INSUFFICIENT"}:
        return "invalid direct diploid comparison status"
    if DEMUX_BASELINE_RETENTION in clean(row.get("direct_comparison_warning")).split("|") and (
            status != "SUPPORTED" or diploid == "PASS"):
        return "demux baseline retention can support only donor identity"
    if status == "SUPPORTED":
        winner_donors = set(donor_components(winner))
        incumbent_tested = reference in tested
        if "NOMINATED_DONOR_COMPARISONS" in clean(row.get("direct_comparison_warning")).split("|"):
            incumbent = (canonical_genotype(row.get("incumbent_population_genotype"))
                         or canonical_genotype(row.get(RETENTION_FIELDS[0])) or canonical_genotype(row.get("final_assignment"))
                         or canonical_genotype(row.get("assessment_final_assignment"))
                         or canonical_genotype(row.get("comparison_current_assignment")) or reference)
            incumbent_tested = any(_genotype_expectation_key(g) == _genotype_expectation_key(incumbent) for g in tested)
        if (complete != "TRUE" or not winner_donors or not reference or not incumbent_tested or winner not in tested
                or winner not in remaining or not remaining.issubset(tested)
                or any(set(donor_components(g)) != winner_donors for g in remaining)):
            return "supported donor requires its reference, winner and all surviving equivalents in the measured menu"
        if diploid == "PASS":
            if len(winner_donors) != 1:
                return "a multi-donor winner cannot establish single-donor diploidy"
            donor, = winner_donors
            rivals = [set(donor_components(g)) for g in tested]
            if not (any(len(g) == 1 and donor not in g for g in rivals)
                    and any(len(g) == 2 and donor in g for g in rivals)):
                return "single-donor ploidy requires actual singlet and donor-containing pair comparisons"
    elif winner or diploid == "PASS":
        return "unresolved donor record claims a winner or verified single-donor ploidy"
    return _decision_trace_error(row, tested, remaining, winner)


def released_donor_errors(row, known_donors, evidence_mode):
    donor = canonical_genotype(row.get("released_donor_identity"))
    parts = donor_components(donor)
    if not parts or not set(parts) <= known_donors:
        return ["missing real released donor from the recorded donor catalogue"]
    basis = clean(row.get("donor_release_basis"))
    historical_only = (basis == "RETAINED_CURRENT_WITH_REVIEW" and historical_donor_ruled_out(row, donor))
    if (row.get("downstream_release_status") != (RULED_OUT_DONOR_RELEASE if historical_only else "READY")
            or canonical_genotype(row.get("historical_ruled_out_donor")) != (donor if historical_only else "")):
        return ["downstream eligibility and historical donor must reflect measured exclusion of this exact donor"]
    current = canonical_genotype(row.get("comparison_current_assignment"))
    proposal = canonical_genotype(row.get("nominated_proposal"))
    status = clean(row.get("donor_challenger_status"))
    resolution = clean(row.get("donor_identity_resolution_status"))
    cell = clean(row.get("cell_review_disposition"))
    if not cell and row.get("review_record_scope") == "CELL":
        cell = clean(row.get("review_disposition"))
    if basis == "MEASURED_DIPLOID_DOUBLET":
        if (row.get("capture_ploidy_context") != "DIPLOID_ONLY" or donor != confirmed_doublet_proposal(row, evidence_mode)
                or len(parts) != 2 or len(set(parts)) != 2 or row.get("reconciled_droplet_state") != "TECHNICAL_MULTIPLET"):
            return ["released doublet must preserve both donors and measured diploid-only occupancy"]
    elif basis == "SUPPORTED_ENDPOINT":
        direct = direct_release_endpoint(row)
        expected = (current if cell == "KEEP_CURRENT" else proposal if cell == "ACCEPT_PROPOSAL" else
                    current if direct == "CURRENT" else proposal if direct == "PROPOSAL" else
                    canonical_genotype(row.get("measured_endpoint_genotype")) if direct == "MEASURED" else
                    current if status == "CURRENT_SUPPORTED" else proposal if status == "PROPOSAL_SUPPORTED" else "")
        if set(parts) != set(donor_components(expected)) or resolution != "SUPPORTED":
            return ["supported release disagrees with donor evidence"]
    elif basis in {"RETAINED_CURRENT_PENDING_APPLICATION", "RETAINED_CURRENT_WITH_REVIEW", "RETAINED_CURRENT"}:
        expected_donor = retention_incumbent(row)[1] if basis != "RETAINED_CURRENT" else current
        if donor != expected_donor and (basis != "RETAINED_CURRENT" or set(parts) != set(donor_components(expected_donor))):
            return ["retained release changed the published donor"]
        if basis == "RETAINED_CURRENT_WITH_REVIEW" and (
                resolution == "SUPPORTED" or row.get("review_required") != "TRUE"
                or not clean(row.get("review_reason")) or row.get("review_reason") == "NONE"):
            return ["retained donor conflict lost its warning or was labeled supported"]
    else:
        return [f"unknown release basis {basis}"]
    if (len(parts) != len(set(parts)) and row.get("reconciled_biological_ploidy") != "TETRAPLOID"
            and basis not in {"RETAINED_CURRENT_WITH_REVIEW", "RETAINED_CURRENT_PENDING_APPLICATION"}):
        return ["repeated donor without supported tetraploidy"]
    return []


PREDECESSOR_COMPACT_FIELDS = (
    "assignment_status", "released_donor_identity", "downstream_release_status", "review_reason", "final_assignment",
    "reconciled_biological_ploidy", "reconciled_droplet_state",
)


def validate_prior_hold_snapshot(aggregate, receipt, current_keys, recorded_prior, prior_warnings, *,
                                 libraries=None, population_rollbacks=()):
    """Bind the prior reason and challenger records to the exact published input."""
    from evidence_files import raw_digest

    source = receipt["source"]
    snapshots = {
        "identity_prior_assignments.tsv.gz": "aggregate/identity_assignments.tsv.gz",
        "identity_prior_review_needed.tsv.gz": "aggregate/identity_review_needed.tsv.gz",
    }
    previous_receipt = aggregate / "identity_prior_release_receipt.json"
    if not previous_receipt.is_file() and source.get("release_policy_only_replay") is not True:
        return None
    if raw_digest(previous_receipt) != source.get("replayed_from_receipt_sha256"):
        raise ValueError("Prior assignment and review snapshot belongs to a different generation")
    prior = json.loads(previous_receipt.read_bytes())
    prior_method = prior["source"].get("donor_release_method")
    for filename, original in snapshots.items():
        expected = prior["products"][original]
        if not expected or raw_digest(aggregate / filename) != expected:
            raise ValueError(f"Prior release snapshot differs from published product {original}")

    prior_keys = set()
    held = {}
    for row in iter_tsv(str(aggregate / "identity_prior_assignments.tsv.gz")):
        if libraries is not None and row["library"] not in libraries:
            continue
        key = (row["library"], row["barcode"])
        if not all(key) or key in prior_keys:
            raise ValueError(f"Duplicate or blank prior assignment key {key}")
        prior_keys.add(key)
        row["downstream_release_status"] = row["downstream_eligibility"]
        row.update(zip(RETENTION_FIELDS, published_retention_incumbent(row, prior_method)))
        # A population rollback restores the original comparison donor as the
        # effective incumbent. The archived assignment and donor remain signed
        # predecessor fields. Also authenticate the exact pre-gate incumbent.
        fields = (*PREDECESSOR_COMPACT_FIELDS, RETENTION_FIELDS[0]) if key in population_rollbacks else (
            *PREDECESSOR_COMPACT_FIELDS, *RETENTION_FIELDS)
        if ledger_payload_digest(row, fields) != recorded_prior.get(key):
            raise ValueError(f"Prior classifications changed in the current release for {key}")
        if (row["downstream_eligibility"] == "HELD_FOR_REVIEW"
                or row["assignment_status"] == ASSIGNMENT_STATUS_REVIEW):
            held[key] = (canonical_genotype(row["current_assignment"]), row["review_reason"])
    if current_keys != prior_keys:
        raise ValueError(f"Release barcode universe differs from predecessor: "
                         f"{len(prior_keys - current_keys)} missing, {len(current_keys - prior_keys)} extra")
    seen_review = set()
    for row in iter_tsv(str(aggregate / "identity_prior_review_needed.tsv.gz")):
        if libraries is not None and row["library"] not in libraries:
            continue
        key = (row["library"], row["barcode"])
        if key not in prior_keys or key in seen_review:
            raise ValueError(f"Invalid prior review key {key}")
        seen_review.add(key)
        if key in held:
            current, reason = held[key]
            if prior_warnings.get(key) != (row["nominated_proposal"], row["review_reasons"]):
                raise ValueError(f"Missing or altered prior nominee or reason for {key}")
            if (not clean(reason) or reason == "NONE" or row["review_reason"] != reason
                    or canonical_genotype(row["comparison_current_assignment"]) != current
                    or not re.fullmatch(r"[0-9a-f]{64}", row["review_evidence_sha256"])):
                raise ValueError(f"Prior held donor reason, current donor, or evidence binding invalid for {key}")
    if held.keys() - seen_review:
        raise ValueError(f"Missing prior review evidence for {len(held.keys() - seen_review)} held cells")
    return f"all predecessor cells={len(prior_keys)}, preserved prior donor holds={len(held)}"


def validate_downstream_safe_exports(
        final_root, libs, expected_keys=None, evidence_mode="rna",
        figure_root="", expected_exclusions=None, expected_droplet_states=None, workers=1, *,
        authenticated_decision_keys=False, staged_assessment=False):
    """Validate authoritative cell, application and consumer contracts."""
    summaries = []
    warnings = []
    root = Path(final_root)
    aggregate = root / "aggregate"
    figures = Path(figure_root) if figure_root else root / "plots"
    selected = {f"lib{number}" for number in libs}
    ledger_path = aggregate / "identity_reconciliation_final_cells.tsv.gz"
    required_fields = {
        "library", "barcode", *THREE_STATE_ASSIGNMENT_FIELDS,
        "comparison_current_assignment", "nominated_proposal",
        "preliminary_reconciliation_action", "preliminary_action_applied",
        "preliminary_reconciled_assignment",
        "preliminary_decision_reason_codes", "review_record_scope",
        "review_disposition", "nuclear_reconciliation_status",
        "atac_evidence_status", "mitochondrial_evidence_status",
        "ploidy_evidence_status", "occupancy_evidence_status",
        "technical_state", "ambient_frozen_proposal_minus_current_c",
        "ambient_assignment_effect_c_minus_b", "ambient_matched_refit_proposal_minus_current_c", "production_assignment",
        "downstream_release_status", "final_schema_version",
        "released_donor_identity", "donor_challenger_status",
        "reconciled_droplet_state",
        *DOWNSTREAM_SAFE_ASSIGNMENT_FIELDS, *READABLE_IDENTITY_FIELDS,
        "application_status", "application_mode",
    }
    expected_by_library = {library: {} for library in selected}
    eligible_by_library = {library: {} for library in selected}
    confirmed_single_by_library = {library: {} for library in selected}
    eligible_metadata_expected = {library: {} for library in selected}
    # These are required v9 publication products, including valid empty files
    # when no cells are READY. Their absence cannot silently disable checks.
    eligible_metadata_libraries = selected
    metadata_compare_fields = ()
    primary_by_key = {}
    comparison_fields = (*THREE_STATE_ASSIGNMENT_FIELDS, *READABLE_IDENTITY_FIELDS)
    safe_alias_by_key = {}
    status_counts = defaultdict(Counter)
    applied_transition_counts = Counter()
    review_transition_counts = Counter()
    real_change_questions = 0
    resolved_real_change_questions = 0
    unknown_action_questions = 0

    def warn(check, library="", barcode="", detail=""):
        warnings.append({
            "check": check, "library": library, "barcode": barcode,
            "detail": detail,
        })

    def summarize(check, before, detail=""):
        count = len(warnings) - before
        summaries.append({
            "check": check,
            "status": "PASS" if count == 0 else (
                "WARN" if check == "reconciliation_figures_present" else "FAIL"),
            "n_failures": count,
            "detail": detail,
        })

    # Compare occupancy exports to independently resolved decisions. Comparing
    # only the final ledger and its own export lets a missing value pass twice.
    before = len(warnings)
    from occupancy_diploid_origin import SOURCE_FIELDS, MARKER_FIELDS, align_final_origin, origin_downgraded, origin_lookup, rebind_final_donor_origin
    from identity_reconciliation import (
        FINAL_SCHEMA_VERSION, CAPTURE_DONOR_RELEASE_SCHEMAS, PREDECESSOR_RELEASE_FIELDS, capture_roster, capture_release_fields,
        _policy_capture_decisions, _replay_culture_context,
        _release_population_context, _population_final_member,
    )
    from identity_reconciliation_common import release_endpoint
    from identity_release_receipts import RECEIPT, check_source_schema
    evidence_by_key = {}
    population_claims = {}
    measured_cases = defaultdict(list)
    population_rollbacks = set()
    native_replay = {}
    documented_pairs = defaultdict(set)
    verified_copy_scopes = set()
    local_metadata = defaultdict(dict)
    capture_contexts = {}
    known_donors = set()

    @lru_cache(maxsize=1)
    def direct_mt_by_barcode(lib):
        path = root / "decisions" / f"{lib}.reconciled_cells.tsv.gz"
        return {bc: value for bc, value in projected_rows(path, ("barcode", "empirical_mt")) if clean(value)}
    attested_method = ""
    requires_replay = False
    policy_replay = False
    replay_parent = None
    direct_products = None
    expected_review_rows = {}
    field_tuple = tuple(SOURCE_FIELDS)
    occupancy_fields = OCCUPANCY_ENDPOINT_FIELDS
    required_fields.update((*RETENTION_FIELDS, "capture_line_uid_candidates", *("predecessor_" + n for n in PREDECESSOR_RELEASE_FIELDS),
                            *SOURCE_FIELDS, *occupancy_fields, "final_occupancy_status",
                            "donor_identity_resolution_status", "donor_identity_recommendation",
                            "nn_supported_ploidy", "reconciled_biological_ploidy"))
    try:
        decision_manifest = json.loads((root / "decisions" / "reconciliation_manifest.json").read_bytes())
        _, event_min, apply_min = _release_population_context(root / "decisions")
        population_counts = Counter()
        nn_confidence = published_nn_confidence(decision_manifest)
        measurements = decision_manifest.get("input_generations", {}).get("measurements", {})
        metadata_inputs = {Path(path).name: Path(path) for path in measurements
                           if Path(path).name in {"library_expected_genotypes.tsv", "global_biological_lines.tsv", "global_donors.tsv"}}
        if len(metadata_inputs) != 3:
            raise ValueError("Required capture roster, global donors, or biological line metadata are missing")
        known_donors = {clean(item["donor_id"]) for item in iter_tsv(str(metadata_inputs["global_donors.tsv"]))}
        global_lines = {canonical_genotype(r["canonical_genotype"]) for r in iter_tsv(str(metadata_inputs["global_biological_lines.tsv"]))}
        for item in iter_tsv(str(metadata_inputs["library_expected_genotypes.tsv"])):
            genotype = canonical_genotype(item["canonical_genotype"])
            local_metadata[item["library"]][genotype] = item
            parts = donor_components(genotype)
            if genotype in global_lines and len(parts) == len(set(parts)) == 2:
                documented_pairs[item["library"]].add(genotype)
        manifest = aggregate / RECEIPT
        release_nn_confidence = nn_confidence
        if manifest.is_file():
            release_receipt = json.loads(manifest.read_bytes())
            signed_source = release_receipt["source"]
            from evidence_files import raw_digest as file_digest
            event_table = "all_libraries.identity_events.tsv"
            pinned_events = signed_source["files"].get(str(Path(signed_source["decisions"]) / event_table))
            if pinned_events != file_digest(root / "decisions" / event_table):
                raise ValueError("Exact population counts differ from the decision events bound to the release")
            if signed_source.get("direct_comparison_applied") is True:
                direct_products = {} if staged_assessment else release_receipt["products"]
            release_nn_confidence = float(signed_source.get("release_nn_tetraploid_min", nn_confidence))
            attested_method = signed_source.get("donor_release_method")
            replay_parent = signed_source.get("replayed_from_receipt_sha256")
            policy_replay = signed_source.get("release_policy_only_replay") is True
            requires_replay = (not policy_replay and attested_method == FINAL_SCHEMA_VERSION
                               and (bool(signed_source.get("replayed_from_receipt_sha256"))
                                    or decision_manifest.get("final_donor_occupancy_method") not in CAPTURE_DONOR_RELEASE_SCHEMAS))
        overlay = aggregate / REPLAY_EVIDENCE_FILE
        if overlay.is_file():
            for native in iter_tsv(str(overlay)):
                key = (native["library"], clean(native["barcode"]))
                if key[0] in selected:
                    if not key[1] or key in native_replay:
                        warn("replay_endpoint_evidence_unique", *key)
                    native_replay[key] = (canonical_genotype(native["previous_proposal"]),
                                       canonical_genotype(native["nominated_proposal"]),
                                       native["donor_challenger_status"], native["native_evidence_sha256"])
        cultures = _replay_culture_context(metadata_inputs["library_expected_genotypes.tsv"].parent,
                                          decision_manifest, libs, require_recorded=bool(replay_parent))
        culture_lookups = {lib: origin_lookup(cultures, lib) for lib in selected}
        for lib in selected:
            source_path = root / "decisions" / f"{lib}.reconciled_cells.tsv.gz"
            check_source_schema(source_path)
            capture_keys = []
            direct_rows = {}
            if direct_products is not None:
                copy_provider = None
                name = f"{lib}.final_identity_assessment.tsv.gz"
                if not staged_assessment and not direct_products.get("aggregate/" + name):
                    raise ValueError(f"Direct donor assessment missing from release receipt: {name}")
                for i, assessment in enumerate(iter_tsv(str(aggregate / name))):
                    if i == 0 and not set(DIRECT_FIELDS).issubset(assessment):
                        raise ValueError(f"Direct donor assessment missing comparison fields: {name}")
                    barcode = clean(assessment["barcode"])
                    if assessment["library"] != lib or not barcode or barcode in direct_rows:
                        raise ValueError(f"Invalid direct assessment key {lib}/{barcode}")
                    direct_rows[barcode] = ledger_payload_digest(assessment, DIRECT_FIELDS)
                    if "BILATERAL_EXACT_COPY_CONTROLS" in assessment["direct_comparison_warning"].split("|"):
                        if copy_provider is None:
                            copy_provider = _signed_copy_nomination_provider(lib, release_receipt, manifest)
                        scope_error = _signed_copy_nomination_error(assessment, copy_provider(barcode))
                        if scope_error:
                            warn("direct_comparison_evidence_consistent", lib, barcode, scope_error)
                        else:
                            verified_copy_scopes.add((lib, barcode))
                del copy_provider
            sources = (_policy_capture_decisions(root / "decisions", lib, local_metadata, cultures,
                       release_nn_confidence, evidence_mode, int(decision_manifest["event_min_cells"]))
                       if replay_parent else iter_tsv(str(source_path)))
            for source in sources:
                key = (lib, clean(source["barcode"]))
                capture_keys.append(key[1])
                direct_digest = direct_rows.pop(key[1], None)
                if direct_products is not None and direct_digest is None:
                    raise ValueError(f"Missing donor assessment for {lib}/{key[1]}")
                if source.get("library") != lib or not key[1] or key in evidence_by_key:
                    warn("resolved_droplet_state_source_unique", *key)
                if source.get("diploid_support_basis") == "QC_PASS_HIGH_DIPLOID_NN":
                    # Legacy diploid origin was inferred from a low score. The release
                    # must preserve its measurements while retiring that inference.
                    source.update(final_assignment=source.get("diploid_origin_donor"), downstream_release_status="READY",
                                  reconciled_droplet_state="SINGLE_CELL")
                    align_final_origin(source)
                raw_digest = ledger_payload_digest(source, field_tuple)
                marker_measurement_digest = ledger_payload_digest(source, MARKER_FIELDS)
                source["occupancy_evidence_status"] = clean(source.get("occupancy_resolution_status")) or "NOT_APPLICABLE"
                occupancy_digest = ledger_payload_digest(source, occupancy_fields)
                current = canonical_genotype(source.get("current_refined_assignment")) or canonical_genotype(source.get("original_demux_assignment"))
                state = (current, canonical_genotype(source.get("proposed_donor_genotype")) or current,
                         source.get("current_physical_state"), source.get("proposed_physical_state"))
                donor = canonical_genotype(source.get("diploid_origin_donor"))
                source_ploidy_unresolved = source.get("diploid_origin") == "PLOIDY_UNRESOLVED"
                direct_origin_digest = None
                if donor and (clean(source.get("explicit_diploid_input_uids")) or clean(source.get("compatible_fusion_uids"))):
                    direct_origin_digest = ledger_payload_digest({**source, **direct_diploid_origin(source)}, field_tuple)
                source.update(final_assignment="", downstream_release_status="HELD_FOR_REVIEW")
                align_final_origin(source)
                evidence_by_key[key] = (*state, donor, source_ploidy_unresolved, raw_digest, ledger_payload_digest(source, field_tuple),
                                        direct_origin_digest, marker_measurement_digest, occupancy_digest, clean(source.get("donor_challenger_status")),
                                        nn_supported_ploidy(source, release_nn_confidence),
                                        clean(source.get("explicit_multiplet_evidence")).lower() in TRUE_VALUES,
                                        verified_nn_score(source), canonical_genotype(source.get("original_demux_assignment")),
                                        tuple(clean(source.get(f)) for f in ("nn_prob_tetraploid", "nn_qc_pass", "nn_ploidy_call")),
                                        direct_digest)
            if direct_rows:
                raise ValueError(f"{lib} contains {len(direct_rows)} assessments outside the decision barcode universe")
            capture_contexts[lib] = capture_release_fields(capture_roster(lib, capture_keys, local_metadata[lib]))
    except Exception as exc:
        warn("resolved_droplet_state_source_readable", detail=str(exc))
        summarize("resolved_droplet_state_source", before)
        return warnings, summaries
    summarize("resolved_droplet_state_source", before)

    before = len(warnings)
    seen = set()
    ledger_fields = set()
    try:
        with open_text(str(ledger_path), "rt") as handle:
            header = next(csv.reader(handle, delimiter="\t"), [])
        if len(header) != len(set(header)) or not required_fields.issubset(header):
            warn("three_state_fields_present", detail="Missing or duplicate ledger columns")
        for row_number, row in enumerate(iter_tsv(str(ledger_path)), 1):
            if row_number == 1:
                ledger_fields = set(row)
                metadata_compare_fields = tuple(sorted(ledger_fields - {
                    "library_id", "reconciled_donor_genotype", "reconciled_droplet_state", "reconciled_uid"}))
                comparison_fields = (*THREE_STATE_ASSIGNMENT_FIELDS, *READABLE_IDENTITY_FIELDS,
                                     *RETENTION_FIELDS, "capture_line_uid_candidates", *("predecessor_" + n for n in PREDECESSOR_RELEASE_FIELDS),
                                     *[field for field in ("joint_ambient_candidate_axis", "joint_ambient_assessment_status")
                                       if field in ledger_fields])
                missing = sorted(required_fields - ledger_fields)
                if missing:
                    warn("three_state_fields_present", detail=",".join(missing))
            library = clean(row.get("library"))
            barcode = clean(row.get("barcode"))
            key = (library, barcode)
            if library not in selected:
                continue
            if not barcode or key in seen:
                warn("three_state_unique_library_barcode", library, barcode,
                     "blank barcode or duplicate key")
                continue
            seen.add(key)
            ready = row.get("downstream_release_status") == "READY"
            released_donor = canonical_genotype(row.get("released_donor_identity"))
            challenger = clean(row.get("donor_challenger_status")).upper()
            resolved_state = clean(row.get("reconciled_droplet_state")).upper()
            if not resolved_state:
                warn("final_resolved_droplet_state_present", library, barcode,
                     "resolved state must be explicit, including UNKNOWN when unresolved")
            expected_state = "UNKNOWN"
            if key not in evidence_by_key:
                warn("final_resolved_droplet_state_source_key", library, barcode)
            else:
                actual_final = canonical_genotype(row.get("final_assignment"))
                (cur, prop, cur_state, prop_state, donor, source_ploidy_unresolved, raw_digest,
                 downgraded_digest, direct_origin_digest, marker_measurement_digest, occupancy_digest, source_challenger, source_nn, source_explicit, source_score, original_demux, nn_inputs, direct_digest) = evidence_by_key[key]
                new_member = _population_final_member(row, evidence_mode)
                if new_member:
                    population_counts[library, new_member] += 1
                if direct_digest is not None and direct_digest != ledger_payload_digest(row, DIRECT_FIELDS):
                    warn("direct_comparison_matches_assessment", library, barcode)
                if (tuple(clean(row.get(f)) for f in ("nn_prob_tetraploid", "nn_qc_pass", "nn_ploidy_call")) != nn_inputs
                        or numeric_float(row.get("release_nn_tetraploid_min")) != release_nn_confidence):
                    warn("release_nn_inputs_match_decisions_and_policy", library, barcode)
                if canonical_genotype(row.get("demux_original_assignment")) != original_demux:
                    warn("final_original_donor_matches_decisions", library, barcode)
                for name, value in capture_contexts[library].items():
                    if clean(row.get(name)) != clean(value):
                        warn("capture_context_matches_physical_roster", library, barcode, name)
                if source_nn != row.get("nn_supported_ploidy"):
                    warn("ploidy_nn_matches_preliminary_measurement", library, barcode)
                nominated = canonical_genotype(row.get("nominated_proposal"))
                if canonical_genotype(row.get("comparison_current_assignment")) != cur:
                    warn("final_occupancy_endpoints_match_decisions", library, barcode)
                native = native_replay.pop(key, None)
                if requires_replay or native is not None or nominated != prop:
                    # A replay can legitimately revise physical occupancy even when
                    # the donor composition stays fixed. Each regenerated payload is
                    # bound to its original decision and to the actual published row.
                    if (attested_method != FINAL_SCHEMA_VERSION or (not nominated and (prop or cur or ready))
                            or native != (prop, nominated, challenger, replay_endpoint_digest(row))):
                        warn("replayed_proposal_requires_native_endpoint_evidence", library, barcode)
                    prop = nominated
                    cur_state, prop_state = row.get("current_physical_state"), row.get("proposed_physical_state")
                else:
                    if challenger != source_challenger and (source_challenger or attested_method != FINAL_SCHEMA_VERSION):
                        warn("final_donor_challenger_matches_decisions", library, barcode)
                    if ledger_payload_digest(row, occupancy_fields) != occupancy_digest:
                        warn("final_occupancy_evidence_matches_decisions", library, barcode)
                for genotype, prefix, status, physical in (
                        (cur, "current_", row.get("current_occupancy_status"), cur_state),
                        (prop, "", row.get("occupancy_evidence_status"), prop_state)):
                    for error in empirical_conclusion_errors(row, genotype, prefix, status, physical, source_explicit,
                            documented=genotype in documented_pairs[library], current=cur,
                            score=source_score, evidence_mode=evidence_mode, tetraploid_min=nn_confidence,
                            source_mt=lambda g: json.loads(direct_mt_by_barcode(library).get(barcode, "{}")).get(g)):
                        warn("final_endpoint_physical_evidence", library, barcode, f"{genotype}: {error}")
                # Raw endpoint occupancy remains independently attested. The reporting
                # policy interprets it separately from donor and copy-state release.
                endpoint = release_endpoint(row, actual_final)
                selected_occupancy = {"CURRENT": row.get("current_occupancy_status"),
                                      "PROPOSAL": row.get("occupancy_evidence_status")}.get(endpoint)
                if row.get("final_occupancy_status") != (selected_occupancy or "UNKNOWN"):
                    warn("final_occupancy_status_matches_decisions", library, barcode)
                doublet_pair = confirmed_doublet_proposal(row, evidence_mode)
                expected_state = {"CURRENT": cur_state, "PROPOSAL": prop_state,
                                  "MEASURED": "CELLULAR_ORIGIN_UNRESOLVED"}.get(endpoint) or "UNKNOWN"
                if doublet_pair == actual_final and doublet_pair:
                    expected_state = "TECHNICAL_MULTIPLET"
                elif expected_state == "TECHNICAL_MULTIPLET" or source_explicit:
                    expected_state = "CELLULAR_ORIGIN_UNRESOLVED"
                if resolved_state != expected_state:
                    warn("final_resolved_droplet_state_matches_decisions", library, barcode,
                         f"final={actual_final} observed={resolved_state} expected={expected_state}")
                downgraded = origin_downgraded(row, donor=donor, source_ploidy_unresolved=source_ploidy_unresolved)
                expected_origin = downgraded_digest if downgraded else raw_digest
                if row.get("biological_ploidy_basis") in DIRECT_DIPLOID_ORIGIN_BASES and donor == actual_final:
                    expected_origin = direct_origin_digest
                selected_donors = set(donor_components(actual_final))
                workbook_fusions = ""
                if row.get("donor_release_basis") == "SUPPORTED_ENDPOINT" and len(selected_donors) == 1:
                    workbook_fusions = clean(culture_lookups[library](next(iter(selected_donors)), False)
                                             .get("residual_origin_fusion_genotypes"))
                if clean(row.get("residual_origin_fusion_genotypes")) != workbook_fusions:
                    warn("residual_fusion_sources_match_capture_workbook", library, barcode)
                if row.get("donor_release_basis") == "SUPPORTED_ENDPOINT":
                    # Derive the final donor's capture facts independently from the verified
                    # workbook. The cell's observed cassette counts must still match source.
                    origin = rebind_final_donor_origin({"diploid_origin_donor": donor},
                                                       actual_final, culture_lookups[library])
                    if origin:
                        if ledger_payload_digest(row, MARKER_FIELDS) != marker_measurement_digest:
                            warn("released_origin_preserves_measured_cassette", library, barcode)
                        rebound = {**row, **origin}
                        if row.get("biological_ploidy_basis") in DIRECT_DIPLOID_ORIGIN_BASES:
                            rebound.update(direct_diploid_origin(rebound))
                        align_final_origin(rebound)
                        expected_origin = ledger_payload_digest(rebound, field_tuple)
                if ledger_payload_digest(row, field_tuple) != expected_origin:
                    warn("final_origin_fields_match_decisions", library, barcode)
            if clean(row.get("final_schema_version")) != FINAL_SCHEMA_VERSION:
                warn(
                    "three_state_schema_version", library, barcode,
                    f"observed={row.get('final_schema_version')} "
                    f"expected={FINAL_SCHEMA_VERSION}")
            status = clean(row.get("assignment_status")).upper()
            current = canonical_genotype(row.get("current_assignment", ""))
            proposal = canonical_genotype(row.get("proposed_assignment", ""))
            source_current = canonical_genotype(
                row.get("comparison_current_assignment", ""))
            source_proposal = canonical_genotype(
                row.get("nominated_proposal", ""))
            prior_endpoint = canonical_genotype(row.get("incumbent_population_genotype"))
            measured = canonical_genotype(row.get("measured_endpoint_genotype"))
            winner_parts = set(donor_components(row.get("direct_comparison_winner")))
            if ((row.get("direct_comparison_status") == "SUPPORTED" and winner_parts
                 and all(winner_parts != set(donor_components(g)) for g in (source_current, source_proposal)))
                    or any(clean(row.get(field)) for field in MEASURED_ENDPOINT_FIELDS)):
                measured_cases[library].append(row)
            if (row.get("unexpected_line_event_min_cells") != str(event_min)
                    or row.get("unexpected_line_autoapply_min_cells") != str(apply_min)):
                warn("population_policy_matches_decisions", library, barcode)
            for role, endpoint in (("current", source_current), ("proposal", source_proposal), ("incumbent", prior_endpoint),
                                   ("measured", measured)):
                if canonical_genotype(row.get(role + "_population_genotype")) != endpoint:
                    warn("population_bound_to_exact_endpoint", library, barcode, role)
                claimed = row.get(role + "_population_support_cells")
                population_claims.setdefault((library, endpoint, claimed), barcode)
            final = canonical_genotype(row.get("final_assignment", ""))
            action = (
                clean(row.get("preliminary_reconciliation_action", ""))
                or clean(row.get("reconciliation_final_action", ""))).upper()
            known_action = (
                action in PRIMARY_CHANGE_ACTIONS
                or action in CONTEXT_OR_DIAGNOSTIC_ACTIONS)
            real_change_proposal = independent_primary_change_question(row)
            scope = clean(row.get("review_record_scope", "")).upper()
            disposition = clean(row.get("review_disposition", "")).upper()
            cell_disposition = clean(row.get("cell_review_disposition")).upper() or (disposition if scope == "CELL" else "")
            blockers = independent_evidence_blockers(row, evidence_mode)
            if real_change_proposal:
                real_change_questions += 1
                if status == ASSIGNMENT_STATUS_FINE:
                    resolved_real_change_questions += 1
            elif not known_action:
                unknown_action_questions += 1
            if not known_action and not cell_disposition and status != ASSIGNMENT_STATUS_REVIEW:
                warn("unknown_action_requires_review", library, barcode, action)
            direct = direct_release_endpoint(row)
            direct_error = direct_comparison_error(row)
            if ("BILATERAL_EXACT_COPY_CONTROLS" in row.get("direct_comparison_warning", "").split("|")
                    and (library, barcode) not in verified_copy_scopes):
                direct_error = direct_error or "copy claim lacks independent verification against current per-assay nominees"
            if direct_error:
                warn("direct_comparison_evidence_consistent", library, barcode, direct_error)
            supported_challenger = bool(direct) or challenger in {"CURRENT_SUPPORTED", "PROPOSAL_SUPPORTED"}
            if challenger not in {"CURRENT_SUPPORTED", "PROPOSAL_SUPPORTED", "CONFLICT", "INSUFFICIENT"}:
                warn("donor_challenger_status_present", library, barcode)
            release_basis = row.get("donor_release_basis")
            for error in released_donor_errors(row, known_donors, evidence_mode):
                warn("every_barcode_releases_a_source_donor", library, barcode, error)
            review_actions = {
                "KEEP_CURRENT_CONFLICTED", "REVIEW_CELLULAR_ORIGIN",
                "REVIEW_UNEXPECTED_IDENTITY", "REVIEW_HOMOTET_OCCUPANCY",
                "UNRESOLVED_INSUFFICIENT_EVIDENCE",
            }
            if (action in review_actions and not cell_disposition and not supported_challenger
                    and status != ASSIGNMENT_STATUS_REVIEW):
                warn("cell_conflict_not_hidden_by_retention", library, barcode, action)
            application = clean(row.get("application_status")).upper()
            recommended = canonical_genotype(row.get("recommended_assignment"))
            held = application == "PENDING_APPLICATION" or status == ASSIGNMENT_STATUS_REVIEW
            incumbent, incumbent_donor = retention_incumbent(row)
            if incumbent != prior_endpoint:
                technical = confirmed_doublet_proposal(row, evidence_mode)
                explicit = cell_disposition == "ACCEPT_PROPOSAL" and prior_endpoint == source_proposal and row.get("review_disposition_conflict") != "TRUE"
                if (held and prior_endpoint and source_current and incumbent == source_current and
                        set(donor_components(prior_endpoint)) != set(donor_components(source_current)) and
                        incumbent_donor == canonical_genotype("+".join(sorted(set(donor_components(source_current))))) and
                        _population_gate_reason(row, "incumbent", prior_endpoint) and
                        prior_endpoint != technical and not explicit):
                    population_rollbacks.add(key)
                else:
                    warn("population_rollback_restores_documented_baseline", library, barcode)
            role, checked_donor = ("measured", measured) if direct == "MEASURED" else ("proposal", source_proposal)
            if (status == ASSIGNMENT_STATUS_APPLIED and cell_disposition != "ACCEPT_PROPOSAL"
                    and release_basis != "MEASURED_DIPLOID_DOUBLET"
                    and set(donor_components(final)) != set(donor_components(source_current))
                    and _population_gate_reason(row, role, checked_donor)):
                warn("off_roster_donor_change_requires_exact_population", library, barcode, checked_donor)
            if application == "PENDING_APPLICATION":
                if status != ASSIGNMENT_STATUS_FINE or final != incumbent:
                    warn("pending_application_keeps_current", library, barcode)
                if not recommended or recommended == current:
                    warn("pending_application_has_recommendation", library, barcode)
                if released_donor != incumbent_donor:
                    warn("pending_application_releases_retained_donor", library, barcode)
            if status == ASSIGNMENT_STATUS_APPLIED and application != "APPLIED":
                warn("applied_status_matches_application", library, barcode)
            actual_applied = bool(final and final != (incumbent if held else current))
            if (clean(row.get("change_applied")).lower() in TRUE_VALUES) != actual_applied:
                warn("actual_change_flag_matches_final_identity", library, barcode)
            if actual_applied != (status == ASSIGNMENT_STATUS_APPLIED):
                warn("actual_change_matches_disposition", library, barcode)
            if status == ASSIGNMENT_STATUS_REVIEW and (row.get("review_required") != "TRUE"
                    or not clean(row.get("review_reason")) or row["review_reason"] == "NONE"):
                warn("released_donor_uncertainty_remains_queryable", library, barcode)
            if clean(row.get("downstream_eligibility")) != clean(row.get("downstream_release_status")):
                warn("readable_eligibility_matches_ledger", library, barcode)
            uid = clean(row.get("uid_or_uid_set"))
            if uid and canonical_uid_set([uid]) != uid:
                warn("final_uid_set_is_sorted_and_unique", library, barcode)
            uid_count = numeric_float(row.get("uid_candidate_count"))
            if ((uid and not math.isfinite(uid_count))
                    or (math.isfinite(uid_count) and uid_count != (len(uid.split("|")) if uid else 0))):
                warn("final_uid_count_matches_set", library, barcode)
            metadata_prefix = "current" if final == source_current else "proposed" if final == source_proposal else ""
            local_line = local_metadata[library].get(final, {}) if final in clean(row.get("capture_expected_genotypes")).split("|") else {}
            if clean(row.get("capture_line_uid_candidates")) != clean(local_line.get("uid_candidates")):
                warn("local_uid_candidates_match_capture_roster", library, barcode)
            ploidy = released_biological_ploidy(row, final, expected_state, row.get("downstream_release_status"))
            if row.get("reconciled_biological_ploidy") != ploidy:
                warn("released_ploidy_follows_supported_final_endpoint", library, barcode)
            donor_only = release_masks_single_uid(row)
            if expected_state != "SINGLE_CELL" or donor_only:
                masked_status = ("HISTORICAL_DONOR_RULED_OUT" if row.get("downstream_release_status") == RULED_OUT_DONOR_RELEASE
                                 else "TECHNICAL_MULTIPLET_NO_SINGLE_UID" if expected_state == "TECHNICAL_MULTIPLET"
                                 else "UNRESOLVED_BIOLOGICAL_PLOIDY" if donor_only and expected_state == "SINGLE_CELL"
                                 else "UNRESOLVED_CELLULAR_ORIGIN")
                if uid or uid_count != 0 or row.get("uid_resolution_status") != masked_status:
                    warn("physical_occupancy_blocks_single_uid", library, barcode)
            elif metadata_prefix and clean(row.get(metadata_prefix + "_uid_resolution_status")):
                expected_uid = clean(row.get(metadata_prefix + "_uid")) or clean(row.get(metadata_prefix + "_uid_candidates"))
                if uid != expected_uid or clean(row.get("uid_resolution_status")) != clean(
                        row.get(metadata_prefix + "_uid_resolution_status")):
                    warn("uid_metadata_follows_actual_final_identity", library, barcode)
            elif metadata_prefix == "" and expected_state == "SINGLE_CELL" and not donor_only:
                roster_meta = local_metadata[library].get(final, {})
                local_uid = clean(roster_meta.get("reconciled_uid")) or clean(roster_meta.get("uid_candidates"))
                if uid and uid != local_uid:
                    warn("new_copy_state_uid_matches_exact_local_genotype", library, barcode)
            if canonical_genotype(row.get("original_assignment")) != canonical_genotype(
                    row.get("demux_original_assignment")):
                warn("readable_original_matches_ledger", library, barcode)
            expected_disposition = {
                ASSIGNMENT_STATUS_FINE: "retained", ASSIGNMENT_STATUS_APPLIED: "corrected",
                ASSIGNMENT_STATUS_REVIEW: "unresolved",
            }.get(status, "invalid")
            if enum_value(row.get("identity_disposition")).lower() not in {
                    expected_disposition, "identity " + expected_disposition}:
                warn("readable_identity_disposition_matches_ledger", library, barcode)
            if not enum_value(row.get("assessment_status")) or not clean(row.get("assessment_reason")):
                warn("every_cell_has_assessment_outcome", library, barcode)
            if enum_value(row.get("assessment_status")) not in {"AVAILABLE", "PARTIAL", "UNAVAILABLE"}:
                warn("assessment_status_allowed", library, barcode)
            finite_axes = [numeric_float(row.get(field)) for field in (
                "rna_candidate_axis", "atac_candidate_axis", "joint_candidate_axis")]
            for field, value in zip(("rna_candidate_axis", "atac_candidate_axis",
                                     "joint_candidate_axis"), finite_axes):
                if (enum_value(row.get(field)).upper() not in {"", "NA", "."}
                        and not math.isfinite(value)):
                    warn("axis_numeric_or_explicitly_unavailable", library, barcode, field)
            ambient_axis = numeric_float(row.get("joint_ambient_candidate_axis"))
            if (enum_value(row.get("joint_ambient_candidate_axis")).upper() not in {"", "NA", "."}
                    and not math.isfinite(ambient_axis)):
                warn("axis_numeric_or_explicitly_unavailable", library, barcode, "joint_ambient_candidate_axis")
            all_axes = [*finite_axes, ambient_axis, *[
                numeric_float(row.get(assay + "_ambient_candidate_axis")) for assay in ("rna", "atac")]]
            has_axis = any(math.isfinite(value) for value in all_axes)
            competitor = canonical_genotype(row.get("strongest_competitor"))
            if has_axis and (not competitor or competitor == final):
                warn("axis_requires_distinct_explicit_competitor", library, barcode)
            assessed_final = canonical_genotype(row.get("assessment_final_assignment"))
            if (assessed_final and assessed_final != final) or (has_axis and assessed_final != final):
                warn("assessment_final_endpoint_matches_ledger", library, barcode)
            has_reference_axis = any(math.isfinite(value) for value in finite_axes[:2])
            if (enum_value(row.get("assessment_status")) in {"AVAILABLE", "PARTIAL"}) != has_reference_axis:
                warn("assessment_status_matches_available_axes", library, barcode)
            if has_reference_axis and row.get("assessment_expectation_model") != "HARD_GT_REFERENCE":
                warn("reference_axis_has_declared_expectation_model", library, barcode)
            for ambient in (False, True):
                for assay in ("rna", "atac"):
                    for error in assay_projection_errors(row, assay, ambient):
                        warn(assay + ("_ambient" if ambient else "") + "_axis_" + error,
                             library, barcode)
                for error in joint_projection_errors(row, ambient):
                    warn("joint_ambient_axis_" + error if ambient else "joint_axis_" + error,
                         library, barcode)

            preliminary = canonical_genotype(
                row.get("preliminary_reconciled_assignment", ""))
            preliminary_applied = clean(
                row.get("preliminary_action_applied", "")).lower() in TRUE_VALUES
            if (preliminary_applied and source_proposal
                    and preliminary != source_proposal):
                warn(
                    "preliminary_selected_proposal_consistent", library,
                    barcode,
                    f"preliminary={preliminary} nomination={source_proposal}")
            homotet_call = (len(donor_components(final)) == 2 and len(set(donor_components(final))) == 1
                            and row.get("nn_supported_ploidy") == "TETRAPLOID"
                            and row.get("capture_ploidy_context") == "TETRAPLOID_POSSIBLE"
                            and final in clean(row.get("capture_expected_genotypes")).split("|"))
            local_diploid = ((row.get("biological_ploidy_basis") == DIPLOID_SOURCE_BASIS
                              or row.get("biological_ploidy_basis") in DIRECT_DIPLOID_ORIGIN_BASES)
                             and row.get("reconciled_biological_ploidy") == "DIPLOID")
            if direct == "PROPOSAL" and release_basis == "SUPPORTED_ENDPOINT":
                # These native summary flags describe the earlier comparison.
                # The saved, matched direct measurements are decisive for this endpoint.
                blockers = [reason for reason in blockers if reason not in {
                    "NO_STRONG_PROPOSAL_SUPPORT", "AMBIENT_DIRECTION_CONFLICT"}
                    and not reason.startswith("OPPOSING_OR_FAILED_ASSAY=")]
            if direct == "MEASURED" and release_basis == "SUPPORTED_ENDPOINT" and not cell_disposition:
                # The original pair's blockers cannot validate the third donor.
                # Verify its own biological/source record below against the saved assays.
                blockers = []
            if (homotet_call or local_diploid) and set(donor_components(current)) == set(donor_components(final)):
                # This is a copy-state decision about the retained donor. An
                # unrelated challenger need not win its nuclear comparison.
                blockers = []
            if (status == ASSIGNMENT_STATUS_APPLIED and release_basis != "MEASURED_DIPLOID_DOUBLET"
                    and cell_disposition != "ACCEPT_PROPOSAL" and blockers):
                warn(
                    "applied_has_required_evidence", library, barcode,
                    ";".join(blockers))
            if status not in ASSIGNMENT_STATUSES:
                warn("three_state_allowed_status", library, barcode, status)
            if current != source_current:
                warn("primary_current_matches_source", library, barcode,
                     f"primary={current} source={source_current}")
            expected_proposal = source_proposal if real_change_proposal else ""
            if status == ASSIGNMENT_STATUS_APPLIED and (homotet_call or local_diploid or
                    (direct in {"PROPOSAL", "MEASURED"} and release_basis == "SUPPORTED_ENDPOINT") or release_basis == "MEASURED_DIPLOID_DOUBLET"):
                expected_proposal = final
            elif row.get("application_status") == "PENDING_APPLICATION" and direct == "MEASURED" and not cell_disposition:
                expected_proposal = canonical_genotype(row.get("measured_endpoint_genotype"))
            if proposal != expected_proposal:
                warn("primary_proposal_matches_source", library, barcode,
                     f"primary={proposal or 'NA'} expected={expected_proposal or 'NA'} "
                     f"nomination={source_proposal or 'NA'} action={action or 'NA'}")
            if not final and not (
                    status == ASSIGNMENT_STATUS_REVIEW
                    and clean(row.get("downstream_release_status")).upper()
                    == "EXCLUDED_NO_PRODUCTION_ASSIGNMENT"):
                warn("three_state_final_assignment_present_or_explicitly_unavailable", library, barcode)
            if status == ASSIGNMENT_STATUS_FINE and final != (incumbent if held else current):
                warn("fine_no_change_keeps_current", library, barcode,
                     f"current={current} final={final}")
            if status == ASSIGNMENT_STATUS_APPLIED and (
                    not proposal or proposal == current or final != proposal):
                warn("change_applied_uses_distinct_proposal", library, barcode,
                     f"current={current} proposal={proposal} final={final}")
            if status == ASSIGNMENT_STATUS_REVIEW and final != incumbent:
                warn("review_keeps_production_incumbent", library, barcode,
                     f"incumbent={incumbent} final={final}")
            expected_change = (
                f"{current} -> {final}"
                if status == ASSIGNMENT_STATUS_APPLIED else "NONE")
            if enum_value(row.get("assignment_change")) != expected_change:
                warn("assignment_change_exact", library, barcode,
                     f"observed={row.get('assignment_change')} expected={expected_change}")

            expected = derive_three_state_assignment(row, evidence_mode)
            for field in (*THREE_STATE_ASSIGNMENT_FIELDS, "population_gate_reason", "donor_identity_recommendation",
                          "donor_identity_resolution_status", "released_donor_identity", "production_assignment",
                          "downstream_release_status", "downstream_exclusion_reason", "review_required", "donor_release_basis",
                          "historical_ruled_out_donor", "biological_ploidy_basis"):
                if str(row.get(field, "")).strip() != expected[field]:
                    warn("three_state_derivation", library, barcode,
                         f"{field}: observed={row.get(field)} expected={expected[field]}")
            if expected["review_required"] == "TRUE":
                expected_review_rows[key] = tuple(row.get(name) for name in
                    ("comparison_current_assignment", "nominated_proposal", "review_evidence_sha256", "review_reasons",
                     "donor_challenger_status", "direct_comparison_status", "historical_ruled_out_donor"))
                if not re.fullmatch(r"[0-9a-f]{64}", clean(row.get("review_evidence_sha256"))):
                    warn("review_evidence_binding_present", library, barcode)
            safe_expected = derive_downstream_safe_assignment(row)
            for field, value in safe_expected.items():
                if str(row.get(field, "")).strip() != value:
                    warn("deprecated_alias_derivation", library, barcode,
                         f"{field}: observed={row.get(field)} expected={value}")

            primary_by_key[key] = tuple(
                str(row.get(field, "")).strip()
                for field in comparison_fields)
            safe_alias_by_key[key] = tuple(
                str(row.get(field, "")).strip()
                for field in (
                    "production_assignment", "downstream_release_status",
                    *DOWNSTREAM_SAFE_ASSIGNMENT_FIELDS,
                    "downstream_exclusion_reason", "historical_ruled_out_donor", "review_required"))
            expected_by_library[library][barcode] = final
            if clean(row.get("downstream_release_status")).upper() == "READY":
                eligible_by_library[library][barcode] = released_donor
                if expected_state == "SINGLE_CELL" and release_basis == "SUPPORTED_ENDPOINT":
                    confirmed_single_by_library[library][barcode] = released_donor
                if library in eligible_metadata_libraries:
                    eligible_metadata_expected[library][barcode] = (
                        ledger_payload_digest(row, metadata_compare_fields),
                        format_value(row.get("uid_or_uid_set", "NA")),
                        expected_state)
            status_counts[library][status] += 1
            status_counts["ALL"][status] += 1
            if status == ASSIGNMENT_STATUS_APPLIED:
                applied_transition_counts[(library, current, final)] += 1
                applied_transition_counts[("ALL", current, final)] += 1
            elif status == ASSIGNMENT_STATUS_REVIEW:
                review_transition_counts[(library, current, proposal)] += 1
                review_transition_counts[("ALL", current, proposal)] += 1
        if native_replay:
            warn("replay_endpoint_evidence_exact_keys", detail=f"{len(native_replay)} unused evidence rows")
        from identity_measured_endpoint import measure_endpoints
        for lib, cases in measured_cases.items():
            observed = measure_endpoints(root / "decisions", lib, cases, reuse=False)
            for row in cases:
                expected = observed.get(row["barcode"], {})
                for field in MEASURED_ENDPOINT_FIELDS:
                    if clean(row.get(field)) != clean(expected.get(field)):
                        warn("measured_endpoint_matches_source", lib, row["barcode"], field)
        for (lib, genotype, claimed), barcode in population_claims.items():
            count = population_counts[lib, genotype]
            if claimed != str(count):
                warn("exact_population_count_matches_evidence", lib, barcode,
                     f"{genotype or 'NA'}: recorded={claimed} measured={count}")
    except Exception as exc:
        warn("three_state_ledger_readable", detail=str(exc))
    summarize(
        "three_state_ledger_contract", before,
        f"rows={len(seen)} real_change_questions={real_change_questions} "
        f"resolved_to_current={resolved_real_change_questions} "
        f"unknown_actions={unknown_action_questions} "
        "statuses=" + ";".join(
            f"{status}:{status_counts['ALL'][status]}"
            for status in ASSIGNMENT_STATUSES))

    before = len(warnings)
    if seen != evidence_by_key.keys():
        warn("all_decision_rows_have_final_release", detail=(
            f"missing={len(evidence_by_key.keys() - seen)} extra={len(seen - evidence_by_key.keys())}"))
    if authenticated_decision_keys:
        expected_keys = evidence_by_key.keys()
    if expected_keys is not None:
        expected_selected = (expected_keys if authenticated_decision_keys else
                             {key for key in expected_keys if key[0] in selected})
        if seen != expected_selected:
            warn("three_state_all_input_barcodes_once", detail=(
                f"expected={len(expected_selected)} observed={len(seen)}"))
    summarize("three_state_all_input_barcodes_once", before)

    before = len(warnings)
    compact_seen = set()
    recorded_prior = {}
    prior_warnings = {}
    compact_path = aggregate / "identity_assignments.tsv.gz"
    try:
        for row in iter_tsv(str(compact_path)):
            key = (clean(row.get("library")), clean(row.get("barcode")))
            if key[0] not in selected:
                continue
            if key in compact_seen or key not in primary_by_key:
                warn("compact_assignment_unique_and_complete", key[0], key[1])
                continue
            compact_seen.add(key)
            if replay_parent:
                previous = {name: row.get("predecessor_" + name) for name in PREDECESSOR_COMPACT_FIELDS}
                previous.update({RETENTION_FIELDS[0]: row.get("incumbent_population_genotype"),
                                 RETENTION_FIELDS[1]: row.get(RETENTION_FIELDS[1])})
                fields = (*PREDECESSOR_COMPACT_FIELDS, RETENTION_FIELDS[0]) if key in population_rollbacks else (
                    *PREDECESSOR_COMPACT_FIELDS, *RETENTION_FIELDS)
                recorded_prior[key] = ledger_payload_digest(previous, fields)
                if (previous["downstream_release_status"] == "HELD_FOR_REVIEW"
                        or previous["assignment_status"] == ASSIGNMENT_STATUS_REVIEW):
                    prior_warnings[key] = (row["predecessor_nominated_proposal"], row["predecessor_review_reasons"])
            observed = tuple(
                str(row.get(field, "")).strip()
                for field in comparison_fields)
            if observed != primary_by_key[key]:
                warn("compact_assignment_matches_ledger", key[0], key[1])
        if compact_seen != set(primary_by_key):
            warn("compact_assignment_unique_and_complete", detail=(
                f"ledger={len(primary_by_key)} compact={len(compact_seen)}"))
    except Exception as exc:
        warn("compact_assignment_readable", detail=str(exc))
    summarize("compact_assignment_matches_ledger", before)

    before = len(warnings)
    receipt_path = aggregate / RECEIPT
    snapshot_count = None
    if receipt_path.is_file():
        try:
            snapshot_count = validate_prior_hold_snapshot(aggregate, json.loads(receipt_path.read_bytes()), seen,
                                                          recorded_prior, prior_warnings, libraries=selected,
                                                          population_rollbacks=population_rollbacks)
        except (OSError, ValueError, TypeError, KeyError) as exc:
            warn("prior_donor_hold_evidence_preserved", detail=str(exc))
    summarize("prior_donor_hold_evidence_preserved", before, snapshot_count or "No prior hold snapshot applicable")
    before = len(warnings)
    try:
        observed_summary = Counter()
        for row in read_tsv(str(
                aggregate / "identity_assignment_status_summary.tsv")):
            library = clean(row.get("library"))
            status = clean(row.get("assignment_status")).upper()
            observed_summary[(library, status)] = numeric_int(row.get("n_cells"))
        for library in sorted(selected):
            for status in ASSIGNMENT_STATUSES:
                if observed_summary[(library, status)] != status_counts[library][status]:
                    warn("three_state_summary_counts", library, detail=(
                        f"{status}: observed={observed_summary[(library, status)]} "
                        f"expected={status_counts[library][status]}"))
    except Exception as exc:
        warn("three_state_summary_readable", detail=str(exc))
    summarize("three_state_summary_counts", before)

    before = len(warnings)
    try:
        observed = Counter()
        for row in read_tsv(str(aggregate / "identity_applied_changes.tsv")):
            if clean(row.get("library")) not in selected:
                continue
            observed[(
                clean(row.get("library")),
                canonical_genotype(row.get("current_assignment", "")),
                canonical_genotype(row.get("final_assignment", "")),
            )] += numeric_int(row.get("n_cells"))
        expected_transitions = Counter({key: value for key, value in applied_transition_counts.items() if key[0] in selected})
        if observed != expected_transitions:
            warn("applied_transition_summary_exact", detail=(
                f"expected_groups={len(applied_transition_counts)} "
                f"observed_groups={len(observed)}"))
    except Exception as exc:
        warn("applied_transition_summary_readable", detail=str(exc))
    summarize("applied_transition_summary_exact", before)

    before = len(warnings)
    try:
        observed = Counter()
        for row in read_tsv(str(
                aggregate / "identity_review_transition_summary.tsv")):
            if clean(row.get("library")) not in selected:
                continue
            observed[(
                clean(row.get("library")),
                canonical_genotype(row.get("current_assignment", "")),
                canonical_genotype(row.get("proposed_assignment", "")),
            )] += numeric_int(row.get("n_cells"))
        expected_transitions = Counter({key: value for key, value in review_transition_counts.items() if key[0] in selected})
        if observed != expected_transitions:
            warn("review_transition_summary_exact", detail=(
                f"expected_groups={len(review_transition_counts)} "
                f"observed_groups={len(observed)}"))
    except Exception as exc:
        warn("review_transition_summary_readable", detail=str(exc))
    summarize("review_transition_summary_exact", before)

    before = len(warnings)
    try:
        observed = {}
        alias_fields = (
            "production_assignment", "downstream_release_status",
            *DOWNSTREAM_SAFE_ASSIGNMENT_FIELDS,
            "downstream_exclusion_reason", "historical_ruled_out_donor", "review_required")
        for row in iter_tsv(str(
                aggregate /
                "identity_reconciliation_downstream_safe_cells.tsv.gz")):
            key = (clean(row.get("library")), clean(row.get("barcode")))
            if key[0] not in selected:
                continue
            if key in observed:
                warn("downstream_alias_unique", key[0], key[1])
            observed[key] = tuple(
                str(row.get(field, "")).strip() for field in alias_fields)
        if observed != safe_alias_by_key:
            warn("downstream_alias_matches_ledger", detail=(
                f"expected={len(safe_alias_by_key)} observed={len(observed)}"))
    except Exception as exc:
        warn("downstream_alias_readable", detail=str(exc))
    summarize("downstream_alias_matches_ledger", before)

    before = len(warnings)
    for library in sorted(selected):
        path = root / "final_assignments" / f"{library}.reconciled.assignments"
        try:
            observed = read_exported_assignments(path)
            expected = expected_by_library[library]
            if observed != expected:
                warn("final_assignment_matches_three_state", library, detail=(
                    f"expected={len(expected)} observed={len(observed)}"))
        except Exception as exc:
            warn("final_assignment_matches_three_state", library, detail=str(exc))
    summarize("final_assignment_matches_three_state", before)
    before = len(warnings)
    exports = (("downstream_eligible", eligible_by_library),
               ("confirmed_single_cell", confirmed_single_by_library))
    for library in sorted(selected):
        for product, per_library in exports:
            path = root / "final_assignments" / f"{library}.{product}.assignments"
            try:
                observed = read_exported_assignments(path, check_type=True)
                if observed != per_library[library]:
                    warn("released_assignments_match_eligibility", library,
                         detail=f"{product}: expected={len(per_library[library])} observed={len(observed)}")
            except Exception as exc:
                warn("released_assignments_match_eligibility", library, detail=str(exc))
    summarize("released_assignments_match_eligibility", before)
    before = len(warnings)
    release_tasks = ((root, lib, ledger_fields, metadata_compare_fields,
                      [(product, by_library[lib]) for product, by_library in exports],
                      eligible_metadata_expected[lib]) for lib in sorted(eligible_metadata_libraries))
    if workers > 1 and len(eligible_metadata_libraries) > 1:
        with ProcessPoolExecutor(max_workers=min(workers, len(eligible_metadata_libraries))) as pool:
            for problems in pool.map(_check_released_metadata, release_tasks):
                warnings.extend(problems)
    else:
        for task in release_tasks:
            warnings.extend(_check_released_metadata(task))
    summarize("released_metadata_matches_final_ledger", before)



    before = len(warnings)
    try:
        for name in ("identity_review_needed.tsv.gz", "identity_reconciliation_review_queue.tsv.gz"):
            observed = {}
            for row in iter_tsv(str(aggregate / name)):
                key = (clean(row.get("library")), clean(row.get("barcode")))
                if key[0] not in selected:
                    continue
                if key in observed:
                    warn("review_file_unique", *key, detail=name)
                observed[key] = tuple(row.get(field) for field in
                    ("comparison_current_assignment", "nominated_proposal", "review_evidence_sha256", "review_reasons",
                     "donor_challenger_status", "direct_comparison_status", "historical_ruled_out_donor"))
            if observed != expected_review_rows:
                warn("review_file_exact", detail=f"{name}: expected={len(expected_review_rows)} observed={len(observed)}")
        by_library = Counter(lib for lib, _ in expected_review_rows)
        for row in iter_tsv(str(aggregate / "identity_reconciliation_run_summary.tsv")):
            lib = clean(row.get("library"))
            if lib in selected and numeric_int(row.get("review_required_cells")) != by_library[lib]:
                warn("review_queue_summary_exact", lib)
    except Exception as exc:
        warn("review_file_readable", detail=str(exc))
    summarize("review_file_exact", before)

    before = len(warnings)
    for name in (
            "identity_reconciliation_joint_supported_held_transitions.png",
            "identity_assignment_status.png",
            "identity_line_changes.png"):
        path = figures / name
        if not path.is_file() or path.stat().st_size == 0:
            warn("reconciliation_figure_present", detail=str(path))
    summarize("reconciliation_figures_present", before,
              f"figure_root={figures}")

    contract_failures = [item for item in warnings
                         if item["check"] != "reconciliation_figure_present"]
    if warnings:
        print(
            f"Final identity validation: {len(contract_failures)} contract failure(s), "
            f"{len(warnings) - len(contract_failures)} optional figure warning(s).",
            file=sys.stderr)
        for item in warnings[:20]:
            level = "WARNING" if item["check"] == "reconciliation_figure_present" else "FAIL"
            print(
                level + ": " + " ".join(filter(None, (
                    item["check"], item["library"], item["barcode"],
                    item["detail"]))), file=sys.stderr)
    return contract_failures, summaries


class ValidationChecks:
    def __init__(self):
        self.failures = []
        self.summaries = []

    def fail(self, check, lib="", bc="", detail=""):
        self.failures.append({"check": check, "library": lib, "barcode": bc, "detail": detail})

    def finish(self, check, before, detail=""):
        n = len(self.failures) - before
        self.summaries.append({"check": check, "status": "PASS" if n == 0 else "FAIL", "n_failures": n, "detail": detail})


def input_stamps(paths):
    """Identify the files actually checked, including missing optional evidence."""
    from evidence_files import persistent_stamp
    stamps = []
    for path in paths:
        path = Path(path)
        try:
            stamp = persistent_stamp(path)
        except (NotADirectoryError, FileNotFoundError):
            stamp = None
        stamps.append([str(path.absolute()), stamp])
    return stamps


def capture_inputs(n, args):
    lib = f"lib{n}"
    paths = [
        Path(args.demux_root) / f"Tet_2025_Multiome-RNA_{n}" / "demux_nomito" / f"{lib}_demuxed.assignments",
        Path(args.decisions_root) / f"{lib}.reconciled_cells.tsv.gz",
        Path(args.decisions_root) / f"{lib}.reconciled_single_cell.assignments",
        Path(args.candidate_root) / f"{lib}.identity_candidates.tsv.gz",
        Path(args.candidate_root) / f"{lib}.technical_multiplet_candidates.tsv.gz",
        Path(args.mt_root) / f"{lib}.mt_identity_scores.tsv.gz",
    ]
    if args.doublet_context_root:
        paths.extend(Path(args.doublet_context_root) / f"{lib}.{name}" for name in (
            "doublet_dragon_summary.tsv", "doublet_dragon_input.assignments"))
    return paths


def digest_json(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def checked_capture(n, *, args, common_fingerprint, **context):
    """Reuse only a completed, passing set of checks on identical capture inputs."""
    paths = capture_inputs(n, args)
    before = input_stamps(paths)
    fingerprint = digest_json((common_fingerprint, before))
    receipt = Path(args.output_root) / ".validated_captures" / f"lib{n}.json"
    try:
        record = json.loads(receipt.read_text())
        data = record["result"]
        if (data["inputs"] == fingerprint and record["sha256"] == digest_json(data)
                and input_stamps(paths) == before):
            print(f"VALIDATE lib{n} reusing {len(data['checks'])} verified capture checks", flush=True)
            return data["cells"], [], data["checks"]
    except (OSError, KeyError, ValueError, TypeError):
        pass

    count, failures, summaries = validate_capture(n, args=args, **context)
    if input_stamps(paths) != before:
        raise RuntimeError(f"lib{n} validation inputs changed during validation")
    if not failures:
        data = {"inputs": fingerprint, "cells": count, "checks": summaries}
        receipt.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(mode="w", dir=receipt.parent, delete=False) as handle:
            temp = Path(handle.name)
            try:
                json.dump({"result": data, "sha256": digest_json(data)}, handle)
                handle.flush()
                os.replace(temp, receipt)
            finally:
                temp.unlink(missing_ok=True)
    return count, failures, summaries


def validate_capture(n, *, args, metadata, global_line_rows, global_lines, global_donors,
                     members, expected_context, manifest, population_rule):
    started = monotonic()
    explicit_expected_singlets, expected_donor_components, expected_composites = expected_context
    checks = ValidationChecks()
    failures, summaries = checks.failures, checks.summaries
    fail, finish = checks.fail, checks.finish
    lib = f"lib{n}"; prefix = os.path.join(args.demux_root, f"Tet_2025_Multiome-RNA_{n}", "demux_nomito", f"{lib}_demuxed")
    original = read_assignments(prefix + ".assignments")
    lib_rows = read_tsv(os.path.join(args.decisions_root, f"{lib}.reconciled_cells.tsv.gz"))
    lib_map = {clean(r.get("barcode")): r for r in lib_rows}

    b = len(failures)
    if len(lib_rows) != len(lib_map) or "" in lib_map or any(row.get("library") != lib for row in lib_rows):
        fail("all_input_barcodes_once", lib, detail="blank, duplicate, or wrong-library decision key")
    if set(original) != set(lib_map):
        for bc in sorted(set(original) ^ set(lib_map))[:100]: fail("all_input_barcodes_once", lib, bc, "barcode set mismatch")
    finish("all_input_barcodes_once", b, lib)

    b = len(failures)
    for bc, orig in original.items():
        row = lib_map.get(bc)
        if row and canonical_genotype(row.get("original_demux_assignment", "")) != canonical_genotype(orig["assignment"]):
            fail("original_assignments_preserved", lib, bc, f"source={orig['assignment']} result={row.get('original_demux_assignment')}")
    finish("original_assignments_preserved", b, lib)

    b = len(failures)
    applied = {(clean(row.get("barcode")), canonical_genotype(row.get("reconciled_donor_genotype", "")))
               for row in lib_rows if clean(row.get("reassignment_applied")).upper() == "TRUE"
               and clean(row.get("final_action")) == "REASSIGN_GENOTYPE"}
    verified_candidates = set()
    candidate_path = os.path.join(args.candidate_root, f"{lib}.identity_candidates.tsv.gz")
    b_universe = len(failures)
    for barcode, donor, source, admissibility in projected_rows(
            candidate_path, ("barcode", "donor_genotype", "current_donor_genotype", "biological_admissibility")):
        g = canonical_genotype(donor)
        key = (clean(barcode), g)
        if key in applied:
            verified_candidates.add(key)
        current = canonical_genotype(source)
        if not g or g == current:
            continue
        comps = donor_components(g)
        admiss = clean(admissibility)
        if len(comps) == 1:
            if comps[0] not in global_donors:
                fail("candidate_global_biological_universe", lib, key[0], f"unknown donor {g}")
            if admiss != "SINGLET_IDENTITY_CANDIDATE":
                fail("candidate_admissibility", lib, key[0], f"{g}: {admiss}")
        elif len(comps) == 2:
            if g not in global_lines:
                fail("candidate_global_biological_universe", lib, key[0], f"unmade line {g}")
            if admiss != "BIOLOGICAL_SINGLE_CELL_ALLOWED":
                fail("candidate_admissibility", lib, key[0], f"{g}: {admiss}")
        else:
            fail("candidate_global_biological_universe", lib, key[0], f"non-single-cell candidate {g}")
    finish("candidate_global_biological_universe", b_universe, lib)

    b = len(failures)
    tech_path = os.path.join(args.candidate_root, f"{lib}.technical_multiplet_candidates.tsv.gz")
    tech_rows = iter_tsv(tech_path) if os.path.isfile(tech_path) else ()
    for tr in tech_rows:
        comp = canonical_genotype(tr.get("donor_composition", ""))
        comps = donor_components(comp)
        tclass = clean(tr.get("technical_class"))
        if not comps or any(x not in global_donors for x in comps):
            fail("technical_multiplet_known_donors", lib, clean(tr.get("barcode")), comp)
        if tclass == "UNMADE_DONOR_PAIR":
            if len(comps) != 2 or comp in global_lines:
                fail("technical_multiplet_unmade_pair", lib, clean(tr.get("barcode")), comp)
        if tclass == "KNOWN_TETRAPLOID_PLUS_EXTRA_DONOR":
            current = canonical_genotype(tr.get("current_donor_genotype", ""))
            extra = clean(tr.get("additional_donor"))
            if current not in global_lines or len(donor_components(current)) != 2 or extra not in global_donors or extra in donor_components(current):
                fail("technical_multiplet_tetraploid_plus_donor", lib, clean(tr.get("barcode")), f"current={current} extra={extra}")
    finish("technical_multiplet_candidate_invariants", b, lib)

    b = len(failures)
    for row in lib_rows:
        applied = clean(row.get("reassignment_applied")).upper() == "TRUE"
        working = canonical_genotype(row.get("current_refined_assignment", "")) or canonical_genotype(row.get("original_demux_assignment", ""))
        if applied and canonical_genotype(row.get("reconciled_donor_genotype", "")) == working:
            fail("applied_change_changes_state", lib, clean(row.get("barcode")), "applied flag without genotype/ploidy change")
        if applied and clean(row.get("final_action")) == "REASSIGN_GENOTYPE":
            key = (clean(row.get("barcode")), canonical_genotype(row.get("reconciled_donor_genotype", "")))
            if key not in verified_candidates: fail("changed_genotype_has_candidate", lib, key[0], key[1])
            if clean(row.get("decision_confidence")) != "DECISIVE": fail("only_decisive_autoapplied", lib, key[0], clean(row.get("decision_confidence")))
            proposed_for_threshold = canonical_genotype(row.get("proposed_donor_genotype", ""))
            proposed_components = donor_components(proposed_for_threshold)
            if len(proposed_components) == 1:
                unexpected_here = clean(row.get("singlet_library_relationship")) == "UNEXPECTED_SINGLET"
            else:
                unexpected_here = clean(row.get("proposed_library_expected_status")) != "EXPECTED"
            if unexpected_here:
                line_mass = int(float(clean(row.get("alternative_line_event_mass")) or 0))
                min_autoapply = int(DEFAULT_IDENTITY_POLICY.get("unexpected_line_autoapply_min_cells", 100))
                if line_mass < min_autoapply:
                    fail("applied_unexpected_line_autoapply_mass_threshold", lib, key[0], f"{key[1]} mass={line_mass} < {min_autoapply}")

        current = canonical_genotype(row.get("current_refined_assignment", "")) or canonical_genotype(row.get("original_demux_assignment", ""))
        reconciled = canonical_genotype(row.get("reconciled_donor_genotype", ""))
        if not applied and reconciled != current:
            fail("nonapplied_preserves_current_state", lib, clean(row.get("barcode")), f"current={current} reconciled={reconciled}")

        proposed = canonical_genotype(row.get("proposed_donor_genotype", ""))
        if proposed and proposed != current and clean(row.get("proposed_droplet_state")) == "SINGLE_CELL":
            comps = donor_components(proposed)
            if len(comps) == 1 and comps[0] not in global_donors:
                fail("proposed_state_global_biological_universe", lib, clean(row.get("barcode")), f"unknown donor {proposed}")
            elif len(comps) == 2 and proposed not in global_lines:
                fail("proposed_state_global_biological_universe", lib, clean(row.get("barcode")), f"unmade line {proposed}")
            elif len(comps) not in {1, 2}:
                fail("proposed_state_global_biological_universe", lib, clean(row.get("barcode")), f"invalid biological single-cell state {proposed}")
    finish("applied_change_invariants", b, lib)

    b = len(failures)
    for row in lib_rows:
        bc = clean(row.get("barcode"))
        proposed = canonical_genotype(row.get("proposed_donor_genotype", ""))
        expected_relationship, expected_context = expected_singlet_relationship(
            lib, proposed, explicit_expected_singlets, expected_donor_components,
            expected_composites, global_donors,
        )
        observed_relationship = clean(row.get("singlet_library_relationship"))
        if observed_relationship != expected_relationship:
            fail(
                "singlet_library_relationship",
                lib, bc,
                f"{proposed}: observed={observed_relationship} expected={expected_relationship}",
            )
        observed_context = semicolon_set(row.get("expected_composite_context", ""))
        if expected_relationship == "EXPECTED_COMPOSITE_COMPONENT_SINGLET":
            if not expected_context:
                fail("component_singlet_has_expected_composite_context", lib, bc, proposed)
            if observed_context != expected_context:
                fail(
                    "component_singlet_expected_composite_context",
                    lib, bc,
                    f"observed={sorted(observed_context)} expected={sorted(expected_context)}",
                )
            if clean(row.get("library_exchange_evidence_eligible")).upper() == "TRUE":
                fail("component_singlet_excluded_from_exchange_evidence", lib, bc, proposed)
        elif observed_context:
            fail("noncomponent_singlet_has_no_composite_context", lib, bc, f"{proposed}: {sorted(observed_context)}")
        if expected_relationship == "EXPECTED_SINGLET" and observed_relationship == "UNEXPECTED_SINGLET":
            fail("explicit_expected_singlet_not_unexpected", lib, bc, proposed)
    finish("component_singlet_classification_invariants", b, lib)

    # Independently reconstruct the library-local diploid donor population
    # used by the reconciler's occupancy guard: expected singlet lines,
    # robust singlet events, and robust residual component-singlet populations.
    # This protects
    # against a future regression that labels a repeated A+B donor signal as
    # an intact biological line when D[A]+D[B] remains an equally plausible
    # technical-doublet explanation.
    b = len(failures)
    min_event_cells = int(DEFAULT_IDENTITY_POLICY.get("event_min_cells", 10))
    local_diploid_donors = set()
    if population_rule is None:  # Compatibility with previously published generations.
        local_diploid_donors = {
            donor_components(g)[0]
            for g in metadata.get(lib, {})
            if len(donor_components(g)) == 1
        }
        current_component_counts = Counter()
        for row in lib_rows:
            current = canonical_genotype(row.get("current_refined_assignment", "")) or canonical_genotype(row.get("original_demux_assignment", ""))
            current_ploidy = clean(row.get("current_ploidy")).upper()
            if clean(row.get("explicit_multiplet_evidence")).upper() == "TRUE" or current_ploidy in {"T", "TET", "TETRAPLOID", "HOMOTYPIC"}:
                continue
            relationship, _ = expected_singlet_relationship(
                lib, current, explicit_expected_singlets, expected_donor_components,
                expected_composites, global_donors,
            )
            if relationship == "EXPECTED_COMPOSITE_COMPONENT_SINGLET":
                current_component_counts[current] += 1
        for donor, count in current_component_counts.items():
            if count >= min_event_cells:
                local_diploid_donors.add(donor)
        for row in lib_rows:
            proposed = canonical_genotype(row.get("proposed_donor_genotype", ""))
            comps = donor_components(proposed)
            line_mass = int(float(clean(row.get("alternative_line_event_mass")) or 0))
            if len(comps) == 1 and line_mass >= min_event_cells:
                local_diploid_donors.add(comps[0])

    observed_populations = None
    empirically_identified_multiplets = set()
    if population_rule == POPULATION_RULE:
        min_other = max(2, int(manifest["event_min_cells"]))
        if min_other != manifest.get("local_diploid_population_min_cells"):
            fail("local_diploid_population_min_cells_manifest", lib, detail=str(min_other))
        observed_populations = CapturePopulations(
            lib_rows, args.evidence_mode, min_other, published_nn_confidence(manifest), metadata.get(lib, {}))
        empirical = EmpiricalOccupancy(lib_rows, observed_populations, global_lines, metadata.get(lib, {}),
                                       args.evidence_mode)

    from identity_reconciliation import CAPTURE_DONOR_RELEASE_SCHEMAS, capture_release_fields, capture_roster
    from identity_reconciliation_common import derive_assay_adjudication, released_physical_state
    new_decisions = manifest.get("final_donor_occupancy_method") in CAPTURE_DONOR_RELEASE_SCHEMAS
    capture_fields = capture_release_fields(capture_roster(lib, original, metadata.get(lib, {})))
    occupancy_veto = not new_decisions or capture_fields["capture_ploidy_context"] == "DIPLOID_ONLY"
    for row in lib_rows:
        bc = clean(row.get("barcode"))
        if new_decisions and any(clean(row.get(k)) != clean(v) for k, v in capture_fields.items()):
            fail("capture_context_matches_physical_roster", lib, bc)
        proposed = canonical_genotype(row.get("proposed_donor_genotype", ""))
        current = canonical_genotype(row.get("current_refined_assignment", "")) or canonical_genotype(row.get("original_demux_assignment", ""))
        comps = donor_components(proposed)
        status = clean(row.get("occupancy_resolution_status"))
        action = clean(row.get("final_action"))
        applied = clean(row.get("reassignment_applied")).upper() == "TRUE"
        expected_here = clean(row.get("proposed_library_expected_status")) == "EXPECTED"
        droplet_flag = clean(row.get("current_droplet_flag"))
        expected_explicit_multiplet = has_explicit_multiplet_evidence(droplet_flag)
        observed_explicit_multiplet = (
            clean(row.get("explicit_multiplet_evidence")).upper() == "TRUE"
        )
        if observed_explicit_multiplet != expected_explicit_multiplet:
            fail(
                "explicit_multiplet_evidence_definition",
                lib,
                bc,
                f"droplet_flag={droplet_flag or 'NA'} explicit={observed_explicit_multiplet}",
            )

        changed_heterotypic = proposed != current and len(comps) == 2 and comps[0] != comps[1]
        changed_unexpected_homotypic = (proposed != current and len(comps) == 2
                                       and comps[0] == comps[1] and not expected_here)
        if observed_populations is not None:
            retained = canonical_genotype(row.get("reconciled_donor_genotype"))
            expected_states = {}
            endpoints = adjudicate_endpoints(observed_populations, empirical, row, global_lines=global_lines,
                                             tetraploid_min=published_nn_confidence(manifest))
            for label, endpoint in (("current", current), ("proposed", proposed)):
                expected_status, expected_counts, expected_state = endpoints[endpoint]
                status_field = "current_occupancy_status" if label == "current" else "occupancy_resolution_status"
                if clean(row.get(status_field)) != expected_status:
                    fail("observed_population_occupancy_status", lib, bc,
                         f"{label} {endpoint}: observed={row.get(status_field)}, expected={expected_status}")
                prefix = "current_" if label == "current" else ""
                for error in empirical_conclusion_errors(row, endpoint, prefix, expected_status, expected_state,
                        expected_explicit_multiplet, documented=endpoint in empirical.documented_pairs and "empirical_mt_pair_evidence" in row,
                        current=current, score=verified_nn_score(row), evidence_mode=args.evidence_mode, tetraploid_min=published_nn_confidence(manifest),
                        source_mt=lambda g: json.loads(clean(row.get("empirical_mt")) or "{}").get(g)):
                    fail("empirical_endpoint_physical_evidence", lib, bc, f"{endpoint}: {error}")
                for name in (*POPULATION_FIELDS, *EMPIRICAL_FIELDS):
                    field = "current_" + name if label == "current" else name
                    if clean(row.get(field)) != str(expected_counts.get(name, "")):
                        fail("observed_diploid_population_count", lib, bc,
                             f"{field}: observed={row.get(field)}, expected={expected_counts.get(name)}")
                if endpoint == retained and expected_status == EMPIRICAL_DOUBLET and expected_state == "TECHNICAL_MULTIPLET":
                    empirically_identified_multiplets.add((bc, retained))
                expected_states[endpoint] = expected_state
                if row.get(label + "_physical_state") != expected_state:
                    fail("endpoint_physical_state", lib, bc, f"{label} {endpoint}: expected={expected_state}")
                if label == "proposed" and endpoint != current and (applied or action in PRIMARY_CHANGE_ACTIONS):
                    donor_only_change = (
                        action == "REASSIGN_GENOTYPE" and row.get("donor_challenger_status") == "PROPOSAL_SUPPORTED"
                        and set(comps) != set(donor_components(current)) and not expected_explicit_multiplet)
                    if occupancy_veto and (expected_state == "TECHNICAL_MULTIPLET"
                            or (not donor_only_change and (expected_status in HELD_STATUSES
                                or expected_state in {"CELLULAR_ORIGIN_UNRESOLVED", "UNKNOWN"}))):
                        check = ("heterotypic_pair_occupancy_blocks_reassignment" if changed_heterotypic
                                 else "unresolved_occupancy_blocks_reclassification")
                        fail(check, lib, bc, f"{proposed}: action={action} applied={applied}")
            retained_state = expected_states.get(retained, "UNKNOWN")
            if action == EMPIRICAL_DOUBLET_ACTION:
                if new_decisions:
                    pair = confirmed_doublet_proposal(row, args.evidence_mode)
                else:
                    # v13 accepted an empirical proposal independent of capture type.
                    from identity_reconciliation_common import measured_doublet_proposal
                    support = derive_assay_adjudication(row, args.evidence_mode)
                    pair = proposed if measured_doublet_proposal(current, proposed, status, expected_states[proposed], support) else ""
                if (pair != proposed or applied or retained != current or endpoints[proposed][0] != EMPIRICAL_DOUBLET
                        or expected_states[proposed] != "TECHNICAL_MULTIPLET"):
                    fail("measured_proposal_doublet_requires_matched_evidence", lib, bc, proposed)
                else:
                    retained_state = "TECHNICAL_MULTIPLET"
                    empirically_identified_multiplets.add((bc, retained))
            if new_decisions:
                measured_pair = confirmed_doublet_proposal(row, args.evidence_mode)
                retained_state = released_physical_state(row, measured_pair or retained, args.evidence_mode)
                if retained_state == "TECHNICAL_MULTIPLET":
                    if not measured_pair or capture_fields["capture_ploidy_context"] != "DIPLOID_ONLY":
                        fail("confirmed_doublet_requires_diploid_only_capture", lib, bc)
                elif retained_state != "SINGLE_CELL":
                    target = derive_assay_adjudication(row, args.evidence_mode)["supported_assignment"]
                    supported = (target == "CURRENT" and retained == current or target == "PROPOSAL" and retained == proposed
                                 or action == "RECLASSIFY_PLOIDY" and applied)
                    projection = dict(row, nn_supported_ploidy=nn_supported_ploidy(row, published_nn_confidence(manifest)),
                                      donor_release_basis="SUPPORTED_ENDPOINT" if supported else "")
                    # Origin inference runs after preliminary decisions and cannot supply evidence backwards in time.
                    projection.pop("diploid_support_basis", None)
                    ploidy = released_biological_ploidy(projection, retained, retained_state, "READY")
                    if row.get("reconciled_biological_ploidy") != ploidy:
                        fail("preliminary_ploidy_uses_local_line_and_measured_nn", lib, bc, f"expected={ploidy}")
            if clean(row.get("reconciled_droplet_state")) != retained_state:
                fail("retained_endpoint_physical_state", lib, bc, f"{retained}: expected={retained_state}")
            unresolved = retained_state == "CELLULAR_ORIGIN_UNRESOLVED" or (
                retained_state == "UNKNOWN" and clean(row.get("donor_challenger_status")))
            if not new_decisions and unresolved and row.get("reconciled_biological_ploidy") != "UNRESOLVED":
                fail("retained_unresolved_occupancy_blocks_ploidy", lib, bc, retained)
        elif occupancy_veto and changed_heterotypic and all(d in local_diploid_donors for d in comps):
            if status != "DONOR_PAIR_CELLULAR_ORIGIN_UNRESOLVED":
                fail("heterotypic_pair_occupancy_status", lib, bc, f"{proposed}: {status}")
            if applied or action == "REASSIGN_GENOTYPE":
                fail("heterotypic_pair_occupancy_blocks_reassignment", lib, bc, f"{proposed}: action={action} applied={applied}")

        if (
            len(comps) == 2
            and len(set(comps)) == 2
            and proposed != current
            and expected_explicit_multiplet
            and occupancy_veto
            and (applied or action == "REASSIGN_GENOTYPE")
        ):
            fail("explicit_multiplet_evidence_blocks_heterotypic_reassignment", lib, bc, f"{proposed}: action={action} applied={applied}")

        if (
            len(comps) == 2
            and len(set(comps)) == 1
            and proposed != current
            and not expected_here
            and comps[0] in local_diploid_donors
        ):
            if status != "HOMOTET_VS_SAME_DONOR_DOUBLET_UNRESOLVED":
                fail("unexpected_homotet_occupancy_status", lib, bc, f"{proposed}: {status}")
            if applied or action == "RECLASSIFY_PLOIDY":
                fail("unexpected_homotet_occupancy_blocks_reclassification", lib, bc, f"{proposed}: action={action} applied={applied}")

        if (
            len(comps) == 2
            and len(set(comps)) == 1
            and proposed != current
            and expected_explicit_multiplet
            and occupancy_veto
            and (applied or action == "RECLASSIFY_PLOIDY")
        ):
            fail("explicit_multiplet_evidence_blocks_homotet_reclassification", lib, bc, f"{proposed}: action={action} applied={applied}")
    finish("occupancy_ambiguity_invariants", b, lib)

    b = len(failures)
    multiplet_rows = [r for r in lib_rows if clean(r.get("reconciled_droplet_state")) == "TECHNICAL_MULTIPLET"]
    for row in multiplet_rows:
        g = canonical_genotype(row.get("reconciled_donor_genotype", ""))
        explicit = has_explicit_multiplet_evidence(row.get("current_droplet_flag"))
        technical_pair = len(donor_components(g)) == 2 and g not in global_lines and clean(row.get("original_demux_type")).upper() == "D"
        if not (explicit or technical_pair or (clean(row.get("barcode")), g) in empirically_identified_multiplets
                or g.startswith("M{") or len(donor_components(g)) > 2):
            fail("genotype_identifiable_technical_multiplet", lib, clean(row.get("barcode")), f"type={row.get('original_demux_type')} genotype={g}")
    simple_path = os.path.join(args.decisions_root, f"{lib}.reconciled_single_cell.assignments")
    simple = read_assignments(simple_path) if os.path.isfile(simple_path) else None
    if simple is not None:
        multiplets = {clean(r.get("barcode")) for r in multiplet_rows}
        for bc in multiplets & set(simple): fail("multiplets_excluded_from_single_cell_assignments", lib, bc, "technical multiplet present in compatibility assignments")
    finish("multiplets_excluded_from_single_cell_assignments", b, lib)

    b = len(failures)
    if simple is not None:
        expected_single = {
            clean(r.get("barcode")): r
            for r in lib_rows
            if clean(r.get("reconciled_droplet_state")) == "SINGLE_CELL"
            and canonical_genotype(r.get("reconciled_donor_genotype", ""))
        }
        if set(simple) != set(expected_single):
            for bc in sorted(set(simple) ^ set(expected_single))[:100]:
                fail("reconciled_assignments_barcode_set", lib, bc, "assignment/decision barcode set mismatch")
        for bc in sorted(set(simple) & set(expected_single)):
            outrow = simple[bc]; decision = expected_single[bc]
            got_genotype = canonical_genotype(outrow.get("assignment", ""))
            expected_genotype = canonical_genotype(decision.get("reconciled_donor_genotype", ""))
            if got_genotype != expected_genotype:
                fail("reconciled_assignments_genotype", lib, bc, f"assignment={got_genotype} decision={expected_genotype}")
            ploidy = clean(decision.get("reconciled_biological_ploidy")).upper()
            expected_type = "D" if ploidy == "TETRAPLOID" else "S"
            got_type = clean(outrow.get("type")).upper()
            if got_type != expected_type:
                fail("reconciled_assignments_ploidy_type", lib, bc, f"ploidy={decision.get('reconciled_biological_ploidy')} type={got_type} expected={expected_type}")
    finish("reconciled_assignments_invariants", b, lib)

    b = len(failures)
    if args.doublet_context_root:
        summary_path = os.path.join(args.doublet_context_root, f"{lib}.doublet_dragon_summary.tsv")
        input_path = os.path.join(args.doublet_context_root, f"{lib}.doublet_dragon_input.assignments")
        if not os.path.isfile(summary_path):
            fail("doublet_dragon_context_present", lib, "", summary_path)
        if os.path.isfile(input_path):
            dd_input = read_assignments(input_path)
            for bc, r in dd_input.items():
                if clean(r.get("type")).upper() == "D" and canonical_genotype(r.get("assignment", "")) in global_lines:
                    fail("doublet_dragon_excludes_real_biological_lines", lib, bc, r.get("assignment", ""))
    finish("doublet_dragon_context_invariants", b, lib)

    b = len(failures)
    for row in lib_rows:
        bc = clean(row.get("barcode"))
        g = canonical_genotype(row.get("reconciled_donor_genotype", "")); uid = clean(row.get("reconciled_uid")); status = clean(row.get("uid_resolution_status"))
        meta = metadata[lib].get(g, {})
        expected_uid = clean(meta.get("reconciled_uid"))
        droplet = clean(row.get("reconciled_droplet_state"))
        if observed_populations is not None and droplet in {"TECHNICAL_MULTIPLET", "CELLULAR_ORIGIN_UNRESOLVED", "UNKNOWN"}:
            expected_status = "TECHNICAL_MULTIPLET_NO_SINGLE_UID" if droplet == "TECHNICAL_MULTIPLET" else "UNRESOLVED_CELLULAR_ORIGIN"
            if uid or clean(row.get("uid_candidates")) or numeric_int(row.get("uid_candidate_count")) != 0 or status != expected_status:
                fail("unresolved_physical_state_blocks_reconciled_uid", lib, bc, g)
        if status in {"EXACT_LIBRARY_METADATA_MATCH", "MULTIPLE_EXPECTED_UIDS_SAME_GENOTYPE"}:
            if uid != expected_uid:
                fail("uid_scope_exact", lib, bc, f"result={uid} metadata={expected_uid}")
            if uid:
                for token in uid.split("|"):
                    if token not in members[(lib, g)]: fail("uid_member_exists", lib, bc, f"uid={token} genotype={g}")
        elif status in {"EXACT_GLOBAL_METADATA_MATCH", "MULTIPLE_GLOBAL_UIDS_SAME_GENOTYPE", "GLOBAL_LINE_MISSING_UID"}:
            glob = global_line_rows.get(g, {})
            global_uids = clean(glob.get("uid_candidates"))
            if clean(row.get("uid_candidates")) != global_uids:
                fail("uid_global_scope_exact", lib, bc, f"result={row.get('uid_candidates')} global={global_uids}")

        proposed = canonical_genotype(row.get("proposed_donor_genotype", ""))
        pstatus = clean(row.get("proposed_uid_resolution_status"))
        pcands = clean(row.get("proposed_uid_candidates"))
        if proposed in metadata[lib]:
            pm = metadata[lib][proposed]
            if pstatus != clean(pm.get("uid_resolution_status")):
                fail("proposed_uid_library_scope", lib, bc, f"{proposed}: {pstatus}")
            if pcands != clean(pm.get("uid_candidates")):
                fail("proposed_uid_library_candidates", lib, bc, f"{proposed}: {pcands}")
        elif proposed in global_line_rows:
            gm = global_line_rows[proposed]
            expected = clean(gm.get("uid_candidates"))
            if pstatus not in {"EXACT_GLOBAL_METADATA_MATCH", "MULTIPLE_GLOBAL_UIDS_SAME_GENOTYPE", "GLOBAL_LINE_MISSING_UID"}:
                fail("proposed_uid_global_scope", lib, bc, f"{proposed}: {pstatus}")
            if pcands != expected:
                fail("proposed_uid_global_candidates", lib, bc, f"{proposed}: {pcands} global={expected}")
        elif len(donor_components(proposed)) == 1 and proposed in global_donors:
            if pstatus != "GLOBAL_DONOR_NO_STANDALONE_LINE_UID":
                fail("proposed_uid_donor_scope", lib, bc, f"{proposed}: {pstatus}")
    finish("uid_resolution_invariants", b, lib)

    b = len(failures)
    for row in lib_rows:
        bc = clean(row.get("barcode"))
        proposed = canonical_genotype(row.get("proposed_donor_genotype", ""))
        current = canonical_genotype(row.get("current_refined_assignment", "")) or canonical_genotype(row.get("original_demux_assignment", ""))
        proposed_comps = donor_components(proposed)
        current_comps = donor_components(current)
        mt_status = clean(row.get("mt_alternative_status"))
        mt_mode = clean(row.get("mt_verification_mode"))
        mt_prop_component = canonical_genotype(row.get("mt_proposed_component", ""))
        mt_cur_component = canonical_genotype(row.get("mt_current_component", ""))
        all_reasons = [x for x in clean(row.get("decision_reason_codes")).split(",") if x]
        mt_reasons = [x for x in all_reasons if x.startswith("MITOCHONDRIA_")]

        if clean(row.get("mt_haplotype_resolution")) == "MT_HAPLOTYPE_UNRESOLVED" and mt_status == "SUPPORTS_ALTERNATIVE":
            fail("mt_unresolved_not_supportive", lib, bc, "unresolved haplotype called supportive")

        mt_participates = mt_status in {"SUPPORTS_ALTERNATIVE", "SUPPORTS_CURRENT", "CONTRADICTS_ALTERNATIVE"} or bool(mt_reasons)
        singlet_allowed = len(proposed_comps) == 1 and mt_mode in {"", "SINGLET_IDENTITY"}
        disjoint_line_allowed = (
            len(proposed_comps) == 2
            and proposed in global_line_rows
            and bool(current_comps)
            and set(proposed_comps).isdisjoint(set(current_comps))
            and mt_mode == "DISJOINT_REAL_LINE_COMPONENT"
        )
        if mt_participates and not (singlet_allowed or disjoint_line_allowed):
            fail("mt_scope_guardrail", lib, bc, f"current={current} proposed={proposed} mode={mt_mode} status={mt_status}")

        if mt_mode == "DISJOINT_REAL_LINE_COMPONENT":
            if not disjoint_line_allowed:
                fail("mt_disjoint_line_mode_requires_real_zero_overlap_line", lib, bc, f"current={current} proposed={proposed}")
            if mt_prop_component and mt_prop_component not in set(proposed_comps):
                fail("mt_proposed_component_not_in_proposed_line", lib, bc, f"{mt_prop_component} not in {proposed}")
            if mt_cur_component and mt_cur_component not in set(current_comps):
                fail("mt_current_component_not_in_current_line", lib, bc, f"{mt_cur_component} not in {current}")
            if mt_status == "SUPPORTS_ALTERNATIVE" and mt_prop_component not in set(proposed_comps):
                fail("mt_line_support_requires_proposed_unique_component", lib, bc, f"component={mt_prop_component} proposed={proposed}")
            if mt_status == "SUPPORTS_CURRENT" and mt_cur_component not in set(current_comps):
                fail("mt_line_current_support_requires_current_unique_component", lib, bc, f"component={mt_cur_component} current={current}")
            line_mt_reason = (
                "MITOCHONDRIA_SUPPORT_DISJOINT_PROPOSED_LINE_COMPONENT" in mt_reasons
                or "MITOCHONDRIA_SUPPORT_DISJOINT_CURRENT_LINE_COMPONENT_NONDECISIONAL" in mt_reasons
            )
            if line_mt_reason:
                # The reconciler only emits these reasons after its full robust
                # nuclear gate, which includes raw and depth-normalized effect
                # size, informative depth, fold fraction and evaluable-fold count.
                # Require the corresponding nuclear reason codes here rather than
                # reimplementing only a subset of that gate from output columns.
                if "NUCLEAR_ALTERNATIVE_STRONGLY_SUPPORTED" not in all_reasons or "NUCLEAR_SUPPORT_REPLICATED_ACROSS_SITE_FOLDS" not in all_reasons:
                    fail(
                        "mt_line_support_requires_preexisting_strong_nuclear_proposal",
                        lib, bc,
                        f"reasons={clean(row.get('decision_reason_codes'))}",
                    )

        for field in ("mt_best_identity", "mt_second_identity"):
            ident = canonical_genotype(row.get(field, ""))
            if ident and len(donor_components(ident)) != 1:
                fail("mt_outputs_donor_only", lib, bc, f"{field}={ident}")

    mt_score_path = os.path.join(args.mt_root, f"{lib}.mt_identity_scores.tsv.gz")
    if manifest.get("required_native_mt"):
        from mt_pairwise_contract import mt_scores_cover_candidates
        if not mt_scores_cover_candidates(Path(args.candidate_root) / f"{lib}.identity_candidates.tsv.gz",
                                          mt_score_path, require_native=True, require_capture_keys=True):
            fail("required_mt_native_score_contract", lib, "", "Invalid native donor scores or pairwise comparisons")
    elif os.path.isfile(mt_score_path):
        for barcode, donor in projected_rows(mt_score_path, ("barcode", "donor_genotype")):
            g = canonical_genotype(donor)
            if g and len(donor_components(g)) != 1:
                fail("mt_score_manifest_donor_only", lib, clean(barcode), g)
    finish("mt_guardrail", b, lib)

    b = len(failures)
    if args.evidence_mode == "rna":
        for row in lib_rows:
            if clean(row.get("atac_status")) != "ATAC_NOT_REQUESTED": fail("rna_mode_atac_not_requested", lib, clean(row.get("barcode")), clean(row.get("atac_status")))
        # A stale ATAC artifact from an earlier rna-atac run must not affect an
        # RNA-only result.  Isolation is proven from this run's manifest and cell
        # statuses, not by requiring the filesystem to be globally ATAC-free.
    finish("atac_mode_isolation", b, lib)

    print(f"VALIDATE {lib} cells={len(lib_rows)} seconds={monotonic()-started:.1f}", flush=True)
    return len(lib_rows), failures, summaries


def main():
    args = parse_args()
    from final_identity_assessment import owned_lock
    with owned_lock(args.output_root, "validation"):
        return _validate_main(args)


def _validate_main(args):
    libs = parse_library_spec(args.libraries)
    if args.workers < 1:
        raise ValueError("--workers must be positive")
    workers = min(args.workers, len(libs))
    checks = ValidationChecks()
    failures, summaries = checks.failures, checks.summaries
    fail, finish = checks.fail, checks.finish
    shared_inputs = [Path(args.metadata_root) / name for name in (
        "library_expected_genotypes.tsv", "global_biological_lines.tsv", "global_donors.tsv",
        "library_uid_members.tsv")]
    shared_inputs.append(Path(args.decisions_root) / "reconciliation_manifest.json")
    shared_inputs.extend((__file__, *(sys.modules[name].__file__ for name in (
        "identity_reconciliation_common", "identity_assay_evidence", "occupancy_population", "occupancy_empirical"))))
    shared_inputs.extend(Path(__file__).with_name(name) for name in ("mt_pairwise_contract.py", "evidence_files.py"))
    before_validation = input_stamps(shared_inputs)
    metadata = defaultdict(dict)
    for row in read_tsv(os.path.join(args.metadata_root, "library_expected_genotypes.tsv")):
        metadata[clean(row.get("library"))][canonical_genotype(row.get("canonical_genotype", ""))] = row
    global_line_rows = {
        canonical_genotype(r.get("canonical_genotype", "")): r
        for r in read_tsv(os.path.join(args.metadata_root, "global_biological_lines.tsv"))
        if canonical_genotype(r.get("canonical_genotype", ""))
    }
    global_lines = set(global_line_rows)
    global_donors = {
        clean(r.get("donor_id"))
        for r in read_tsv(os.path.join(args.metadata_root, "global_donors.tsv"))
        if clean(r.get("donor_id"))
    }
    explicit_expected_singlets, expected_donor_components, expected_composites = expected_context_from_metadata(metadata)
    members = defaultdict(set)
    for row in read_tsv(os.path.join(args.metadata_root, "library_uid_members.tsv")):
        members[(clean(row.get("library")), canonical_genotype(row.get("canonical_genotype", "")))].add(clean(row.get("uid")))

    manifest_path = os.path.join(args.decisions_root, "reconciliation_manifest.json")
    try:
        manifest = json.loads(Path(manifest_path).read_text())
    except (OSError, ValueError):
        manifest = {}  # The manifest check below reports missing or invalid input.
    common_fingerprint = digest_json((before_validation, args.evidence_mode, str(Path(args.decisions_root).absolute())))
    from reconcile_run_reuse import require_decision_sources
    start = len(failures)
    try:
        require_decision_sources(args.decisions_root)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        fail("decision_source_generations", detail=str(exc))
    finish("decision_source_generations", start)
    population_rule = manifest.get("local_diploid_population_rule")
    validate = partial(checked_capture, args=args, common_fingerprint=common_fingerprint, metadata=metadata, global_line_rows=global_line_rows,
                       global_lines=global_lines, global_donors=global_donors, members=members,
                       expected_context=(explicit_expected_singlets, expected_donor_components, expected_composites),
                       manifest=manifest, population_rule=population_rule)
    print(f"VALIDATE libraries={len(libs)} workers={workers}", flush=True)
    with ExitStack() as stack:
        if workers > 1:
            pool = stack.enter_context(ProcessPoolExecutor(max_workers=workers))
            results = pool.map(validate, libs)
        else:
            results = map(validate, libs)
        all_path = os.path.join(args.decisions_root, "all_libraries.reconciled_cells.tsv.gz")
        aggregate_fields = (
            "library", "barcode", "proposed_donor_genotype",
            "library_exchange_evidence_eligible", "alternative_line_event_mass",
            "reconciled_droplet_state", "reconciled_donor_genotype",
            "reassignment_applied", "final_action",
        )
        all_rows = [dict(zip(aggregate_fields, values))
                    for values in projected_rows(all_path, aggregate_fields)]
        key_counts = Counter(
            (clean(row.get("library")), clean(row.get("barcode"))) for row in all_rows)

        b = len(failures)
        for key, count in key_counts.items():
            if count != 1: fail("unique_library_barcode", key[0], key[1], f"rows={count}")
        finish("unique_library_barcode", b)

        if population_rule is not None and population_rule != POPULATION_RULE:
            fail("local_diploid_population_rule_manifest", detail=str(population_rule))
        per_library_row_count = 0
        for count, capture_failures, capture_summaries in results:
            per_library_row_count += count
            failures.extend(capture_failures)
            summaries.extend(capture_summaries)
    from identity_release_receipts import check_source_schema, check_marker_measurement
    from occupancy_diploid_origin import SOURCE_FIELDS
    b = len(failures)
    fields = ("library", "barcode", *SOURCE_FIELDS, "current_physical_state", "proposed_physical_state")
    source_values = {}
    selected_origins = {f"lib{n}" for n in libs}
    try:
        for n in libs:
            path = Path(args.decisions_root) / f"lib{n}.reconciled_cells.tsv.gz"
            check_source_schema(path)
            for values in projected_rows(path, fields):
                row = dict(zip(fields, values))
                key = tuple(values[:2])
                check_marker_measurement(row)
                if key in source_values:
                    fail("duplicate_origin_key", *key)
                source_values[key] = ledger_payload_digest(row, fields)
        check_source_schema(all_path)
        for values in projected_rows(all_path, fields):
            if values[0] not in selected_origins:
                continue
            key = tuple(values[:2])
            if source_values.pop(key, None) != ledger_payload_digest(dict(zip(fields,values)), fields):
                fail("aggregate_origin_evidence_matches_capture", *key)
        if source_values:
            fail("aggregate_origin_missing_keys", detail=str(len(source_values)))
    except (OSError, ValueError, KeyError) as exc:
        fail("source_evidence_contract", detail=str(exc))
    finish("source_evidence_contract", b)
    b = len(failures)
    events_path = os.path.join(args.decisions_root, "all_libraries.identity_events.tsv")
    min_event_cells = int(DEFAULT_IDENTITY_POLICY.get("event_min_cells", 10))
    event_rows = read_tsv(events_path) if os.path.isfile(events_path) else []
    if os.path.isfile(events_path):
        for ev in event_rows:
            cls = clean(ev.get("event_class"))
            scope = clean(ev.get("event_scope"))
            ident = canonical_genotype(ev.get("unexpected_component", ""))
            n_imp = int(float(clean(ev.get("n_implicated_cells")) or 0))
            if cls.startswith("LIKELY_") and n_imp < min_event_cells:
                fail("event_mass_threshold", clean(ev.get("library")), "", f"{cls}: n={n_imp} < {min_event_cells}")
            if scope == "EXACT_IDENTITY" and cls.startswith("LIKELY_UNEXPECTED_"):
                comps = donor_components(ident)
                if len(comps) == 2 and ident not in global_lines:
                    fail("exact_identity_event_global_line", clean(ev.get("library")), "", ident)
                if len(comps) == 1 and ident not in global_donors:
                    fail("exact_identity_event_global_donor", clean(ev.get("library")), "", ident)
    finish("event_mass_threshold", b)

    b = len(failures)
    foreign_event_cells = defaultdict(Counter)
    foreign_event_ids = defaultdict(dict)
    foreign_event_libraries = defaultdict(set)
    for ev in event_rows:
        lib = clean(ev.get("library"))
        scope = clean(ev.get("event_scope"))
        ident = canonical_genotype(ev.get("unexpected_component", ""))
        expected_relationship, expected_context = expected_singlet_relationship(
            lib, ident, explicit_expected_singlets, expected_donor_components,
            expected_composites, global_donors,
        )
        observed_relationship = clean(ev.get("singlet_library_relationship"))
        observed_context = semicolon_set(ev.get("expected_composite_context", ""))
        contributes = clean(ev.get("contributes_to_library_exchange_evidence")).upper() == "TRUE"
        n_imp = numeric_int(ev.get("n_implicated_cells"))

        if scope == "EXACT_IDENTITY" and len(donor_components(ident)) == 1:
            if observed_relationship != expected_relationship:
                fail(
                    "event_singlet_library_relationship", lib, "",
                    f"{ident}: observed={observed_relationship} expected={expected_relationship}",
                )
            if expected_relationship == "EXPECTED_COMPOSITE_COMPONENT_SINGLET":
                if observed_context != expected_context:
                    fail(
                        "event_component_singlet_context", lib, "",
                        f"{ident}: observed={sorted(observed_context)} expected={sorted(expected_context)}",
                    )
                if n_imp >= min_event_cells and clean(ev.get("event_class")) != "EXPECTED_COMPOSITE_COMPONENT_SINGLET_POPULATION":
                    fail("component_singlet_event_class", lib, "", f"{ident}: {clean(ev.get('event_class'))}")
                if contributes:
                    fail("component_singlet_event_excluded_from_exchange", lib, "", ident)
            elif observed_context:
                fail("event_noncomponent_has_no_composite_context", lib, "", f"{ident}: {sorted(observed_context)}")

            expected_contributes = expected_relationship == "UNEXPECTED_SINGLET" and n_imp >= min_event_cells
            if contributes != expected_contributes:
                fail(
                    "event_exchange_evidence_eligibility", lib, "",
                    f"{ident}: observed={contributes} expected={expected_contributes}",
                )
            if expected_contributes:
                foreign_event_cells[lib][ident] = max(foreign_event_cells[lib][ident], n_imp)
                foreign_event_ids[lib][ident] = clean(ev.get("event_id"))
                foreign_event_libraries[ident].add(lib)
        elif contributes:
            fail("exchange_evidence_requires_exact_unexpected_singlet", lib, "", ident)
    for ev in event_rows:
        if clean(ev.get("event_scope")) != "EXACT_IDENTITY":
            continue
        ident = canonical_genotype(ev.get("unexpected_component", ""))
        if len(donor_components(ident)) != 1:
            continue
        lib = clean(ev.get("library"))
        relationship, _ = expected_singlet_relationship(
            lib, ident, explicit_expected_singlets, expected_donor_components,
            expected_composites, global_donors,
        )
        observed_recurrence = clean(ev.get("related_library_recurrence")) == "YES"
        if relationship == "UNEXPECTED_SINGLET" and numeric_int(ev.get("n_implicated_cells")) >= min_event_cells:
            expected_recurrence = len(foreign_event_libraries[ident]) > 1
            if observed_recurrence != expected_recurrence:
                fail("unexpected_singlet_recurrence_excludes_component_populations", lib, "", ident)
    finish("component_singlet_event_invariants", b)

    b = len(failures)
    for row in all_rows:
        lib = clean(row.get("library"))
        proposed = canonical_genotype(row.get("proposed_donor_genotype", ""))
        eligible = clean(row.get("library_exchange_evidence_eligible")).upper() == "TRUE"
        relationship, _ = expected_singlet_relationship(
            lib, proposed, explicit_expected_singlets, expected_donor_components,
            expected_composites, global_donors,
        )
        line_mass = numeric_int(row.get("alternative_line_event_mass"))
        expected_eligible = relationship == "UNEXPECTED_SINGLET" and line_mass >= min_event_cells
        if eligible and not expected_eligible:
            fail("cell_exchange_evidence_requires_unexpected_singlet", lib, clean(row.get("barcode")), proposed)
    finish("cell_exchange_evidence_invariants", b)

    b = len(failures)
    exchange_path = os.path.join(args.decisions_root, "all_libraries.library_exchange_events.tsv")
    if not os.path.isfile(exchange_path):
        fail("library_exchange_table_present", "", "", exchange_path)
        exchange_rows = []
    else:
        exchange_rows = read_tsv(exchange_path)

    component_barcodes = defaultdict(lambda: defaultdict(set))
    singlet_cell_counts = defaultdict(Counter)
    for row in all_rows:
        if clean(row.get("reconciled_droplet_state")) != "SINGLE_CELL":
            continue
        lib = clean(row.get("library")); bc = clean(row.get("barcode"))
        genotype = canonical_genotype(row.get("reconciled_donor_genotype", ""))
        comps = donor_components(genotype)
        for donor in set(comps):
            component_barcodes[lib][donor].add(bc)
        if len(comps) == 1:
            singlet_cell_counts[lib][comps[0]] += 1

    expected_pairs = []
    lib_names = [f"lib{n}" for n in libs]
    for i, library_a in enumerate(lib_names):
        for library_b in lib_names[i + 1:]:
            expected_pairs.append((library_a, library_b))
    exchange_by_pair = defaultdict(list)
    for row in exchange_rows:
        exchange_by_pair[(clean(row.get("library_a")), clean(row.get("library_b")))].append(row)
    if set(exchange_by_pair) != set(expected_pairs):
        missing = sorted(set(expected_pairs) - set(exchange_by_pair))
        extra = sorted(set(exchange_by_pair) - set(expected_pairs))
        fail("library_exchange_pair_roster", "", "", f"missing={missing[:10]} extra={extra[:10]}")

    for pair in expected_pairs:
        rows = exchange_by_pair.get(pair, [])
        if len(rows) != 1:
            fail("library_exchange_one_row_per_pair", pair[0], "", f"{pair[1]} rows={len(rows)}")
            continue
        row = rows[0]
        library_a, library_b = pair
        relation, discriminability, shared, a_specific, b_specific = expected_pair_roster(
            library_a, library_b, expected_donor_components,
        )
        if enum_value(row.get("roster_relation")) != relation:
            fail("library_exchange_roster_relation", library_a, "", f"{library_b}: {row.get('roster_relation')} != {relation}")
        if enum_value(row.get("pair_discriminability")) != discriminability:
            fail("library_exchange_pair_discriminability", library_a, "", f"{library_b}: {row.get('pair_discriminability')} != {discriminability}")
        if semicolon_set(row.get("shared_donors", "")) != shared:
            fail("library_exchange_shared_donors", library_a, "", library_b)
        if semicolon_set(row.get("a_specific_donors", "")) != a_specific:
            fail("library_exchange_a_specific_donors", library_a, "", library_b)
        if semicolon_set(row.get("b_specific_donors", "")) != b_specific:
            fail("library_exchange_b_specific_donors", library_a, "", library_b)
        if numeric_int(row.get("n_shared_donors")) != len(shared):
            fail("library_exchange_n_shared", library_a, "", library_b)
        if numeric_int(row.get("n_a_specific_donors")) != len(a_specific) or numeric_int(row.get("n_b_specific_donors")) != len(b_specific):
            fail("library_exchange_n_specific", library_a, "", library_b)

        a_native_detected = {d for d in a_specific if len(component_barcodes[library_a].get(d, set())) >= min_event_cells}
        b_native_detected = {d for d in b_specific if len(component_barcodes[library_b].get(d, set())) >= min_event_cells}
        a_foreign_in_b = {d for d in a_specific if foreign_event_cells[library_b].get(d, 0) >= min_event_cells}
        b_foreign_in_a = {d for d in b_specific if foreign_event_cells[library_a].get(d, 0) >= min_event_cells}

        expected_counts = {
            "a_specific_detected_in_a": len(a_native_detected),
            "a_specific_detected_in_b": len(a_foreign_in_b),
            "b_specific_detected_in_b": len(b_native_detected),
            "b_specific_detected_in_a": len(b_foreign_in_a),
        }
        for field, expected_value in expected_counts.items():
            if numeric_int(row.get(field)) != expected_value:
                fail("library_exchange_detection_count", library_a, "", f"{library_b} {field}={row.get(field)} expected={expected_value}")

        a_native_cells = set()
        for donor in a_specific:
            a_native_cells.update(component_barcodes[library_a].get(donor, set()))
        b_native_cells = set()
        for donor in b_specific:
            b_native_cells.update(component_barcodes[library_b].get(donor, set()))
        if numeric_int(row.get("a_specific_cells_in_a")) != len(a_native_cells):
            fail("library_exchange_a_native_cells", library_a, "", library_b)
        if numeric_int(row.get("b_specific_cells_in_b")) != len(b_native_cells):
            fail("library_exchange_b_native_cells", library_a, "", library_b)
        if numeric_int(row.get("a_specific_cells_in_b")) != sum(foreign_event_cells[library_b].get(d, 0) for d in a_foreign_in_b):
            fail("library_exchange_a_foreign_cells", library_a, "", library_b)
        if numeric_int(row.get("b_specific_cells_in_a")) != sum(foreign_event_cells[library_a].get(d, 0) for d in b_foreign_in_a):
            fail("library_exchange_b_foreign_cells", library_a, "", library_b)

        def expected_fraction(numerator, denominator):
            return numerator / denominator if denominator else math.nan

        expected_fracs = {
            "a_signature_coverage_in_b": expected_fraction(len(a_foreign_in_b), len(a_specific)),
            "b_signature_coverage_in_a": expected_fraction(len(b_foreign_in_a), len(b_specific)),
            "a_native_retention_fraction": expected_fraction(len(a_native_detected), len(a_specific)),
            "b_native_retention_fraction": expected_fraction(len(b_native_detected), len(b_specific)),
        }
        expected_fracs["a_native_displacement_fraction"] = 1.0 - expected_fracs["a_native_retention_fraction"] if math.isfinite(expected_fracs["a_native_retention_fraction"]) else math.nan
        expected_fracs["b_native_displacement_fraction"] = 1.0 - expected_fracs["b_native_retention_fraction"] if math.isfinite(expected_fracs["b_native_retention_fraction"]) else math.nan
        for field, expected_value in expected_fracs.items():
            observed = numeric_float(row.get(field))
            if math.isfinite(expected_value):
                if not math.isfinite(observed) or abs(observed - expected_value) > 1e-8:
                    fail("library_exchange_fraction_consistency", library_a, "", f"{library_b} {field}={row.get(field)} expected={expected_value}")
            elif math.isfinite(observed):
                fail("library_exchange_fraction_consistency", library_a, "", f"{library_b} {field} should be NA")

        a_strength = expected_directional_strength(len(a_foreign_in_b), len(a_specific))
        b_strength = expected_directional_strength(len(b_foreign_in_a), len(b_specific))
        if enum_value(row.get("a_to_b_exchange_strength")) != a_strength or enum_value(row.get("b_to_a_exchange_strength")) != b_strength:
            fail("library_exchange_directional_strength", library_a, "", library_b)
        reciprocal, interpretation, confidence = expected_exchange_classification(
            relation, discriminability, a_strength, b_strength,
            expected_fracs["a_native_retention_fraction"], expected_fracs["b_native_retention_fraction"],
        )
        if enum_value(row.get("reciprocal_exchange_status")) != reciprocal:
            fail("library_exchange_reciprocal_status", library_a, "", library_b)
        if enum_value(row.get("exchange_interpretation")) != interpretation:
            fail("library_exchange_interpretation", library_a, "", f"{library_b}: {row.get('exchange_interpretation')} != {interpretation}")
        if enum_value(row.get("exchange_confidence")) != confidence:
            fail("library_exchange_confidence", library_a, "", library_b)
        if relation == "ROSTER_EQUIVALENT_NONDISCRIMINATING" and enum_value(row.get("exchange_interpretation")) != "ROSTER_EQUIVALENT_NONDISCRIMINATING":
            fail("identical_roster_nonidentifiability", library_a, "", library_b)

        supporting_expected = {
            foreign_event_ids[library_b].get(d, "") for d in a_foreign_in_b
        } | {
            foreign_event_ids[library_a].get(d, "") for d in b_foreign_in_a
        }
        supporting_expected.discard("")
        if semicolon_set(row.get("supporting_event_ids", "")) != supporting_expected:
            fail("library_exchange_supporting_events", library_a, "", library_b)

        for donor in shared:
            if donor in a_foreign_in_b or donor in b_foreign_in_a:
                fail("shared_donor_zero_exchange_evidence", library_a, "", f"{library_b}: {donor}")
    finish("library_exchange_invariants", b)

    b = len(failures)
    donor_evidence_path = os.path.join(args.decisions_root, "all_libraries.library_exchange_donor_evidence.tsv")
    if not os.path.isfile(donor_evidence_path):
        fail("library_exchange_donor_evidence_present", "", "", donor_evidence_path)
    else:
        for row in read_tsv(donor_evidence_path):
            source = clean(row.get("source_library")); target = clean(row.get("target_library"))
            donor = clean(row.get("diagnostic_donor"))
            if donor not in expected_donor_components.get(source, set()) or donor in expected_donor_components.get(target, set()):
                fail("exchange_donor_must_be_source_specific", source, "", f"target={target} donor={donor}")
            if clean(row.get("shared_or_specific")) != "SPECIFIC":
                fail("exchange_donor_shared_excluded", source, "", f"target={target} donor={donor}")
            target_cells = numeric_int(row.get("target_observed_robust_singlet_cells"))
            if target_cells > 0:
                relationship, _ = expected_singlet_relationship(
                    target, donor, explicit_expected_singlets, expected_donor_components,
                    expected_composites, global_donors,
                )
                if relationship != "UNEXPECTED_SINGLET":
                    fail("exchange_donor_target_must_be_unexpected_singlet", target, "", donor)
                if target_cells != foreign_event_cells[target].get(donor, 0):
                    fail("exchange_donor_target_cell_count", target, "", donor)
    finish("library_exchange_donor_evidence_invariants", b)

    b = len(failures)
    if len(all_rows) != per_library_row_count:
        fail("aggregate_row_count", "", "", "all-libraries count does not equal per-library sum")
    finish("aggregate_row_count", b)

    b = len(failures)
    manifest_path = os.path.join(args.decisions_root, "reconciliation_manifest.json")
    try:
        manifest = json.loads(Path(manifest_path).read_text())
        try:
            check_origin_decision_fields(manifest)
        except ValueError as exc:
            fail("diploid_origin_decision_method", "", "", str(exc))
        if manifest.get("schema_version") != SCHEMA_VERSION: fail("manifest_schema", "", "", str(manifest.get("schema_version")))
        if manifest.get("policy_version") != POLICY_VERSION: fail("manifest_policy", "", "", str(manifest.get("policy_version")))
        for key in ("contam_dependency", "empty_drops_dependency", "tetra_refine_rerun_dependency"):
            if manifest.get(key): fail("forbidden_dependency", "", "", key)
        if manifest.get("ambient_rna_evaluated") is not False: fail("ambient_not_evaluated", "", "", str(manifest.get("ambient_rna_evaluated")))
        if manifest.get("global_biological_line_source") != "2025_LineMeta":
            fail("global_biological_line_source", "", "", str(manifest.get("global_biological_line_source")))
        if args.doublet_context_root and manifest.get("doublet_dragon_role") != "population_context_only_diploid_resolvable_subset":
            fail("doublet_dragon_role", "", "", str(manifest.get("doublet_dragon_role")))
        if int(manifest.get("event_min_cells", -1)) != int(DEFAULT_IDENTITY_POLICY.get("event_min_cells", 10)):
            fail("event_min_cells_manifest", "", "", str(manifest.get("event_min_cells")))
        if int(manifest.get("unexpected_line_autoapply_min_cells", -1)) != int(DEFAULT_IDENTITY_POLICY.get("unexpected_line_autoapply_min_cells", 100)):
            fail("unexpected_line_autoapply_min_cells_manifest", "", "", str(manifest.get("unexpected_line_autoapply_min_cells")))
        if manifest.get("occupancy_aware_reconciliation") is not True:
            fail("occupancy_aware_reconciliation_manifest", "", "", str(manifest.get("occupancy_aware_reconciliation")))
        expected_definition = ("observed_capture_diploids_leave_one_out"
                               if population_rule == POPULATION_RULE else
                               "expected_singlets_plus_robust_singlet_events_plus_component_derived_singlet_populations")
        if manifest.get("diploid_population_definition") != expected_definition:
            fail("diploid_population_definition_manifest", "", "", str(manifest.get("diploid_population_definition")))
        if manifest.get("heterotypic_pair_occupancy_guard") is not True:
            fail("heterotypic_pair_occupancy_guard_manifest", "", "", str(manifest.get("heterotypic_pair_occupancy_guard")))
        if manifest.get("unexpected_homotet_occupancy_guard") is not True:
            fail("unexpected_homotet_occupancy_guard_manifest", "", "", str(manifest.get("unexpected_homotet_occupancy_guard")))
        if manifest.get("component_singlet_classification") is not True:
            fail("component_singlet_classification_manifest", "", "", str(manifest.get("component_singlet_classification")))
        if manifest.get("library_exchange_inference") is not True:
            fail("library_exchange_inference_manifest", "", "", str(manifest.get("library_exchange_inference")))
        if manifest.get("library_exchange_shared_donors_excluded") is not True:
            fail("library_exchange_shared_donors_manifest", "", "", str(manifest.get("library_exchange_shared_donors_excluded")))
        if manifest.get("auto_apply_enabled") is False:
            for row in all_rows:
                if clean(row.get("reassignment_applied")).upper() == "TRUE":
                    fail("auto_apply_disabled_no_rewrites", clean(row.get("library")), clean(row.get("barcode")), clean(row.get("final_action")))
    except Exception as exc:
        fail("manifest_readable", "", "", str(exc))
    finish("manifest_invariants", b)

    if args.final_root:
        expected_final_keys = {
            (clean(row.get("library")), clean(row.get("barcode")))
            for row in all_rows
        }
        downstream_failures, downstream_summaries = (
            validate_downstream_safe_exports(
                args.final_root, libs, expected_final_keys,
                args.evidence_mode, args.figure_root, workers=workers))
        failures.extend(downstream_failures)
        summaries.extend(downstream_summaries)

    if input_stamps(shared_inputs) != before_validation:
        raise RuntimeError("Shared inputs changed during validation")
    out = Path(args.output_root); out.mkdir(parents=True, exist_ok=True)
    write_tsv(str(out / "validation_summary.tsv"), summaries, SUMMARY_FIELDS)
    write_tsv(str(out / "validation_failures.tsv"), failures, FAIL_FIELDS)
    report = ["# Identity reconciliation validation", "", f"Evidence mode: {args.evidence_mode}", f"Failures: {len(failures)}", ""]
    for s in summaries: report.append(f"- {s['status']} {s['check']}: {s['n_failures']} failure(s) {s['detail']}")
    if failures:
        report += ["", "## Failures"] + [f"- {f['check']} {f['library']} {f['barcode']}: {f['detail']}" for f in failures[:200]]
    (out / "validation_report.md").write_text("\n".join(report) + "\n")
    # Structural corruption/invariant violations fail; unresolved science does not.
    from identity_release_receipts import validation_record
    validation_record(args.decisions_root, out, libs, args.evidence_mode,
                      [*shared_inputs, *[p for n in libs for p in capture_inputs(n,args)]], not failures, args.final_root)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
