#!/usr/bin/env python3
"""Shared helpers for the CellBouncer identity-reconciliation pipeline.

This module deliberately contains no ambient-RNA/contamination integration.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import re
from functools import lru_cache
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Mapping, MutableMapping, Optional, Sequence, Set, Tuple

_CAPTURE_BARCODE = re.compile(r"([ACGT]{16})(?:-([1-9][0-9]*))?(?:[-_](?:lib|Tet_2025_Multiome-RNA_)([1-9][0-9]*))?", re.I)


def capture_barcode_key(barcode, library=None):
    """Native bare barcodes denote GEM group 1. Distinguish all explicit GEM groups."""
    barcode = str(barcode)
    match = _CAPTURE_BARCODE.fullmatch(barcode)
    if not match or (match[3] and library and int(match[3]) != int(str(library).removeprefix("lib"))):
        return barcode, None
    return match[1].upper(), int(match[2] or 1)


def physical_capture_barcode(value):
    """Validate a plain 10x barcode and normalize its group-one spelling."""
    sequence, group = capture_barcode_key(value)
    if group is None or value not in (sequence, f"{sequence}-{group}"):
        raise ValueError(f"Invalid single-capture barcode {value!r}")
    return sequence if group == 1 else value


SCHEMA_VERSION = "identity_reconciliation_v1"
POLICY_VERSION = "identity_reconciliation_policy_v17_capture_empirical_occupancy"
DONOR_IDENTITY_POLICY_VERSION = "donor_identity_release_v4_capture_ploidy"
DIPLOID_SOURCE_BASIS = "CAPTURE_SOURCE_AND_CONCORDANT_SINGLE_DONOR"
DIRECT_DIPLOID_BASIS = "CAPTURE_SOURCE_AND_DIRECT_SINGLE_DONOR_COMPARISONS"
RESIDUAL_DIPLOID_BASIS = "INFERRED_RESIDUAL_DIPLOID_FROM_FUSION_ONLY_CAPTURE_AND_DIRECT_COMPARISONS"
EXCLUSIVE_DIPLOID_SOURCE_BASIS = "INFERRED_DIPLOID_FROM_EXCLUSIVE_CAPTURE_SOURCE_AND_MATCHED_MIXTURE_CONTRAST"
DIRECT_DIPLOID_ORIGIN_BASES = frozenset({DIRECT_DIPLOID_BASIS, RESIDUAL_DIPLOID_BASIS, EXCLUSIVE_DIPLOID_SOURCE_BASIS})
DEMUX_BASELINE_RETENTION = "VERIFIED_DEMUX_BASELINE_RETAINED"
SHARED_PLOIDY_BASIS = "PLOIDY_SHARED_BY_CREDIBLE_DONOR_IDENTITIES"
RULED_OUT_DONOR_RELEASE = "EXCLUDED_RULED_OUT_DONOR"
NA_TOKENS = {"", ".", "na", "nan", "none", "null", "unavailable"}

DOWNSTREAM_SAFE_ASSIGNMENT_FIELDS = (
    "downstream_safe_assignment",
    "downstream_safe_assignment_source",
    "downstream_safe_change_applied",
    "downstream_assignment_status",
)
DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_CURRENT = "CURRENT_ASSIGNMENT"
DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_APPROVED = "APPROVED_RECONCILIATION"
DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_UNAVAILABLE = "UNAVAILABLE"
DOWNSTREAM_ASSIGNMENT_READY = "RECONCILED_CHANGE_READY"
DOWNSTREAM_ASSIGNMENT_HELD = "CURRENT_RETAINED_HELD_CHANGE"
DOWNSTREAM_ASSIGNMENT_NO_CHANGE = "CURRENT_RETAINED_NO_CHANGE"
DOWNSTREAM_ASSIGNMENT_INVALID_PROPOSAL = "CURRENT_RETAINED_INVALID_PROPOSAL"
DOWNSTREAM_ASSIGNMENT_NO_CURRENT = "NO_VALID_CURRENT_ASSIGNMENT"
DOWNSTREAM_ASSIGNMENT_PENDING = "CURRENT_RETAINED_PENDING_APPLICATION"

ASSIGNMENT_STATUS_FINE = "FINE_NO_CHANGE"
ASSIGNMENT_STATUS_APPLIED = "CHANGE_APPLIED"
ASSIGNMENT_STATUS_REVIEW = "REVIEW_NEEDED"
ASSIGNMENT_STATUSES = (
    ASSIGNMENT_STATUS_FINE,
    ASSIGNMENT_STATUS_APPLIED,
    ASSIGNMENT_STATUS_REVIEW,
)
THREE_STATE_ASSIGNMENT_FIELDS = (
    "assignment_status",
    "current_assignment",
    "proposed_assignment",
    "final_assignment",
    "assignment_change",
    "review_reason",
    "evidence_summary",
)

# One explicit interpretation point for every action emitted by reconciliation.
# These classes describe the upstream diagnostic action; they do not by
# themselves define the primary three-state identity question.  In particular,
# REVIEW actions may describe ploidy, occupancy, event, or other context while
# the production identity remains unchanged.  A primary identity question is
# established separately from the preliminary production assignment below.
EMPIRICAL_DOUBLET_ACTION = "EXCLUDE_EMPIRICAL_DOUBLET"

RECONCILIATION_ACTION_CLASS = {
    # Blank/NA is the normal state for cells that never entered a cell-level
    # reconciliation decision because no identity change was proposed.
    "": "NO_CHANGE",
    "KEEP": "NO_CHANGE",
    EMPIRICAL_DOUBLET_ACTION: "OCCUPANCY",
    "REASSIGN_GENOTYPE": "CHANGE",
    "RECLASSIFY_PLOIDY": "CHANGE",
    "REVIEW_CELLULAR_ORIGIN": "REVIEW",
    "REVIEW_UNEXPECTED_IDENTITY": "REVIEW",
    "REVIEW_HOMOTET_OCCUPANCY": "REVIEW",
    "KEEP_CURRENT_CONFLICTED": "REVIEW",
    "UNRESOLVED_INSUFFICIENT_EVIDENCE": "REVIEW",
}

DEFAULT_IDENTITY_POLICY = {
    "policy_version": POLICY_VERSION,
    "schema_version": SCHEMA_VERSION,
    # Conservative pilot thresholds. These are intentionally not treated as a
    # calibrated production policy; auto-apply is disabled by default below.
    "nuclear_strong_delta_ll": 100.0,
    "nuclear_suggestive_delta_ll": 20.0,
    "nuclear_strong_depth_normalized_delta": 0.01,
    "nuclear_min_informative_depth": 5000,
    "nuclear_low_information_depth": 500,
    "site_fold_min_evaluable": 4,
    "site_fold_support_fraction": 0.80,
    "mt_support_delta_ll": 4.0,
    "atac_support_delta_ll": 100.0,
    "atac_min_informative_fragments": 20,
    "identity_likelihood_tie_tolerance": 1e-9,
    "nn_homotypic_prob_tet": 0.90,
    "event_min_cells": 10,
    # Unexpected non-homotet identities may be reported as coherent events at
    # event_min_cells, but production assignments are only rewritten once the
    # exact canonical identity has this many robust cells in the same library.
    # NN-driven A -> A+A homotet reclassification is exempt from this mass
    # threshold, but the occupancy guards below still apply.
    "unexpected_line_autoapply_min_cells": 100,
    # A repeated A+B donor-composition signal does not by itself distinguish an
    # intact biological T[A+B] cell from a technical M{D[A]|D[B]} droplet when
    # both donor singlets are independently present in the same library.
    "heterotypic_pair_occupancy_guard": True,
    # Likewise, a library-unexpected A+A call is not auto-applied from NN ploidy
    # evidence alone when diploid A is independently present; A+A and a same-
    # donor technical doublet are then observationally confounded here.
    "unexpected_homotet_occupancy_guard": True,
    # tetra_refine's POSSIBLE_DOUBLET / LIKELY_DOUBLET flags and quad-pattern
    # scores describe competing genotype patterns, not independent proof of
    # multiple cells. Retain them as diagnostics, not hard occupancy evidence.
    "explicit_multiplet_evidence_source": "droplet_flag_excluding_tetra_refine_warnings",
    "event_partner_preservation_fraction": 0.80,
    "event_primary_source_fraction": 0.80,
    "full_replacement_fraction": 0.90,
    "partial_replacement_fraction": 0.20,
    "foreign_carryover_max_fraction": 0.10,
    # Application is an explicit operating mode, separate from evidence support.
    "auto_apply_decisive": False,
}
DEFAULT_IDENTITY_POLICY_SHA256 = hashlib.sha256(
    json.dumps(DEFAULT_IDENTITY_POLICY, sort_keys=True, separators=(",", ":")).encode("utf-8")
).hexdigest()


def clean(value) -> str:
    if value is None:
        return ""
    s = str(value).strip()
    return "" if s.lower() in NA_TOKENS else s


def has_explicit_multiplet_evidence(droplet_flag: str) -> bool:
    """Do not promote tetra_refine's genotype-pattern warnings to occupancy proof."""
    return clean(droplet_flag).lower() not in {
        "", "none", "single", "single_cell", "0", "no",
        "possible_doublet", "likely_doublet",
    }


def natural_key(value: str):
    s = clean(value)
    if re.fullmatch(r"\d+", s):
        return (0, int(s), "")
    return (1, 0, s)


def canonical_uid_set(values: Iterable[str]) -> str:
    toks = set()
    for value in values:
        for token in re.split(r"[|,;]", clean(value)):
            token = clean(token)
            if token:
                toks.add(token)
    return "|".join(sorted(toks, key=natural_key))


def uid_count(value: str) -> int:
    return len([x for x in clean(value).split("|") if x])


def canonical_genotype(value: str, aliases: Optional[Mapping[str, str]] = None) -> str:
    raw = _canonical_genotype(clean(value))
    if not aliases or not raw or raw.startswith("M{"):
        return raw
    return "+".join(sorted(aliases.get(part, part) for part in raw.split("+")))


@lru_cache(maxsize=8192)
def _canonical_genotype(raw: str) -> str:
    # Genotypes recur across cells and evidence channels; cache only immutable
    # text, never caller-owned alias mappings or mutable donor lists.
    if not raw:
        return ""
    # Remove state wrappers used by the reconciliation layer.
    m = re.fullmatch(r"(?:D|T|UNKNOWN_SINGLE_CELL)\[(.*)\]", raw)
    if m:
        raw = m.group(1)
    if raw.startswith("M{"):
        return raw
    parts = [clean(x) for x in raw.replace("x", "+").split("+")]
    parts = [x for x in parts if x]
    return "+".join(sorted(parts))


def donor_components(genotype: str) -> List[str]:
    g = canonical_genotype(genotype)
    if not g or g.startswith("M{"):
        return []
    return [x for x in g.split("+") if x]


def reconciliation_action_class(value: object) -> str:
    """Return NO_CHANGE, CHANGE, REVIEW, or UNKNOWN for a cell action."""
    return RECONCILIATION_ACTION_CLASS.get(clean(value).upper(), "UNKNOWN")


def _first_canonical_genotype(*values: object) -> str:
    for value in values:
        genotype = canonical_genotype(value)
        if genotype:
            return genotype
    return ""


def _explicit_bool(value: object) -> Optional[bool]:
    """Parse an explicit application flag without treating missing as false."""
    token = clean(value).upper()
    if token in {"1", "TRUE", "YES", "Y"}:
        return True
    if token in {"0", "FALSE", "NO", "N"}:
        return False
    return None


def _review_dispositions(row: Mapping[str, object]) -> Tuple[str, str]:
    cell = clean(row.get("cell_review_disposition")).upper()
    event = clean(row.get("event_review_disposition")).upper()
    scope = clean(row.get("review_record_scope")).upper()
    disposition = clean(row.get("review_disposition")).upper()
    if scope == "CELL" and not cell:
        cell = disposition
    elif scope == "EVENT" and not event:
        event = disposition
    return cell, event


def has_real_cell_change_proposal(row: Mapping[str, object]) -> bool:
    """Return whether a distinct identity has a cell-level decision attached.

    A conflict is a decision even when no change was applied. Event nominations
    alone are context; they cannot turn every event member into a held cell.
    Same-identity unresolved decisions are handled separately by the finalizer.
    """
    current = _first_canonical_genotype(
        row.get("comparison_current_assignment", ""),
        row.get("current_assignment", ""),
        row.get("refined_assignment", ""),
        row.get("demux_original_assignment", ""))
    proposal = _first_canonical_genotype(
        row.get("nominated_proposal", ""),
        row.get("proposed_assignment", ""))
    preliminary = canonical_genotype(
        row.get("preliminary_reconciled_assignment", ""))
    action = (clean(row.get("preliminary_reconciliation_action"))
              or clean(row.get("reconciliation_final_action"))).upper()
    cell_disposition, _ = _review_dispositions(row)
    selected = (preliminary and preliminary != current) or (
        _explicit_bool(row.get("preliminary_action_applied")) is True)
    return bool(
        current and proposal and proposal != current
        and (cell_disposition in {
            "ACCEPT_PROPOSAL", "KEEP_CURRENT", "LEAVE_UNRESOLVED", "PENDING"}
             or reconciliation_action_class(action) in {"CHANGE", "REVIEW", "OCCUPANCY"}
             or (not action and selected)))


def _assay_evidence_state(row: Mapping[str, object], assay: str) -> str:
    """Normalize already-evaluated predicates; do not invent numeric cutoffs."""
    raw_explicit = str(row.get(assay + "_identity_evidence_state", "") or "").strip().upper()
    if raw_explicit == "UNAVAILABLE":
        return "MISSING"
    explicit = clean(raw_explicit).upper()
    if explicit:
        allowed = {
            "STRONG_PROPOSAL", "STRONG_CURRENT", "WEAK_PROPOSAL",
            "WEAK_CURRENT", "INSUFFICIENT", "MISSING", "NOT_REQUESTED",
            "MODEL_FAILED", "NO_ADEQUATE_FIT", "INFORMATIVE_AMBIGUOUS", "UNKNOWN"}
        return explicit if explicit in allowed else "UNKNOWN"
    field = ("nuclear_reconciliation_status" if assay == "rna"
             else "atac_evidence_status")
    token = clean(row.get(field)).upper()
    if token == "NUCLEAR_NONDISCRIMINATING":
        structural = (clean(row.get("candidate_axis_scope_status")).upper()
                      == "INSUFFICIENT_CANDIDATE_SEPARATION"
                      or clean(row.get("candidate_axis_status")).upper()
                      == "INSUFFICIENT_CANDIDATE_SEPARATION"
                      or clean(row.get("comparison_status_legacy")).upper()
                      == "PANEL_NONDISCRIMINATING")
        # Historical NONDISCRIMINATING also represented an informative tie.
        # Without the structural predicate it is not evidence of low coverage.
        return "INSUFFICIENT" if structural else "INFORMATIVE_AMBIGUOUS"
    if token == "ATAC_NONDISCRIMINATING":
        for key in ("atac_delta_ll_vs_current", "atac_delta_ll"):
            delta = _finite_float(row.get(key))
            if math.isfinite(delta):
                return ("WEAK_PROPOSAL" if delta > 0 else
                        "WEAK_CURRENT" if delta < 0 else "INFORMATIVE_AMBIGUOUS")
        return "INFORMATIVE_AMBIGUOUS"
    aliases = {
        "NUCLEAR_SUPPORTS_PROPOSAL": "STRONG_PROPOSAL",
        "NUCLEAR_SUPPORTS_CURRENT": "STRONG_CURRENT",
        "ATAC_SUPPORTS_ALTERNATIVE": "STRONG_PROPOSAL",
        "ATAC_SUPPORTS_PROPOSAL": "STRONG_PROPOSAL",
        "ATAC_SUPPORTS_CURRENT": "STRONG_CURRENT",
        "SUPPORTS_PROPOSAL": "STRONG_PROPOSAL",
        "SUPPORTS_ALTERNATIVE": "STRONG_PROPOSAL",
        "SUPPORTS_CURRENT": "STRONG_CURRENT",
        "NUCLEAR_WEAK_PROPOSAL": "WEAK_PROPOSAL",
        "NUCLEAR_WEAK_CURRENT": "WEAK_CURRENT",
        "ATAC_WEAK_PROPOSAL": "WEAK_PROPOSAL",
        "ATAC_WEAK_ALTERNATIVE": "WEAK_PROPOSAL",
        "ATAC_WEAK_CURRENT": "WEAK_CURRENT",
        "NUCLEAR_INSUFFICIENT": "INSUFFICIENT",
        "NUCLEAR_LOW_INFORMATION": "INSUFFICIENT",
        "NUCLEAR_PAIR_INADEQUATE": "INSUFFICIENT",
        "ATAC_INSUFFICIENT": "INSUFFICIENT",
        "INSUFFICIENT": "INSUFFICIENT",
        "NUCLEAR_UNAVAILABLE": "MISSING",
        "ATAC_UNAVAILABLE": "MISSING",
        "MISSING": "MISSING", "UNAVAILABLE": "MISSING",
        "NUCLEAR_NOT_APPLICABLE": "NOT_REQUESTED",
        "ATAC_NOT_REQUESTED": "NOT_REQUESTED",
        "NUCLEAR_UNSTABLE": "MODEL_FAILED",
        "NUCLEAR_PAIR_DOES_NOT_MATCH_CURRENT_COMPARISON": "MODEL_FAILED",
        "NUCLEAR_OUTSIDE_PAIR_CONTRACT": "MODEL_FAILED",
        "NUCLEAR_MODEL_FAILED": "MODEL_FAILED",
        "ATAC_MODEL_FAILED": "MODEL_FAILED",
        "MODEL_FAILED": "MODEL_FAILED",
        "NUCLEAR_NO_ADEQUATE_FIT": "NO_ADEQUATE_FIT",
        "ATAC_NO_ADEQUATE_FIT": "NO_ADEQUATE_FIT",
        "NO_ADEQUATE_FIT": "NO_ADEQUATE_FIT",
        "INFORMATIVE_AMBIGUOUS": "INFORMATIVE_AMBIGUOUS",
    }
    return aliases.get(token, "UNKNOWN" if token else "MISSING")


def derive_assay_adjudication(
        row: Mapping[str, object], evidence_mode: str = "rna") -> Dict[str, str]:
    """Apply symmetric qualitative evidence predicates for one exact pair.

    Strength is supplied by the assay producer, with its own declared policy.
    Missing, low information, failed evaluation and inadequate fit retain
    different states. This function never pools likelihoods or axis values.
    """
    states = {"rna": _assay_evidence_state(row, "rna")}
    if evidence_mode == "rna-atac":
        states["atac"] = _assay_evidence_state(row, "atac")
    labels = {"rna": "RNA", "atac": "ATAC"}
    limitations = []
    for assay, state in states.items():
        description = {
            "INSUFFICIENT": "has insufficient distinguishing information",
            "MISSING": "comparison is unavailable",
            "NOT_REQUESTED": "comparison was not requested",
            "MODEL_FAILED": "comparison failed or is incompatible",
            "NO_ADEQUATE_FIT": "has no adequate tested fit",
            "UNKNOWN": "evidence state is unrecognized",
            "INFORMATIVE_AMBIGUOUS": "has informative but directionally ambiguous evidence",
        }.get(state)
        if description:
            limitations.append(labels[assay] + " " + description)
    strong = {state[len("STRONG_"):] for state in states.values()
              if state.startswith("STRONG_")}
    weak = {state[len("WEAK_"):] for state in states.values()
            if state.startswith("WEAK_")}
    target = "NONE"
    if _explicit_bool(row.get("assay_candidate_ambiguity")) is True:
        limitations.append("ASSAY_CANDIDATES_TIED")
    if _explicit_bool(row.get("assay_nomination_conflict")) is True:
        limitations.append("ASSAYS_PREFER_DIFFERENT_CANDIDATES")
    # The native producer compares all credible donor alternatives to current.
    # A raw winning label or tie is useful provenance, never an assay vote.
    donor_status = clean(row.get("donor_challenger_status")).upper()
    direct_status = clean(row.get("direct_comparison_status"))
    direct = direct_release_endpoint(row)
    if direct_status:
        warning = clean(row.get("direct_comparison_warning"))
        if warning and warning != "NONE":
            limitations.append(warning)
    if direct:
        target = direct
        reason = "Direct comparisons against the credible donor alternatives support the " + target.lower() + " identity"
    elif direct_status == "CONFLICT" and _direct_scope_matches(row):
        reason = "Direct comparisons contain conflicting donor evidence"
    elif direct_status == "SUPPORTED" and _direct_scope_matches(row):
        winner = _donor_identity(clean(row.get("direct_comparison_winner")))
        current, _ = _release_comparison(row)
        if DEMUX_BASELINE_RETENTION in warning.split("|") and winner != _donor_identity(current):
            reason = "The verified demux baseline differs from the current donor"
        elif _mt_opposes_single_donor(row, winner):
            reason = "Mitochondrial evidence conflicts with the directly supported donor"
        else:
            reason = measured_endpoint_block(row, winner) or f"No verified release endpoint for {winner}"
    elif donor_status:
        if donor_status in {"CURRENT_SUPPORTED", "PROPOSAL_SUPPORTED"}:
            target = "CURRENT" if donor_status == "CURRENT_SUPPORTED" else "PROPOSAL"
            reason = "Direct donor evidence supports the " + target.lower() + " identity"
        elif donor_status == "CONFLICT":
            if direct_status == "INSUFFICIENT" and _direct_scope_matches(row):
                reason = "Final donor comparisons found no decisive winner"
            elif direct_status and _explicit_bool(row.get("direct_comparison_complete")) is False:
                reason = ("Final comparison has no supported biological donor endpoint"
                          if "ONLY_NONBIOLOGICAL_ENDPOINTS_REMAIN" in warning.split("|")
                          else "Final donor comparisons are incomplete")
            else:
                reason = "Earlier donor challenge found conflicting evidence"
        elif donor_status == "INSUFFICIENT":
            reason = "No donor identity has adequate support"
        else:
            reason = "Unrecognized donor comparison status"
    elif len(strong) > 1:
        reason = "RNA and ATAC disagree"
    elif any(state in {"MODEL_FAILED", "NO_ADEQUATE_FIT", "INFORMATIVE_AMBIGUOUS", "UNKNOWN"}
             for state in states.values()):
        reason = "; ".join(limitations)
    elif len(strong) == 1:
        supported = next(iter(strong))
        if weak - {supported}:
            reason = "Informative RNA and ATAC evidence oppose one another"
        else:
            target = supported
            reason = "Direct assay evidence supports the " + (
                "proposed" if target == "PROPOSAL" else "current") + " identity"
    else:
        reason = ("RNA and ATAC evidence are insufficient" if len(states) == 2
                  else "RNA evidence is insufficient")
    if target != "NONE" and direct_status and not direct:
        current, proposal = _release_comparison(row)
        donor = _donor_identity(current if target == "CURRENT" else proposal)
        flags = clean(row.get("direct_comparison_warning")).split("|")
        remaining = _comparison_identities(clean(row.get("direct_comparison_remaining")))
        if direct_status == "INSUFFICIENT" and _direct_scope_matches(row) and donor not in remaining:
            target = "NONE"
            reason = f"Direct comparisons rule out {donor} without establishing a unique donor"
        elif "NOMINATED_DONOR_COMPARISONS" in flags:
            incumbent = (canonical_genotype(row.get("incumbent_population_genotype"))
                         or retention_incumbent(row)[0])
            if _donor_identity(incumbent) != donor:
                target = "NONE"
                reason = f"The nominated comparisons do not support replacing {incumbent} with {donor}"
            elif "QUALIFIED_RETAINED_DONOR_OPPOSITION" in flags:
                target = "NONE"
                reason = "A surviving directly measured challenger opposes the retained donor"
    return {
        "supported_assignment": target,
        "status": "SUPPORTED" if target != "NONE" else "UNRESOLVED",
        "reason": reason,
        "limitations": "; ".join(limitations) or "NONE",
        "rna_identity_evidence_state": states["rna"],
        "atac_identity_evidence_state": states.get("atac", "NOT_REQUESTED"),
    }


def _finite_float(value: object) -> float:
    try:
        parsed = float(clean(value))
        return parsed if math.isfinite(parsed) else math.nan
    except (TypeError, ValueError):
        return math.nan


def _reason_tokens(value: object) -> Set[str]:
    return {
        clean(token).upper()
        for token in re.split(r"[,;]", clean(value))
        if clean(token)
    }


def _three_state_review_reason(row: Mapping[str, object], evidence_mode: str) -> Tuple[str, List[str]]:
    """Interpret only evidence relevant to the exact current/proposed contrast."""
    reasons: List[str] = []
    mito = clean(row.get("mitochondrial_evidence_status")).upper()
    adjudication = derive_assay_adjudication(row, evidence_mode)
    if adjudication["status"] != "SUPPORTED":
        reasons.append(adjudication["reason"])
    elif adjudication["supported_assignment"] != "PROPOSAL":
        reasons.append("Direct evidence supports the current identity")

    decision_tokens = (
        _reason_tokens(row.get("preliminary_decision_reason_codes", ""))
        | _reason_tokens(row.get("decision_reason_codes", "")))
    mt_current_is_explicitly_nondecisional = (
        "MITOCHONDRIA_SUPPORT_DISJOINT_CURRENT_LINE_COMPONENT_NONDECISIONAL"
        in decision_tokens)
    proposal = _first_canonical_genotype(
        row.get("nominated_proposal", ""), row.get("proposed_assignment", ""))
    # MT can verify a proposed singlet. A composite nuclear identity can carry
    # one distinguishable component or a disjoint current-line haplotype; that
    # is not a general fusion veto and must not decide its nuclear genotype.
    mt_identity_veto_applicable = len(donor_components(proposal)) == 1
    if (mt_identity_veto_applicable and mito in {
            "SUPPORTS_CURRENT", "CONTRADICTS", "CONTRADICTS_ALTERNATIVE",
            "MITO_SUPPORTS_CURRENT", "MITO_CONTRADICTS"}
            and not mt_current_is_explicitly_nondecisional):
        reasons.append("Mitochondrial evidence conflicts")

    frozen = _finite_float(
        row.get("ambient_frozen_proposal_minus_current_c"))
    refitted = _finite_float(row.get("ambient_matched_refit_proposal_minus_current_c"))
    if (not direct_release_endpoint(row) and math.isfinite(frozen) and math.isfinite(refitted)
            and frozen != 0 and refitted != 0
            and (frozen < 0) != (refitted < 0)):
        reasons.append("Ambient correction changes the result")

    reasons = list(dict.fromkeys(reasons))
    if len(reasons) > 1:
        return "Multiple evidence sources conflict", reasons
    if reasons:
        return reasons[0], reasons
    return "", []


def measured_doublet_proposal(current, proposal, occupancy, physical, adjudication):
    """A pair can identify this droplet only if its donor contrast also wins."""
    if physical != "TECHNICAL_MULTIPLET" or not current or not proposal or current == proposal:
        return False
    from occupancy_empirical import EMPIRICAL_DOUBLET
    parts = donor_components(proposal)
    return (occupancy == EMPIRICAL_DOUBLET and len(parts) == 2 and parts[0] != parts[1]
            and adjudication["supported_assignment"] == "PROPOSAL")


def confirmed_doublet_proposal(row, evidence_mode):
    if row.get("capture_ploidy_context") != "DIPLOID_ONLY":
        return ""
    from occupancy_empirical import EMPIRICAL_DOUBLET
    current, proposal = _release_comparison(row)
    adjudication = derive_assay_adjudication(row, evidence_mode)
    if (row.get("current_occupancy_status") == EMPIRICAL_DOUBLET
            and row.get("current_physical_state") == "TECHNICAL_MULTIPLET"
            and len(set(donor_components(current))) == len(donor_components(current)) == 2
            and adjudication["supported_assignment"] == "CURRENT"):
        return current
    action = clean(row.get("final_action")) or clean(row.get("preliminary_reconciliation_action"))
    occupancy = clean(row.get("occupancy_resolution_status")) or clean(row.get("occupancy_evidence_status"))
    if (action == EMPIRICAL_DOUBLET_ACTION and measured_doublet_proposal(
            current, proposal, occupancy, row.get("proposed_physical_state"), adjudication)):
        return proposal
    return ""


def published_nn_confidence(manifest):
    """Use the recorded cutoff, including releases that recorded only the default policy digest."""
    confidence = manifest.get("origin_nn_reference_confidence")
    if confidence is None:
        policy = manifest.get("decision_thresholds") or {}
        if not policy and manifest.get("policy_sha256") == DEFAULT_IDENTITY_POLICY_SHA256:
            policy = DEFAULT_IDENTITY_POLICY
        confidence = policy.get("nn_homotypic_prob_tet")
    return ffloat(confidence)


def nn_supported_ploidy(source, confidence):
    from identity_assay_evidence import nn_pass
    from occupancy_population import nn_call_agrees
    score = ffloat(source.get("nn_prob_tetraploid"))
    if (not nn_pass(source.get("nn_qc_pass")) or not nn_call_agrees(source.get("nn_ploidy_call"), score)
            or not 0.5 < confidence <= 1):
        return "UNRESOLVED"
    return "TETRAPLOID" if confidence <= score <= 1 else "UNRESOLVED"


def _release_comparison(row):
    current = _first_canonical_genotype(row.get("comparison_current_assignment"), row.get("current_assignment"),
                                        row.get("current_refined_assignment"), row.get("refined_assignment"),
                                        row.get("demux_original_assignment"), row.get("original_demux_assignment"))
    # An explicitly empty source nomination stays empty after a ploidy rewrite.
    proposal = _first_canonical_genotype(row.get("nominated_proposal", row.get("proposed_assignment")),
                                         row.get("proposed_donor_genotype"))
    return current, proposal


RETENTION_FIELDS = ("retention_incumbent_assignment", "retention_incumbent_donor")
POPULATION_RELEASE_FIELDS = (
    *(endpoint + "_population_" + field
      for endpoint in ("current", "proposal", "incumbent", "measured")
      for field in ("genotype", "support_cells")),
    "unexpected_line_event_min_cells", "unexpected_line_autoapply_min_cells",
    "population_gate_reason",
)
POPULATION_MASS_REASONS = frozenset({
    "ALTERNATIVE_LINE_BELOW_EVENT_MASS_THRESHOLD",
    "ALTERNATIVE_LINE_BELOW_AUTOAPPLY_MASS_THRESHOLD",
})
LEGACY_REVIEW_ROLLBACK_SCHEMA = "identity_reconciliation_final_v17_measured_required_donor_comparisons"


def retention_incumbent(row):
    """Exact production spelling and released donor to retain if adjudication holds."""
    prior = canonical_genotype(row.get(RETENTION_FIELDS[0]))
    if prior:
        return prior, canonical_genotype(row.get(RETENTION_FIELDS[1])) or prior
    current, _ = _release_comparison(row)
    preliminary = canonical_genotype(row.get("preliminary_reconciled_assignment"))
    final = preliminary if preliminary and _explicit_bool(row.get("preliminary_action_applied")) is True else current
    return final, _donor_identity(final)


def published_retention_incumbent(row, schema=None):
    """Bind the next hold to the published assignment before overwriting its history."""
    final = canonical_genotype(row.get("final_assignment"))
    donor = canonical_genotype(row.get("released_donor_identity"))
    ready = (row.get("downstream_release_status") or row.get("downstream_eligibility")) == "READY"
    if not ready or not final or not donor:
        return retention_incumbent(row)
    # v17 emitted the original comparison endpoint when it opened a review, even
    # if the preceding release had already applied a supported correction. Both
    # sides of this historical transition are recorded in the signed source row.
    if ((schema or row.get("final_schema_version")) == LEGACY_REVIEW_ROLLBACK_SCHEMA
            and row.get("donor_release_basis") == "RETAINED_CURRENT_WITH_REVIEW"
            and row.get("assignment_status") == ASSIGNMENT_STATUS_REVIEW
            and row.get("predecessor_downstream_release_status") == "READY"
            and row.get("predecessor_assignment_status") in {ASSIGNMENT_STATUS_FINE, ASSIGNMENT_STATUS_APPLIED}
            and final == canonical_genotype(row.get("current_assignment"))):
        prior_final = canonical_genotype(row.get("predecessor_final_assignment"))
        prior_donor = canonical_genotype(row.get("predecessor_released_donor_identity"))
        if prior_final and prior_donor and _donor_identity(prior_final) == _donor_identity(prior_donor):
            return prior_final, prior_donor
    return final, donor


def release_masks_single_uid(row):
    """An unresolved retained copy-state spelling cannot identify a biological line."""
    final = canonical_genotype(row.get("final_assignment"))
    released = canonical_genotype(row.get("released_donor_identity"))
    if row.get("downstream_release_status") == RULED_OUT_DONOR_RELEASE:
        return True
    if row.get("downstream_release_status") != "READY" or not released:
        return False
    if final != released:
        return True
    if row.get("donor_release_basis") not in {"RETAINED_CURRENT_WITH_REVIEW", "RETAINED_CURRENT_PENDING_APPLICATION"}:
        return False
    # A repeated-donor spelling or a retained correction to the original
    # endpoint is not a fresh line/UID call when its ploidy is unresolved.
    current, _ = _release_comparison(row)
    repeated = final != _donor_identity(final)
    return (repeated or final != current) and row.get("reconciled_biological_ploidy") not in {"DIPLOID", "TETRAPLOID"}


def release_endpoint(row, final):
    """Identify the measured endpoint even when a copy-state call turns A into A+A."""
    current, proposal = _release_comparison(row)
    final = canonical_genotype(final)
    for name, genotype in (("CURRENT", current), ("PROPOSAL", proposal)):
        if final and final == genotype:
            return name
    components = set(donor_components(final))
    if len(components) == 1:
        for name, genotype in (("CURRENT", current), ("PROPOSAL", proposal)):
            if components == set(donor_components(genotype)):
                return name
    bound = canonical_genotype(row.get("measured_endpoint_genotype"))
    if bound and bound == _donor_identity(final) and bound == _donor_identity(clean(row.get("direct_comparison_winner"))):
        return "MEASURED"
    return ""


@lru_cache(maxsize=512)
def _capture_genotypes(text):
    return frozenset(g for item in text.split("|") if (g := canonical_genotype(item)))


@lru_cache(maxsize=512)
def _capture_parent_donors(roster):
    return frozenset(d for g in _capture_genotypes(roster) for d in donor_components(g))


def _population_gate_reason(row, endpoint, genotype):
    """Check a distinct donor correction against the exact line in this capture."""
    roster = clean(row.get("capture_expected_genotypes"))
    genotype = canonical_genotype(genotype)
    parts = donor_components(genotype)
    if genotype in _capture_genotypes(roster) or (len(parts) == 1 and parts[0] in _capture_parent_donors(roster)):
        return ""
    unavailable = "ALTERNATIVE_LINE_POPULATION_EVIDENCE_UNAVAILABLE"
    if not roster or not parts or genotype != canonical_genotype(row.get(endpoint + "_population_genotype")):
        return unavailable
    numbers = [clean(row.get(name)) for name in (
        endpoint + "_population_support_cells", "unexpected_line_event_min_cells", "unexpected_line_autoapply_min_cells")]
    if not all(re.fullmatch(r"[0-9]+", value) for value in numbers):
        return unavailable
    mass, event_min, apply_min = map(int, numbers)
    if event_min < 1 or apply_min < event_min:
        return unavailable
    if mass < event_min:
        return "ALTERNATIVE_LINE_BELOW_EVENT_MASS_THRESHOLD"
    if mass < apply_min:
        return "ALTERNATIVE_LINE_BELOW_AUTOAPPLY_MASS_THRESHOLD"
    return ""


@lru_cache(maxsize=8192)
def _donor_identity(value):
    components = donor_components(value)
    if components and len(set(components)) == 1:
        return components[0]
    return "+".join(components)


@lru_cache(maxsize=2048)
def _comparison_identities(text):
    return frozenset(_donor_identity(g) for g in _capture_genotypes(text))


@lru_cache(maxsize=512)
def _diploid_capture_rivals(roster):
    required = set(_comparison_identities(roster))
    # A+B need never have been made as a fusion for two loaded diploids
    # to contribute to one droplet. Coverage of these challengers applies to
    # a new positive diploid claim, not to a supported donor contrast.
    from itertools import combinations
    singles = sorted(d for d in _capture_genotypes(roster) if len(donor_components(d)) == 1)
    required.update("+".join(pair) for pair in combinations(singles, 2))
    return frozenset(required)


def _diploid_pair_coverage(row, tested):
    return (row.get("capture_ploidy_context") != "DIPLOID_ONLY"
            or _diploid_capture_rivals(clean(row.get("capture_expected_genotypes"))).issubset(tested))


def _direct_scope_matches(row):
    if _explicit_bool(row.get("direct_comparison_complete")) is not True:
        return False
    context = row.get("capture_ploidy_context")
    roster = clean(row.get("capture_expected_genotypes"))
    if not roster or context not in {"DIPLOID_ONLY", "TETRAPLOID_POSSIBLE"}:
        return False
    current, proposal = _release_comparison(row)
    tested = _comparison_identities(clean(row.get("direct_comparison_tested")))
    endpoints = {_donor_identity(g) for g in (current, proposal) if g}
    reference = _donor_identity(clean(row.get("direct_score_reference")))
    if "NOMINATED_DONOR_COMPARISONS" in clean(row.get("direct_comparison_warning")).split("|"):
        # The signed assessment checked the actual nominations for this cell. A
        # replay may have changed its released donor since the score axis was made.
        incumbent = _donor_identity(clean(row.get("incumbent_population_genotype")) or
                                    clean(row.get(RETENTION_FIELDS[0])) or clean(row.get("final_assignment")) or
                                    clean(row.get("assessment_final_assignment")) or current)
        return bool(reference and len(tested) >= 2 and incumbent in tested)
    named = {_donor_identity(clean(row.get(k))) for k in ("rna_best_identity", "atac_best_identity")}
    return (reference in endpoints and len(tested) >= 2 and endpoints.issubset(tested) and (named - {""}).issubset(tested)
            and _comparison_identities(roster).issubset(tested))


def historical_donor_ruled_out(row, retained):
    """Identify a measured loss of the specific historical donor on an unresolved comparison."""
    from identity_assay_evidence import _genotype_expectation_key as composition
    if row.get("direct_comparison_status") not in {"INSUFFICIENT", "CONFLICT"} or not _direct_scope_matches(row):
        return False
    donor = composition(clean(retained))
    tested = {composition(g) for g in _capture_genotypes(clean(row.get("direct_comparison_tested")))}
    survivors = {composition(g) for g in _capture_genotypes(clean(row.get("direct_comparison_remaining")))}
    if not donor or not (survivors - {()}) or not survivors <= tested or donor not in tested - survivors:
        return False
    try:
        trace = json.loads(clean(row.get("direct_comparison_trace")) or "null")
    except ValueError:
        return False
    if not isinstance(trace, dict) or not isinstance(trace.get("pairs"), list):
        return False
    if composition(clean(trace.get("eliminated_retained_donor"))) == donor:
        return True
    for pair in trace.get("pairs", ()):
        if not isinstance(pair, dict) or not isinstance(pair.get("assays"), dict):
            continue
        side = pair.get("winner")
        loser = {"LEFT": "right", "RIGHT": "left"}.get(side)
        if not loser or composition(clean(pair.get(loser))) != donor:
            continue
        victor = composition(clean(pair.get(side.lower())))
        # The scorer also exposes provisional raw-only wins. They cannot
        # eliminate a donor. Its decisive pairs have a qualified native fit
        # or agreement from an ambient-adjusted axis in the winning direction.
        if (victor and victor in tested - {donor} and any(
                grade.get("native") == "STRONG_" + side
                or grade.get("adjusted") in {strength + "_" + side for strength in ("WEAK", "STABLE", "QUALIFIED")}
                for grade in pair["assays"].values() if isinstance(grade, dict))):
            return True
    # Earlier traces stored at most two contrasts. In the original explicit
    # exclusion case the earlier supported endpoint and the measured reference
    # were both this donor, and the completed graph eliminated it.
    current, proposal = _release_comparison(row)
    prior_choice = {"CURRENT_SUPPORTED": current, "PROPOSAL_SUPPORTED": proposal}.get(
        clean(row.get("donor_challenger_status")), "")
    return (row.get("direct_comparison_status") == "INSUFFICIENT"
            and trace.get("reason") == "NO_DECISIVE_DONOR_COMPARISON"
            and composition(clean(row.get("direct_score_reference"))) == donor
            and composition(prior_choice) == donor)


def _mt_opposes_single_donor(row, donor):
    if len(donor_components(donor)) != 1:
        return False
    current, proposal = _release_comparison(row)
    if _donor_identity(current) == _donor_identity(proposal):
        return False
    status = clean(row.get("mitochondrial_evidence_status")).upper()
    if donor == _donor_identity(current):
        if status == "CONTRADICTS_ALTERNATIVE" and row.get("mitochondrial_resolution_status") == "MT_HAPLOTYPE_RESOLVED":
            # In the resolved all-donor singlet test the winner was neither
            # the proposed nor the single current donor.
            return True
        return status in {"SUPPORTS_ALTERNATIVE", "SUPPORTS_PROPOSAL"} and donor not in donor_components(proposal)
    return donor == _donor_identity(proposal) and status in {
        "SUPPORTS_CURRENT", "CONTRADICTS", "CONTRADICTS_ALTERNATIVE", "MITO_SUPPORTS_CURRENT", "MITO_CONTRADICTS"}


def measured_endpoint_block(row, winner):
    """Eligibility of a positive donor winner outside the two original endpoints.

    The direct producer's nomination-scoped tournament can only return a
    nominated contender or the incumbent. A survivor by elimination has no
    winning trace. A same-donor repeated spelling does not determine copy state.
    """
    if not winner or winner != canonical_genotype(row.get("measured_endpoint_genotype")):
        return "The measured donor winner lacks matching release metadata"
    if not re.fullmatch(r"[0-9a-f]{64}", clean(row.get("measured_endpoint_source_key"))):
        return "The measured donor lacks a verified input generation"
    warnings = clean(row.get("direct_comparison_warning")).split("|")
    if DEMUX_BASELINE_RETENTION in warnings:
        return "Demux retention cannot support a different donor"
    named = {_donor_identity(clean(row.get(f))) for f in ("rna_best_identity", "atac_best_identity")}
    if "NOMINATED_DONOR_COMPARISONS" in warnings:
        # On legacy positive results, only a non-incumbent nominee could earn
        # this opposition flag by directly defeating the retained donor.
        nominated = ("DIRECT_WINNER_ASSAY_NOMINATED" in warnings
                     or "QUALIFIED_RETAINED_DONOR_OPPOSITION" in warnings)
    else:
        nominated = winner in named
    if not nominated:
        return "The measured donor winner has no recorded nomination"
    if winner not in _comparison_identities(clean(row.get("direct_comparison_tested"))):
        return "The measured donor winner is outside the tested donor set"
    try:
        trace = json.loads(row.get("direct_comparison_trace") or "null")
        pairs = trace["pairs"]
        if not pairs or trace["reason"] not in {"DIRECT_DONOR_WINNER", "DIRECT_DIPLOID_CONTROLS"}:
            return "The measured donor lacks an affirmative winning comparison"
        for pair in pairs:
            side, assays = pair["winner"], pair["assays"]
            if (side not in {"LEFT", "RIGHT"} or not assays
                    or _donor_identity(pair[side.lower()]) != winner):
                return "The measured donor lacks an affirmative winning comparison"
            strong = any(g.get("native") == "STRONG_" + side or
                         g.get("raw") == g.get("adjusted") == "QUALIFIED_" + side for g in assays.values())
            raw_stable = {"STABLE_" + side, "QUALIFIED_" + side}
            corroborated = (set(assays) == {"rna", "atac"}
                            and all(g.get("raw") in raw_stable for g in assays.values())
                            and any(g.get("adjusted") in raw_stable | {"WEAK_" + side} for g in assays.values()))
            if not strong and not corroborated:
                return "The measured donor lacks affirmative assay support for its winning comparison"
    except (ValueError, TypeError, KeyError, AttributeError):
        return "The measured donor lacks a valid winning comparison"
    parts = donor_components(winner)
    admissibility = row.get("measured_endpoint_admissibility")
    if len(parts) == 1 and admissibility == "SINGLET_IDENTITY_CANDIDATE":
        mt = row.get("measured_endpoint_mt_status")
        if mt == "CONTRADICTS":
            return "Mitochondrial evidence conflicts with the directly supported donor"
        if mt not in {"SUPPORTS", "NO_DECISIVE_COMPARISON", "NOT_REQUESTED"}:
            return "Requested mitochondrial comparison for the measured donor is unavailable"
    elif len(parts) == 2 and admissibility == "BIOLOGICAL_SINGLE_CELL_ALLOWED":
        if row.get("capture_ploidy_context") == "DIPLOID_ONLY":
            return "A measured donor mixture in a diploid-only capture needs matching occupancy evidence"
        if row.get("measured_endpoint_mt_status") != "NOT_APPLICABLE":
            return "Mitochondrial evidence scope does not match the measured donor pair"
    else:
        return "The measured donor lacks a biologically admissible endpoint"
    species = row.get("measured_endpoint_species_status")
    if species == "CONTRADICTS":
        return "SPECIES_CONTRADICTS_MEASURED_DONOR"
    if species not in {"SUPPORTS", "PARTIAL", "UNINFORMATIVE"}:
        return "Species evidence for the measured donor is unavailable"
    return ""


def direct_release_endpoint(row):
    """Map a fully measured winner to the endpoint with matching release metadata."""
    if row.get("direct_comparison_status") != "SUPPORTED" or not _direct_scope_matches(row):
        return ""
    winner = _donor_identity(clean(row.get("direct_comparison_winner")))
    remaining = _comparison_identities(clean(row.get("direct_comparison_remaining")))
    if not winner or remaining != {winner} or _mt_opposes_single_donor(row, winner):
        return ""
    current, proposal = _release_comparison(row)
    if _donor_identity(current) == winner:
        return "CURRENT"
    if DEMUX_BASELINE_RETENTION in clean(row.get("direct_comparison_warning")).split("|"):
        return ""
    if _donor_identity(proposal) == winner:
        return "PROPOSAL"
    return "" if measured_endpoint_block(row, winner) else "MEASURED"


def _shared_donor_ploidy(row):
    """Assign copy state alone when every still-credible measured identity implies it."""
    if row.get("direct_comparison_status") not in {"CONFLICT", "INSUFFICIENT"} or not _direct_scope_matches(row):
        return ""
    remaining = _comparison_identities(clean(row.get("direct_comparison_remaining")))
    tested = _comparison_identities(clean(row.get("direct_comparison_tested")))
    if (len(remaining) < 2 or not remaining.issubset(tested)
            or row.get("direct_comparison_status") == "INSUFFICIENT" and remaining == tested):
        return ""
    if (_review_dispositions(row)[0] in {"PENDING", "LEAVE_UNRESOLVED", "ACCEPT_PROPOSAL", "KEEP_CURRENT"}
            or not _release_comparison(row)[0]):
        return ""
    if (row.get("capture_ploidy_context") == "DIPLOID_ONLY"
            and "TECHNICAL_MULTIPLET" in (row.get("current_physical_state"), row.get("proposed_physical_state"))):
        return ""
    roster = clean(row.get("capture_expected_genotypes"))
    expected = _capture_genotypes(roster)
    nn_tet = row.get("nn_supported_ploidy") == "TETRAPLOID"
    tested_pairs = [donor_components(g) for g in tested if "+" in g]
    states = set()
    for donor in remaining:
        parts = donor_components(donor)
        if len(parts) == 2 and donor in expected and row["capture_ploidy_context"] == "TETRAPLOID_POSSIBLE":
            states.add("TETRAPLOID")
        elif (len(parts) == 1 and donor in expected and donor + "+" + donor not in expected and not nn_tet
              and _explicit_bool(row.get("explicit_multiplet_evidence")) is False
              and any(donor in pair for pair in tested_pairs) and _diploid_pair_coverage(row, tested)):
            states.add("DIPLOID")
        else:
            return ""
    return next(iter(states)) if len(states) == 1 else ""


def direct_diploid_origin(row):
    """Interpret the saved, donor-specific culture roster for a newly supported diploid."""
    from occupancy_diploid_origin import classify_origin
    route = row.get("culture_origin_context")
    return classify_origin({
        "explicit_diploid_input_recorded": route in {"EXPLICIT_DIPLOID_INPUT", "BOTH_EXPLICIT_AND_FUSION_PARENT"},
        "fusion_parent_input_recorded": route in {"FUSION_PARENT_INPUT", "BOTH_EXPLICIT_AND_FUSION_PARENT"},
        "culture_metadata_status": row.get("culture_metadata_status"),
    }, diploid_supported=True)


def _copy_change_held(row):
    if _review_dispositions(row)[0] in {"KEEP_CURRENT", "ACCEPT_PROPOSAL"}:
        return True
    mode = clean(row.get("application_mode")).upper().replace("-", "_")
    return (mode in {"REVIEW_ONLY", "NO_AUTO_APPLY", "HOLD", "DISABLED"}
            or (not mode and _explicit_bool(row.get("auto_apply")) is False))


def _inferred_residual_diploid(row, donor, expected, physical):
    """A single-donor result in a capture where only heterotypic fusion cultures supplied this parent."""
    if (physical != "SINGLE_CELL" or row.get("capture_ploidy_context") != "TETRAPLOID_POSSIBLE"
            or _explicit_bool(row.get("explicit_multiplet_evidence")) is not False
            or row.get("culture_metadata_status") != "AVAILABLE" or clean(row.get("unresolved_capture_inputs")) != "0"
            or row.get("culture_origin_context") != "FUSION_PARENT_INPUT"
            or canonical_genotype(row.get("diploid_origin_donor")) != donor or donor in expected
            or clean(row.get("explicit_diploid_input_uids")) or not clean(row.get("compatible_fusion_uids"))
            or row.get("direct_diploid_comparison") != "PASS" or row.get("direct_comparison_status") != "SUPPORTED"
            or _donor_identity(clean(row.get("direct_comparison_winner"))) != donor
            or DEMUX_BASELINE_RETENTION in clean(row.get("direct_comparison_warning")).split("|")
            or not direct_release_endpoint(row)):
        return False
    allocated = _capture_genotypes(clean(row.get("residual_origin_fusion_genotypes")))
    local = {g for g in expected if donor in donor_components(g)}
    tested = _capture_genotypes(clean(row.get("direct_comparison_tested")))
    return bool(local and local == allocated and local.issubset(tested)
                and all(len(donor_components(g)) == 2 and len(set(donor_components(g))) == 2 for g in local))


def exclusive_mixture_contrasts(donor, tested, pairs, *, primary_trace=False):
    """Check every tested A+B rival for opposition and require one bilateral affirmative win."""
    if not isinstance(pairs, list):
        return False
    rivals = {g for g in tested if len(set(donor_components(g))) == 2 and len(donor_components(g)) == 2
              and donor in donor_components(g)}
    seen = set()
    positive = False
    for pair in pairs:
        if not isinstance(pair, dict):
            return False
        left, right = canonical_genotype(pair.get("left")), canonical_genotype(pair.get("right"))
        if left == donor and right in rivals:
            side, other, rival = "LEFT", "RIGHT", right
        elif right == donor and left in rivals:
            side, other, rival = "RIGHT", "LEFT", left
        elif primary_trace:
            continue
        else:
            return False
        assays = pair.get("assays")
        if (rival in seen or not isinstance(assays, dict) or not assays or set(assays) - {"rna", "atac"}
                or pair.get("winner") not in {side, "NONE"}):
            return False
        seen.add(rival)
        # A strong adjusted fit can oppose the chosen donor even when the
        # ordinary nomination comparison has no qualifying raw support for it.
        if any(not isinstance(g, dict) or not all(isinstance(g.get(k), str) and g[k]
                                               for k in ("raw", "adjusted", "native"))
               or g["adjusted"] in {"STABLE_" + other, "QUALIFIED_" + other}
               or g.get("raw") == "QUALIFIED_" + other or g.get("native") in {
                   "STRONG_" + other, "INFORMATIVE_AMBIGUOUS_ADJUSTED_" + other}
               for g in assays.values()):
            return False
        native = {"NOT_MEASURED", "INSUFFICIENT", "WEAK_" + side, "STRONG_" + side,
                  "INFORMATIVE_AMBIGUOUS_ADJUSTED_" + side}
        if pair["winner"] == side and set(assays) == {"rna", "atac"} and all(
                g.get("raw") in {"QUALIFIED_" + side, "STABLE_" + side}
                and g.get("adjusted") == "QUALIFIED_" + side and g.get("native") in native
                for g in assays.values()):
            positive = True
    return bool(positive and seen == rivals)


def _exclusive_diploid_source_and_mixture_contrast(row, donor, expected, physical):
    """Infer copy state from a documented diploid input and a two-assay single-donor contrast.

    The allele comparison distinguishes A from A+B. The capture workbook supplies
    the copy-state interpretation. Same-donor fusion routes make it inadmissible.
    """
    if (row.get("capture_ploidy_context") != "TETRAPLOID_POSSIBLE" or physical != "SINGLE_CELL"
            or _explicit_bool(row.get("explicit_multiplet_evidence")) is not False
            or row.get("culture_metadata_status") != "AVAILABLE" or clean(row.get("unresolved_capture_inputs")) != "0"
            or row.get("culture_origin_context") != "EXPLICIT_DIPLOID_INPUT"
            or canonical_genotype(row.get("diploid_origin_donor")) != donor
            or not clean(row.get("explicit_diploid_input_uids")) or clean(row.get("compatible_fusion_uids"))
            or {g for g in expected if donor in donor_components(g)} != {donor}
            or _donor_identity(clean(row.get("direct_comparison_winner"))) != donor):
        return False
    flags = set(clean(row.get("direct_comparison_warning")).split("|"))
    if (DEMUX_BASELINE_RETENTION in flags or "DIRECT_WINNER_ASSAY_NOMINATED" not in flags
            or "NOMINATED_DONOR_COMPARISONS" not in flags or not direct_release_endpoint(row)
            or any(f.endswith(("DOSAGE_EQUIVALENT_SCORES_CONFLICT", "SAVED_AND_TARGETED_COMPARISONS_CONFLICT"))
                   for f in flags)):
        return False
    try:
        trace = json.loads(row.get("direct_comparison_trace") or "{}")
    except (TypeError, ValueError):
        return False
    if not isinstance(trace, dict) or trace.get("reason") != "DIRECT_DONOR_WINNER":
        return False
    tested = _capture_genotypes(clean(row.get("direct_comparison_tested")))
    # Older traces can prove the same result only if they include every
    # donor-containing mixture in the complete measured menu.
    proof = trace.get("tested_donor_mixtures", trace.get("pairs"))
    return exclusive_mixture_contrasts(donor, tested, proof, primary_trace="tested_donor_mixtures" not in trace)



def _biological_ploidy(row, final, physical, supported, *, donor_review=False):
    if physical == "TECHNICAL_MULTIPLET":
        return "UNRESOLVED_MULTIPLET", "MEASURED_DIPLOID_DOUBLET"
    if not supported:
        shared = _shared_donor_ploidy(row) if donor_review else ""
        if shared:
            return shared, SHARED_PLOIDY_BASIS
        return "UNRESOLVED", "DONOR_ENDPOINT_UNCONFIRMED"
    components = donor_components(final)
    expected = _capture_genotypes(clean(row.get("capture_expected_genotypes")))
    context = row.get("capture_ploidy_context")
    if context not in {"DIPLOID_ONLY", "TETRAPLOID_POSSIBLE"}:
        return "UNRESOLVED", "CAPTURE_CONTEXT_UNAVAILABLE"
    if not components or not release_endpoint(row, final):
        return "UNRESOLVED", "DONOR_ENDPOINT_UNCONFIRMED"
    if len(components) == 2 and components[0] != components[1]:
        if context == "TETRAPLOID_POSSIBLE" and final in expected:
            return "TETRAPLOID", "DOCUMENTED_FUSION_AND_SUPPORTED_DONORS"
        return "UNRESOLVED", "NO_FUSION_ALLOCATION_FOR_DONOR_PAIR_IN_CAPTURE"
    if len(components) <= 2 and len(set(components)) == 1:
        donor = components[0]
        homotet = donor + "+" + donor
        nn_tet = row.get("nn_supported_ploidy") == "TETRAPLOID"
        if context == "TETRAPLOID_POSSIBLE" and homotet in expected:
            if nn_tet:
                if final != homotet and _copy_change_held(row):
                    return "UNRESOLVED", "COPY_STATE_CHANGE_WITHHELD_BY_APPLICATION_POLICY"
                return "TETRAPLOID", "LOCAL_HOMOTET_AND_TETRAPLOID_NN"
            return "UNRESOLVED", "SAME_DONOR_DIPLOID_AND_HOMOTET_COMPATIBLE"
        if (row.get("diploid_support_basis") == DIPLOID_SOURCE_BASIS
                and canonical_genotype(row.get("diploid_origin_donor")) == donor and not nn_tet):
            if final != donor and _copy_change_held(row):
                return "UNRESOLVED", "COPY_STATE_CHANGE_WITHHELD_BY_APPLICATION_POLICY"
            return "DIPLOID", DIPLOID_SOURCE_BASIS
        if (not nn_tet and donor in expected and row.get("direct_diploid_comparison") == "PASS"
                and canonical_genotype(row.get("diploid_origin_donor")) == donor
                and row.get("culture_origin_context") in {"EXPLICIT_DIPLOID_INPUT", "BOTH_EXPLICIT_AND_FUSION_PARENT"}
                and row.get("culture_metadata_status") == "AVAILABLE" and clean(row.get("explicit_diploid_input_uids"))
                and _explicit_bool(row.get("explicit_multiplet_evidence")) is False
                and release_endpoint(row, final) in {"CURRENT", "PROPOSAL"}
                and row.get("current_physical_state" if release_endpoint(row, final) == "CURRENT"
                            else "proposed_physical_state") != "TECHNICAL_MULTIPLET"
                and ("NOMINATED_DONOR_COMPARISONS" in clean(row.get("direct_comparison_warning")).split("|")
                     or _diploid_pair_coverage(row, _comparison_identities(clean(row.get("direct_comparison_tested")))))
                and _donor_identity(clean(row.get("direct_comparison_winner"))) == donor
                and direct_release_endpoint(row)):
            if final != donor and _copy_change_held(row):
                return "UNRESOLVED", "COPY_STATE_CHANGE_WITHHELD_BY_APPLICATION_POLICY"
            return "DIPLOID", DIRECT_DIPLOID_BASIS
        if not nn_tet and _inferred_residual_diploid(row, donor, expected, physical):
            if final != donor and _copy_change_held(row):
                return "UNRESOLVED", "COPY_STATE_CHANGE_WITHHELD_BY_APPLICATION_POLICY"
            return "DIPLOID", RESIDUAL_DIPLOID_BASIS
        if not nn_tet and _exclusive_diploid_source_and_mixture_contrast(row, donor, expected, physical):
            if final != donor and _copy_change_held(row):
                return "UNRESOLVED", "COPY_STATE_CHANGE_WITHHELD_BY_APPLICATION_POLICY"
            return "DIPLOID", EXCLUSIVE_DIPLOID_SOURCE_BASIS
    return "UNRESOLVED", "INSUFFICIENT_COPY_STATE_EVIDENCE"


def released_biological_ploidy(row, final, physical, release):
    basis = row.get("donor_release_basis")
    donor_review = False
    if basis == "RETAINED_CURRENT_WITH_REVIEW" and row.get("direct_comparison_status") in {"CONFLICT", "INSUFFICIENT"}:
        mode = "rna" if row.get("atac_identity_evidence_state") == "NOT_REQUESTED" else "rna-atac"
        donor_review = row.get("review_reason") == derive_assay_adjudication(row, mode)["reason"]
    return _biological_ploidy(row, final, physical, release == "READY" and basis == "SUPPORTED_ENDPOINT",
                              donor_review=donor_review)[0]


def released_physical_state(row, final, evidence_mode="rna"):
    """Keep physical occupancy separate from the biological assignment."""
    final = canonical_genotype(final)
    if final and final == confirmed_doublet_proposal(row, evidence_mode):
        return "TECHNICAL_MULTIPLET"
    endpoint = release_endpoint(row, final)
    if endpoint == "MEASURED":
        # Original physical measurements refer to current/proposal, not the new donor.
        return "CELLULAR_ORIGIN_UNRESOLVED"
    state = row.get({"CURRENT": "current_physical_state", "PROPOSAL": "proposed_physical_state"}.get(endpoint))
    if state == "TECHNICAL_MULTIPLET" or _explicit_bool(row.get("explicit_multiplet_evidence")) is True:
        return "CELLULAR_ORIGIN_UNRESOLVED"
    return state if state in {"CELLULAR_ORIGIN_UNRESOLVED", "SINGLE_CELL"} else "UNKNOWN"


def derive_three_state_assignment(
        row: Mapping[str, object], evidence_mode: str = "rna", *, culture_lookup=None) -> Dict[str, str]:
    """Separate identity disposition, recommendation, application and release.

    Explicit cell review controls the identity decision; contradictory cell and
    event records remain visible. Event-only review does not create a cell hold.
    Every available donor endpoint is published with its evidential standing.
    A matched technical co-capture has a donor composition and stays out of
    confirmed single-cell exports. Documented same-donor copy-state changes
    use the model-matched tetraploid threshold.
    """
    current, proposal = _release_comparison(row)
    action = (clean(row.get("preliminary_reconciliation_action"))
              or clean(row.get("reconciliation_final_action"))).upper()
    action_class = reconciliation_action_class(action)
    cell_disposition, event_disposition = _review_dispositions(row)
    review_values = {"ACCEPT_PROPOSAL", "KEEP_CURRENT", "LEAVE_UNRESOLVED"}
    contradictory_review = bool(
        cell_disposition in review_values and event_disposition in review_values
        and cell_disposition != event_disposition)
    mode = clean(row.get("application_mode")).upper().replace("-", "_")
    if not mode:
        auto = _explicit_bool(row.get("auto_apply"))
        if auto is not None:
            mode = "AUTO_APPLY" if auto else "REVIEW_ONLY"
    prior_applied = _explicit_bool(row.get("preliminary_action_applied"))
    preliminary = canonical_genotype(row.get("preliminary_reconciled_assignment"))
    active_proposal = has_real_cell_change_proposal(row)
    adjudication = derive_assay_adjudication(row, evidence_mode)
    donor_status = clean(row.get("donor_challenger_status")).upper()
    direct = direct_release_endpoint(row)
    current_donors = set(donor_components(current))
    proposal_donors = set(donor_components(proposal))
    same_donors = bool(current_donors and current_donors == proposal_donors)
    donor_change = bool(proposal_donors and current_donors != proposal_donors)
    if donor_change and (donor_status in {"CONFLICT", "PROPOSAL_SUPPORTED"} or direct == "PROPOSAL"):
        active_proposal = True

    incumbent, incumbent_donor = retention_incumbent(row)
    # Historical rows evaluated without a population record use their original
    # preliminary mass flags. New publications bind the library counts first.
    population_bound = any(field in row for field in POPULATION_RELEASE_FIELDS[:-1])
    technical_pair = confirmed_doublet_proposal(row, evidence_mode)

    def result(status: str, final: str, reason: str = "NONE",
               details: Optional[Sequence[str]] = None,
               recommended: str = "", pending: bool = False,
               resolved: bool = False, application_reason: str = "",
               population_reason: str = "") -> Dict[str, str]:
        proposed = proposal if active_proposal and proposal != current else ""
        held = status == ASSIGNMENT_STATUS_REVIEW or pending
        kept, kept_donor = incumbent, incumbent_donor
        if held and population_bound and current_donors:
            # A replay can inherit the very off-roster change it now rejects.
            # Keep the signed comparison baseline in that case. The source
            # generation and its exact incumbent remain in the row for audit.
            prior = canonical_genotype(row.get("incumbent_population_genotype")) or incumbent
            if (prior and set(donor_components(prior)) != current_donors
                    and prior != technical_pair
                    and not (cell_disposition == "ACCEPT_PROPOSAL" and not contradictory_review
                             and prior == proposal)):
                prior_block = _population_gate_reason(row, "incumbent", prior)
                if prior_block:
                    kept, kept_donor = current, _donor_identity(current)
                    population_reason = population_reason or prior_block
        final = kept if held else final or current
        technical = bool(final and application_reason == EMPIRICAL_DOUBLET_ACTION)
        supported = bool(resolved and not pending and status != ASSIGNMENT_STATUS_REVIEW
                         and set(donor_components(final)) == set(donor_components(recommended))
                         and donor_components(final))
        state = released_physical_state(row, final, evidence_mode)
        donor_review = status == ASSIGNMENT_STATUS_REVIEW and reason == adjudication["reason"]
        bound_origin = {}
        if supported and culture_lookup is not None:
            from occupancy_diploid_origin import rebind_final_donor_origin
            bound_origin = rebind_final_donor_origin(row, final, culture_lookup)
            selected_donors = set(donor_components(final))
            if len(selected_donors) == 1:
                capture = culture_lookup(next(iter(selected_donors)), False)
                bound_origin["residual_origin_fusion_genotypes"] = capture.get("residual_origin_fusion_genotypes") or "NA"
        ploidy_row = {**row, **bound_origin} if bound_origin else row
        ploidy, ploidy_basis = _biological_ploidy(ploidy_row, final, state, supported, donor_review=donor_review)
        if ploidy_basis == "LOCAL_HOMOTET_AND_TETRAPLOID_NN":
            donor = donor_components(final)[0]
            final = donor + "+" + donor
        elif supported and ploidy == "DIPLOID":
            final = donor_components(final)[0]
        if final and supported and (ploidy == "DIPLOID" or ploidy_basis == "LOCAL_HOMOTET_AND_TETRAPLOID_NN"):
            recommended = final
            if final != current:
                status = ASSIGNMENT_STATUS_APPLIED
                proposed = final
                application_reason = ploidy_basis
            else:
                status = ASSIGNMENT_STATUS_FINE
        if (technical or (direct == "MEASURED" and supported)) and final != current:
            proposed = final
        elif pending and direct == "MEASURED" and not cell_disposition:
            proposed = recommended
        applied = bool(status == ASSIGNMENT_STATUS_APPLIED
                       and final and final != current)
        if applied:
            application = "APPLIED"
            summary = "The supported identity correction has been applied."
        elif pending:
            application = "PENDING_APPLICATION"
            summary = ("The proposed identity is supported; the current identity "
                       "is retained pending application.")
        elif status == ASSIGNMENT_STATUS_REVIEW:
            application = "HELD_FOR_REVIEW"
            summary = "; ".join(details or ([reason] if reason != "NONE" else []))
            summary = summary or "The cell identity remains unresolved."
        else:
            application = "NO_CHANGE"
            summary = ("Direct evidence or explicit cell review supports retaining "
                       "the current identity." if resolved else
                       "Current assignment retained; no cell-level identity "
                       "change is recommended.")
        limitation = adjudication["limitations"]
        if limitation != "NONE":
            summary += " " + limitation + "."
        release = "READY" if donor_components(final) else "EXCLUDED_NO_PRODUCTION_ASSIGNMENT"
        exclusion_reason = "NONE" if release == "READY" else "NO_PRODUCTION_ASSIGNMENT"
        historical_only = (status == ASSIGNMENT_STATUS_REVIEW and not pending
                           and historical_donor_ruled_out(row, kept_donor))
        if historical_only:
            release = RULED_OUT_DONOR_RELEASE
            exclusion_reason = "RETAINED_DONOR_RULED_OUT_BY_DIRECT_COMPARISONS"
            summary += " The historical donor was ruled out and is retained only for auditing."
        legacy_status = (
            DOWNSTREAM_ASSIGNMENT_READY if applied else
            DOWNSTREAM_ASSIGNMENT_HELD if status == ASSIGNMENT_STATUS_REVIEW else
            DOWNSTREAM_ASSIGNMENT_PENDING if pending else
            DOWNSTREAM_ASSIGNMENT_NO_CHANGE)
        if not (final or current):
            legacy_status = DOWNSTREAM_ASSIGNMENT_NO_CURRENT
        source = (DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_APPROVED if applied else
                  "RETAINED_PRODUCTION_ASSIGNMENT" if held and kept != current and kept else
                  DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_CURRENT if current else
                  DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_UNAVAILABLE)
        donor_recommendation = canonical_genotype("+".join(sorted(set(donor_components(recommended)))))
        donor_resolution = "SUPPORTED" if resolved and donor_recommendation else "UNRESOLVED"
        if release == "EXCLUDED_NO_PRODUCTION_ASSIGNMENT":
            basis = "NO_DONOR_EVIDENCE"
        elif technical:
            basis = "MEASURED_DIPLOID_DOUBLET"
        elif pending:
            basis = "RETAINED_CURRENT_PENDING_APPLICATION"
        elif status == ASSIGNMENT_STATUS_REVIEW:
            basis = "RETAINED_CURRENT_WITH_REVIEW"
        elif supported:
            basis = "SUPPORTED_ENDPOINT"
        else:
            basis = "RETAINED_CURRENT"
        if held:
            released = kept_donor
        elif supported and ploidy == "TETRAPLOID":
            released = final
        else:
            released = canonical_genotype("+".join(sorted(set(donor_components(final)))))
        return {
            **bound_origin,
            "residual_origin_fusion_genotypes": (clean(ploidy_row.get("residual_origin_fusion_genotypes"))
                                                 if supported and len(set(donor_components(final))) == 1 else "") or "NA",
            **(direct_diploid_origin(ploidy_row) if ploidy_basis in DIRECT_DIPLOID_ORIGIN_BASES else {}),
            RETENTION_FIELDS[0]: kept or "NA",
            RETENTION_FIELDS[1]: kept_donor or "NA",
            "population_gate_reason": population_reason or "NONE",
            "assignment_status": status,
            "current_assignment": current or "NA",
            "proposed_assignment": proposed or "NA",
            "recommended_assignment": recommended or "NA",
            "final_assignment": final or current or "NA",
            "assignment_change": f"{current} -> {final}" if applied else "NONE",
            "review_reason": reason if status == ASSIGNMENT_STATUS_REVIEW else "NONE",
            "evidence_summary": summary,
            "identity_resolution_status": (
                "UNRESOLVED" if status == ASSIGNMENT_STATUS_REVIEW else
                "SUPPORTED" if resolved or pending or applied else "NOT_REASSESSED"),
            "application_status": application,
            "application_state": "NOT_APPLIED" if application == "NO_CHANGE" else application,
            "application_reason": application_reason or (
                reason if status == ASSIGNMENT_STATUS_REVIEW else
                "SUPPORTED_CHANGE_APPLIED" if applied else "CURRENT_IDENTITY_RETAINED"),
            "application_mode": mode or "PRESERVE_PRELIMINARY_INTENT",
            "review_disposition_conflict": "TRUE" if contradictory_review else "FALSE",
            "rna_identity_evidence_state": adjudication["rna_identity_evidence_state"],
            "atac_identity_evidence_state": adjudication["atac_identity_evidence_state"],
            "identity_evidence_limitations": limitation,
            "donor_identity_recommendation": donor_recommendation or "NA",
            "donor_identity_resolution_status": donor_resolution,
            "released_donor_identity": released or "NA",
            "historical_ruled_out_donor": kept_donor if historical_only else "NA",
            "donor_release_basis": basis,
            "biological_ploidy_basis": ploidy_basis,
            "reconciled_biological_ploidy": ploidy,
            # Compatibility aliases point only to the actually selected identity.
            "production_assignment": final or current or "NA",
            "downstream_release_status": release,
            "downstream_exclusion_reason": exclusion_reason,
            "downstream_safe_assignment": "NA" if historical_only else final or current or "NA",
            "downstream_safe_assignment_source": DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_UNAVAILABLE if historical_only else source,
            "downstream_safe_change_applied": "TRUE" if applied else "FALSE",
            "downstream_assignment_status": legacy_status,
            "review_required": "TRUE" if status == ASSIGNMENT_STATUS_REVIEW or release == "HELD_FOR_REVIEW" else "FALSE",
        }

    def supported_proposal(*, reassessed=False, candidate=None) -> Dict[str, str]:
        candidate = proposal if candidate is None else candidate
        if not candidate or candidate == current:
            return result(ASSIGNMENT_STATUS_FINE, current,
                          recommended=current, resolved=True)
        # A prior accepted production change is not undone by a later review-only
        # run. Explicit false is a preserved hold, not permission to infer apply.
        already_applied = ((prior_applied is True and candidate == proposal)
                           or (prior_applied is None and preliminary == candidate)
                           or (clean(row.get("predecessor_final_assignment")) and incumbent == candidate))
        if already_applied:
            return result(ASSIGNMENT_STATUS_APPLIED, candidate,
                          recommended=candidate, resolved=True,
                          application_reason="PRESERVED_PRELIMINARY_APPLICATION")
        if mode in {"REVIEW_ONLY", "NO_AUTO_APPLY", "HOLD", "DISABLED"}:
            pending_reason = "APPLICATION_MODE_REVIEW_ONLY"
        elif (cell_disposition == "ACCEPT_PROPOSAL"
              and mode in {"AUTO_APPLY", "APPLY", "ENABLED"}):
            return result(ASSIGNMENT_STATUS_APPLIED, candidate,
                          recommended=candidate, resolved=True,
                          application_reason="EXPLICIT_CELL_REVIEW_ACCEPTED")
        elif prior_applied is False and not reassessed:
            pending_reason = "PRESERVED_PRELIMINARY_NONAPPLICATION"
        elif mode in {"AUTO_APPLY", "APPLY", "ENABLED"}:
            return result(ASSIGNMENT_STATUS_APPLIED, candidate,
                          recommended=candidate, resolved=True)
        else:
            pending_reason = "APPLICATION_INTENT_UNAVAILABLE"
        return result(ASSIGNMENT_STATUS_FINE, current, recommended=candidate,
                      pending=True, resolved=True, application_reason=pending_reason)

    if not current_donors:
        return result(ASSIGNMENT_STATUS_REVIEW, current,
                      "No valid current donor assignment")
    if contradictory_review:
        return result(ASSIGNMENT_STATUS_REVIEW, current,
                      "Explicit cell and event review decisions disagree")
    if cell_disposition in {"LEAVE_UNRESOLVED", "PENDING"}:
        return result(ASSIGNMENT_STATUS_REVIEW, current,
                      "Explicit cell review left the identity unresolved" if
                      cell_disposition == "LEAVE_UNRESOLVED" else
                      "Explicit cell review remains pending")
    if cell_disposition == "KEEP_CURRENT":
        return result(ASSIGNMENT_STATUS_FINE, current,
                      recommended=current, resolved=True)
    if cell_disposition == "ACCEPT_PROPOSAL":
        if not proposal_donors:
            return result(ASSIGNMENT_STATUS_REVIEW, current,
                          "Accepted donor proposal is unavailable")
        return supported_proposal()

    if action_class == "UNKNOWN":
        return result(ASSIGNMENT_STATUS_REVIEW, current, "Unknown reconciliation action")
    if technical_pair:
        status = ASSIGNMENT_STATUS_FINE if technical_pair == current else ASSIGNMENT_STATUS_APPLIED
        outcome = result(status, technical_pair, recommended=technical_pair, resolved=True,
                         application_reason=EMPIRICAL_DOUBLET_ACTION)
        outcome["evidence_summary"] = (
            "The diploid-only capture has measured evidence of a technical co-capture of "
            + " and ".join(donor_components(technical_pair)) + ".")
        return outcome
    if action == EMPIRICAL_DOUBLET_ACTION and row.get("capture_ploidy_context") == "DIPLOID_ONLY":
        return result(ASSIGNMENT_STATUS_REVIEW, current, "Technical capture lacks matched donor and occupancy evidence")

    if action_class == "CHANGE" and not proposal_donors:
        return result(ASSIGNMENT_STATUS_REVIEW, current, "Proposed identity is unavailable")
    if prior_applied is True and preliminary and preliminary != proposal:
        return result(ASSIGNMENT_STATUS_REVIEW, current,
                      "Applied preliminary identity does not match the comparison")

    # Old single-pair evidence cannot speak for an untested third donor. Fresh
    # and replayed cohort decisions supply donor_challenger_status from native
    # comparisons; direct legacy pairs remain usable for their tested scope.
    if not donor_status and not direct:
        observed = [set(donor_components(row.get(assay + "_best_identity")))
                    for assay in (("rna", "atac") if evidence_mode == "rna-atac" else ("rna",))]
        outside = any(donors and donors != current_donors and donors != proposal_donors
                      for donors in observed)
        incomplete_nominees = (
            _explicit_bool(row.get("assay_candidate_ambiguity")) is True
            or (_explicit_bool(row.get("assay_nomination_conflict")) is True and not all(observed)))
        if outside or incomplete_nominees or not donor_change:
            return result(ASSIGNMENT_STATUS_REVIEW, current,
                          "Complete donor comparison evidence is unavailable")

    target = adjudication["supported_assignment"]
    if target == "NONE":
        return result(ASSIGNMENT_STATUS_REVIEW, current, adjudication["reason"])
    if target == "MEASURED":
        winner = canonical_genotype(row["measured_endpoint_genotype"])
        mass_reason = _population_gate_reason(row, "measured", winner)
        if mass_reason:
            return result(ASSIGNMENT_STATUS_REVIEW, current, mass_reason, population_reason=mass_reason)
        return supported_proposal(candidate=winner, reassessed=True)

    # A and A+A are the same donor. The copy-state rule evaluates the
    # measured NN and capture roster after selecting that donor.
    if target == "CURRENT" or same_donors:
        return result(ASSIGNMENT_STATUS_FINE, current, recommended=current, resolved=True)
    if not donor_change:
        return result(ASSIGNMENT_STATUS_REVIEW, current,
                      "Supported donor proposal is unavailable")

    # A supported donor change must still satisfy the existing line-event and
    # biological evidence policy. A physical-state-only hold is independent.
    codes = (_reason_tokens(row.get("preliminary_decision_reason_codes"))
             | _reason_tokens(row.get("decision_reason_codes")))
    blocking = codes & {
        "SPECIES_CONTRADICTS_ALTERNATIVE", "MITOCHONDRIAL_SINGLET_CONFLICT",
        "UNMADE_DONOR_PAIR_NOT_BIOLOGICAL_SINGLE_CELL",
        "MULTI_DONOR_SIGNAL_REQUIRES_TECHNICAL_MULTIPLET_MODEL",
        "CANDIDATE_BIOLOGICAL_ADMISSIBILITY_UNAVAILABLE_OR_INVALID",
    }
    population_reason = ""
    if population_bound:
        population_reason = _population_gate_reason(row, "proposal", proposal)
        if population_reason:
            blocking.add(population_reason)
    else:
        blocking.update(codes & POPULATION_MASS_REASONS)
    if blocking:
        return result(ASSIGNMENT_STATUS_REVIEW, current, "; ".join(sorted(blocking)),
                      population_reason=population_reason)
    reason, details = _three_state_review_reason(row, evidence_mode)
    if reason:
        return result(ASSIGNMENT_STATUS_REVIEW, current, reason, details)
    reassessed = donor_status == "PROPOSAL_SUPPORTED" or direct == "PROPOSAL"
    if not reassessed and not active_proposal:
        return result(ASSIGNMENT_STATUS_REVIEW, current,
                      "Supported donor change lacks a cell-level decision")
    return supported_proposal(reassessed=reassessed)


def derive_downstream_safe_assignment(row: Mapping[str, object]) -> Dict[str, str]:
    """Derive the assignment that may be consumed without review leakage.

    Three-state rows use ``final_assignment`` as authoritative and expose
    ``production_assignment`` only as a deprecated safe alias.  The older
    production/release derivation remains below for resumable v3 checkpoints.
    """
    primary_status = clean(row.get("assignment_status", "")).upper()
    if primary_status in ASSIGNMENT_STATUSES:
        if row.get("downstream_release_status") == RULED_OUT_DONOR_RELEASE:
            return {
                "downstream_safe_assignment": "NA",
                "downstream_safe_assignment_source": DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_UNAVAILABLE,
                "downstream_safe_change_applied": "FALSE",
                "downstream_assignment_status": DOWNSTREAM_ASSIGNMENT_HELD,
            }
        final = canonical_genotype(row.get("final_assignment", ""))
        current = _first_canonical_genotype(
            row.get("current_assignment", ""),
            row.get("comparison_current_assignment", ""))
        application = (clean(row.get("application_status")) or
                       clean(row.get("application_state"))).upper()
        pending = application == "PENDING_APPLICATION"
        applied = bool(primary_status == ASSIGNMENT_STATUS_APPLIED
                       and final and final != current and not pending)
        if pending:
            # A malformed or historical row cannot release its recommendation
            # merely because final_assignment was filled before the mode gate.
            final = retention_incumbent(row)[0] or current
            status = DOWNSTREAM_ASSIGNMENT_PENDING
        elif applied:
            status = DOWNSTREAM_ASSIGNMENT_READY
        elif primary_status == ASSIGNMENT_STATUS_REVIEW:
            status = DOWNSTREAM_ASSIGNMENT_HELD
        else:
            status = DOWNSTREAM_ASSIGNMENT_NO_CHANGE
        source = (DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_APPROVED if applied else
                  "RETAINED_PRODUCTION_ASSIGNMENT" if (pending or primary_status == ASSIGNMENT_STATUS_REVIEW)
                  and final and final != current else
                  DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_CURRENT if current else
                  DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_UNAVAILABLE)
        if not (final or current):
            status = DOWNSTREAM_ASSIGNMENT_NO_CURRENT
        return {
            "downstream_safe_assignment": final or current or "NA",
            "downstream_safe_assignment_source": source,
            "downstream_safe_change_applied": "TRUE" if applied else "FALSE",
            "downstream_assignment_status": status,
        }

    current = canonical_genotype(row.get("comparison_current_assignment", ""))
    production = canonical_genotype(row.get("production_assignment", ""))
    release = clean(row.get("downstream_release_status", "")).upper()

    if not current:
        return {
            "downstream_safe_assignment": "NA",
            "downstream_safe_assignment_source":
                DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_UNAVAILABLE,
            "downstream_safe_change_applied": "FALSE",
            "downstream_assignment_status": DOWNSTREAM_ASSIGNMENT_NO_CURRENT,
        }
    if not production:
        return {
            "downstream_safe_assignment": current,
            "downstream_safe_assignment_source":
                DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_CURRENT,
            "downstream_safe_change_applied": "FALSE",
            "downstream_assignment_status":
                DOWNSTREAM_ASSIGNMENT_INVALID_PROPOSAL,
        }
    if current != production and release == "READY":
        return {
            "downstream_safe_assignment": production,
            "downstream_safe_assignment_source":
                DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_APPROVED,
            "downstream_safe_change_applied": "TRUE",
            "downstream_assignment_status": DOWNSTREAM_ASSIGNMENT_READY,
        }
    if current != production:
        return {
            "downstream_safe_assignment": current,
            "downstream_safe_assignment_source":
                DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_CURRENT,
            "downstream_safe_change_applied": "FALSE",
            "downstream_assignment_status": DOWNSTREAM_ASSIGNMENT_HELD,
        }
    return {
        "downstream_safe_assignment": current,
        "downstream_safe_assignment_source":
            DOWNSTREAM_SAFE_ASSIGNMENT_SOURCE_CURRENT,
        "downstream_safe_change_applied": "FALSE",
        "downstream_assignment_status": DOWNSTREAM_ASSIGNMENT_NO_CHANGE,
    }


def expected_library_context(expected_genotypes_by_library: Mapping[str, object]):
    """Derive canonical per-library singlet/component/composite metadata views.

    ``expected_genotypes_by_library`` may map each library either to a mapping
    keyed by genotype or to an iterable of genotype strings.  All parsing flows
    through ``canonical_genotype``/``donor_components`` so this does not create a
    second genotype interpretation path.
    """
    explicit_singlets: Dict[str, Set[str]] = {}
    donor_universe: Dict[str, Set[str]] = {}
    composites_by_component: Dict[str, Dict[str, List[str]]] = {}

    for lib, value in expected_genotypes_by_library.items():
        genotypes = value.keys() if isinstance(value, Mapping) else value
        singlets: Set[str] = set()
        donors: Set[str] = set()
        composites = {}
        for raw in genotypes:
            genotype = canonical_genotype(raw)
            comps = donor_components(genotype)
            if not comps:
                continue
            donors.update(comps)
            if len(comps) == 1:
                singlets.add(comps[0])
            else:
                for donor in set(comps):
                    composites.setdefault(donor, set()).add(genotype)
        explicit_singlets[lib] = singlets
        donor_universe[lib] = donors
        composites_by_component[lib] = {
            donor: sorted(values, key=natural_key)
            for donor, values in composites.items()
        }
    return explicit_singlets, donor_universe, composites_by_component


def classify_singlet_library_relationship(
    genotype: str,
    explicit_expected_singlets: Iterable[str],
    expected_donor_components: Iterable[str],
    expected_composites_by_component: Mapping[str, Sequence[str]],
    globally_valid: bool = True,
) -> Tuple[str, str]:
    """Classify one single-donor identity relative to a library's biology."""
    comps = donor_components(genotype)
    if len(comps) != 1:
        return "NOT_SINGLET", ""
    donor = comps[0]
    if not globally_valid:
        return "UNRESOLVED", ""
    singlets = set(explicit_expected_singlets)
    components = set(expected_donor_components)
    if donor in singlets:
        return "EXPECTED_SINGLET", ""
    if donor in components:
        context = sorted(
            {canonical_genotype(x) for x in expected_composites_by_component.get(donor, []) if canonical_genotype(x)},
            key=natural_key,
        )
        return "EXPECTED_COMPOSITE_COMPONENT_SINGLET", ";".join(context)
    return "UNEXPECTED_SINGLET", ""


def pairwise_library_roster(
    library_a: str, library_b: str, expected_donor_components_by_library: Mapping[str, Iterable[str]]
) -> Dict[str, object]:
    """Return transparent donor-roster overlap and discriminability for a pair."""
    a = set(expected_donor_components_by_library.get(library_a, set()))
    b = set(expected_donor_components_by_library.get(library_b, set()))
    shared = a & b
    a_specific = a - b
    b_specific = b - a
    n_distinguishing = len(a_specific) + len(b_specific)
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
        if n_distinguishing <= 2:
            discriminability = "WEAK"
        elif n_distinguishing <= 5:
            discriminability = "MODERATE"
        else:
            discriminability = "STRONG"
    return {
        "roster_relation": relation,
        "pair_discriminability": discriminability,
        "shared": shared,
        "a_specific": a_specific,
        "b_specific": b_specific,
    }


def biological_state(genotype: str, ploidy: str = "") -> str:
    comps = donor_components(genotype)
    if not comps:
        return "UNKNOWN"
    pl = clean(ploidy).upper()
    if len(comps) == 1:
        if pl in {"T", "TET", "TETRAPLOID", "HOMOTYPIC"}:
            return f"T[{comps[0]}+{comps[0]}]"
        return f"D[{comps[0]}]"
    if len(comps) == 2:
        return f"T[{'+'.join(comps)}]"
    return "M{" + "+".join(comps) + "}"


def parse_library(value) -> str:
    s = clean(value)
    m = re.search(r"(?:lib|RNA[_-]?)(\d+)$", s, flags=re.I)
    if m:
        return f"lib{int(m.group(1))}"
    if re.fullmatch(r"\d+", s):
        return f"lib{int(s)}"
    return s


def library_number(value) -> Optional[int]:
    lib = parse_library(value)
    m = re.fullmatch(r"lib(\d+)", lib)
    return int(m.group(1)) if m else None


def parse_library_spec(values: Sequence[str]) -> List[int]:
    out = set()
    for item in values:
        for token in str(item).replace(",", " ").split():
            if "-" in token:
                a, b = token.split("-", 1)
                out.update(range(int(a), int(b) + 1))
            else:
                n = library_number(token)
                out.add(n if n is not None else int(token))
    return sorted(out)


def open_text(path: str, mode: str = "rt"):
    return gzip.open(path, mode, newline="") if str(path).endswith(".gz") else open(path, mode, newline="")


def read_tsv(path: str) -> List[Dict[str, str]]:
    with open_text(path, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader]


def iter_tsv(path: str) -> Iterator[Dict[str, str]]:
    with open_text(path, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            yield dict(row)


def write_tsv(path: str, rows: Iterable[Mapping[str, object]], fields: Sequence[str]) -> None:
    path = str(path)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    from uuid import uuid4
    tmp = path + "." + uuid4().hex + ".tmp"
    opener = gzip.open if path.endswith(".gz") else open
    kwargs = {"newline": ""}
    if path.endswith(".gz"):
        kwargs["mode"] = "wt"
    else:
        kwargs["mode"] = "w"
    with opener(tmp, **kwargs) as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fields), delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: format_value(row.get(field, "")) for field in fields})
    os.replace(tmp, path)


def write_headerless_tsv(path: str, rows: Iterable[Sequence[object]]) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    from uuid import uuid4
    tmp = str(path) + "." + uuid4().hex + ".tmp"
    with open(tmp, "w", newline="") as fh:
        for row in rows:
            fh.write("\t".join(format_value(x) for x in row) + "\n")
    os.replace(tmp, path)


def format_value(value) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return f"{value:.10g}"
    s = str(value)
    return s if s else "NA"


def ffloat(value, default: float = math.nan) -> float:
    try:
        x = float(clean(value))
        return x if math.isfinite(x) else default
    except Exception:
        return default


def fint(value, default: int = 0) -> int:
    try:
        return int(float(clean(value)))
    except Exception:
        return default


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def stable_site_fold(tid: int, pos: int, folds: int) -> int:
    if folds <= 1:
        return 0
    payload = f"{tid}:{pos}".encode()
    digest = hashlib.blake2b(payload, digest_size=8, person=b"cellbounc").digest()
    return int.from_bytes(digest, "little") % folds


def read_assignments(path: str) -> Dict[str, Dict[str, str]]:
    """Read the production headerless four-column .assignments convention."""
    out: Dict[str, Dict[str, str]] = {}
    with open_text(path, "rt") as fh:
        for line_no, raw in enumerate(fh, 1):
            if not raw.strip() or raw.startswith("#"):
                continue
            parts = raw.rstrip("\n\r").split("\t")
            if len(parts) < 2:
                continue
            bc = clean(parts[0])
            out[bc] = {
                "barcode": bc,
                "assignment": canonical_genotype(parts[1]),
                "type": clean(parts[2]) if len(parts) > 2 else "",
                "score": clean(parts[3]) if len(parts) > 3 else "",
                "source_line": str(line_no),
            }
    return out


def read_refined_assignments(path: str) -> Dict[str, Dict[str, str]]:
    if not path or not os.path.isfile(path):
        return {}
    rows = read_tsv(path)
    out = {}
    for row in rows:
        bc = clean(row.get("barcode"))
        if bc:
            out[bc] = row
    return out


def load_alias_table(path: str) -> Dict[str, str]:
    if not path or not os.path.isfile(path):
        return {}
    aliases: Dict[str, str] = {}
    for row in read_tsv(path):
        src = clean(row.get("library_label") or row.get("alias") or row.get("source"))
        dst = clean(row.get("canonical_vcf_id") or row.get("canonical") or row.get("target"))
        if src and dst:
            aliases[src] = dst
        if dst:
            aliases.setdefault(dst, dst)
        for eq in re.split(r"[,;|]", clean(row.get("equivalent_or_reporter_vcf_ids"))):
            eq = clean(eq)
            if eq and dst:
                aliases.setdefault(eq, dst)
    return aliases


def choose_first(row: Mapping[str, object], names: Sequence[str], default: str = "") -> str:
    normalized = {re.sub(r"[^a-z0-9]", "", str(k).lower()): k for k in row}
    for name in names:
        key = normalized.get(re.sub(r"[^a-z0-9]", "", name.lower()))
        if key is not None:
            val = clean(row.get(key))
            if val:
                return val
    return default


def json_dump_atomic(path: str, obj) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    from uuid import uuid4
    tmp = path + "." + uuid4().hex + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=2, sort_keys=True)
        fh.write("\n")
    os.replace(tmp, path)


def identity_scores_cover_candidates(candidate_path, score_path, score_columns,
                                     fold_path=None, folds=None, evidence_paths=(),
                                     score_values=None, fold_evidence_paths=()):
    """Check reusable reduced evidence on compute, without reading raw counts.

    Candidate keys and donor identities are scientific inputs. This check does
    not invalidate evidence for a harmless executable/path identity change.
    """
    if "mt_log_likelihood" in score_columns:
        from mt_pairwise_contract import mt_scores_cover_candidates
        return mt_scores_cover_candidates(candidate_path, score_path, evidence_paths)

    def read(path, fields):
        opener = gzip.open if str(path).endswith('.gz') else open
        with opener(path, 'rt', newline='') as handle:
            reader = csv.reader(handle, delimiter='\t')
            columns = {field: index for index, field in enumerate(next(reader, ()))}
            if not set(fields) <= columns.keys():
                raise ValueError('missing candidate-score columns')
            indices = tuple(columns[field] for field in fields)
            for row in reader:
                if row:
                    yield tuple(row[index] if index < len(row) else None for index in indices)
    keys = ('library', 'barcode', 'hypothesis_id')
    try:
        completed_at = min(os.stat(path).st_mtime_ns for path in
                           (score_path, fold_path) if path is not None)
        if any(os.stat(path).st_mtime_ns > completed_at for path in evidence_paths):
            return False
        if fold_path is not None:
            folds_completed_at = os.stat(fold_path).st_mtime_ns
            if any(os.stat(path).st_mtime_ns > folds_completed_at
                   for path in fold_evidence_paths):
                return False
        expected = set()
        for row in read(candidate_path, keys + ('donor_genotype',)):
            if row in expected:
                return False
            expected.add(row)
        remaining = expected.copy()
        values = tuple((score_values or {}).items())
        columns = keys + ('donor_genotype',) + tuple(score_columns)
        for row in read(score_path, columns + tuple(field for field, _ in values)):
            if any(value is None for value in row):
                return False
            if row[:4] not in remaining:
                return False
            remaining.remove(row[:4])
            if any(value != wanted for value, (_, wanted) in zip(row[len(columns):], values)):
                return False
        if remaining:
            return False
        if fold_path is not None:
            # One mask per candidate key replaces two full sets of fold rows.
            # Keep exact textual fold IDs and duplicate/schema validation.
            masks = {row[:3]: 0 for row in expected}
            fold_bits = {str(fold): 1 << fold for fold in range(folds)} if expected else {}
            complete = sum(fold_bits.values())
            for row in read(fold_path, keys + ('fold', 'fold_status', 'schema_version')):
                if row[-1] != 'identity_site_fold_scores_v3_nearest_rival':
                    return False
                key, bit = row[:3], fold_bits.get(row[3])
                if key not in masks or bit is None or masks[key] & bit:
                    return False
                masks[key] |= bit
            if any(mask != complete for mask in masks.values()):
                return False
        return True
    except (OSError, ValueError, KeyError, csv.Error, EOFError):
        return False
