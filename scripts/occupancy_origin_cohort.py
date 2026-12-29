"""Identify observed same-barcode donor composition and independent NN ploidy support."""
from collections import Counter
import math

from identity_assay_evidence import nn_pass
from occupancy_empirical import assay_support, EMPIRICAL_FUSION
from identity_reconciliation_common import DEFAULT_IDENTITY_POLICY, DIPLOID_SOURCE_BASIS, canonical_genotype, capture_barcode_key, clean, donor_components, ffloat, reconciliation_action_class


def _composition(value):
    donors = donor_components(value)
    if donors and len(set(donors)) == 1:
        return donors[0]
    return "+".join(donors)


def _anchor_allowed(row, target):
    flags = ("explicit_multiplet_evidence", "assay_nomination_conflict", "assay_candidate_ambiguity")
    # The native writer populates all three fields explicitly for every cell.
    if any(clean(row.get(k)).upper() not in {"FALSE", "0", "NO"} for k in flags):
        return False
    state = clean(row.get("reconciled_droplet_state")).upper()
    # In a tetraploid-capable capture a possible co-capture is advisory. An
    # unopposed single-donor observation can still be tested against its local
    # sources. If A+A is also possible, the later source check keeps ploidy open.
    single_donor = len(donor_components(target)) == 1
    occupancy_warning = (state == "CELLULAR_ORIGIN_UNRESOLVED" and single_donor
                         and row.get("capture_ploidy_context") == "TETRAPLOID_POSSIBLE")
    if state != "SINGLE_CELL" and not occupancy_warning:
        return False
    return clean(row.get("current_droplet_flag")).lower() in {"", "single", "single_cell", "0", "no"}


def _score_vote(row, assay):
    state = clean(row.get(assay + "_identity_evidence_state")).upper()
    winner = _composition(row.get(assay + "_best_identity"))
    if state == "STRONG_CURRENT":
        endpoint = clean(row.get("current_refined_assignment")) or row.get("original_demux_assignment")
    elif state == "STRONG_PROPOSAL":
        endpoint = row.get("proposed_donor_genotype")
    else:
        return "", ""
    return winner, _composition(endpoint)


def _joint_vote(joint, minimum_llr):
    """Use observed, concordant calls on both modalities under native demux resolution rules."""
    genotypes = []
    for assay, observed in (("rna", "rna_called"), ("atac", "atac_observed")):
        if not nn_pass(joint.get(observed)):
            return ""
        resolved = clean(joint.get(assay + "_selection_resolved"))
        if resolved and not nn_pass(resolved):
            return ""
        score = clean(joint.get(assay + "_runnerup_llr")) or joint.get(assay + "_assignment_llr")
        llr = ffloat(score)
        if not math.isfinite(llr) or llr < minimum_llr:
            return ""
        genotype = canonical_genotype(joint.get(assay + "_assignment"))
        kind = clean(joint.get(assay + "_assignment_type")).upper()
        if (kind, len(donor_components(genotype))) not in {("S", 1), ("D", 2)}:
            return ""
        genotypes.append(genotype)
    return _composition(genotypes[0]) if genotypes[0] == genotypes[1] else ""


def _nuclear_evidence(row, target, joint, joint_min_llr, mode):
    if not target or not _anchor_allowed(row, target):
        return ""
    if mode is None:
        mode = "rna" if clean(row.get("atac_identity_evidence_state")).upper() == "NOT_REQUESTED" else "rna-atac"
    if mode not in {"rna", "rna-atac"}:
        raise ValueError(f"Unknown evidence mode: {mode}")
    assays = ("rna",) if mode == "rna" else ("rna", "atac")
    votes = [_score_vote(row, assay) for assay in assays]
    strong = [(winner, endpoint) for winner, endpoint in votes if winner or endpoint]
    if any(winner != target or endpoint != target for winner, endpoint in strong):
        return ""
    joint_vote = ""
    if joint:
        row_key = (clean(row.get("library")), clean(row.get("barcode")).removesuffix("-1"))
        joint_key = (clean(joint.get("library")), clean(joint.get("barcode")).removesuffix("-1"))
        if row_key != joint_key or not all(row_key):
            raise ValueError(f"Joint donor evidence has a different cell key {joint_key} vs {row_key}")
        if nn_pass(joint.get("explicit_multiplet_evidence")):
            return ""
        joint_vote = _joint_vote(joint, joint_min_llr)
        if joint_vote and joint_vote != target:
            return ""
        # Two strongly resolved conflicting modality assignments must not be
        # replaced by a convenient winner from the reconciliation ledger.
        if (clean(joint.get("demux_modality_relation")).upper() == "DISAGREE"
                and all(nn_pass(joint.get(k)) for k in ("rna_called", "atac_observed"))):
            return ""
    if len(strong) == len(assays):
        return "RNA_STRONG" if mode == "rna" else "RNA_ATAC_STRONG_CONCORDANT"
    if joint_vote:
        return "RNA_ATAC_DEMUX_CONCORDANT_RESOLVED"
    if strong and assay_support(row, target, mode):
        return "PARTIAL_DONOR_ASSAY_SUPPORT_WITHOUT_OPPOSITION"
    return ""


def _ploidy(row, threshold):
    if threshold is None:
        threshold = DEFAULT_IDENTITY_POLICY["nn_homotypic_prob_tet"]
    threshold = float(threshold)
    if not .5 < threshold <= 1:
        raise ValueError("NN ploidy anchor confidence must be greater than 0.5 and at most 1")
    q = ffloat(row.get("nn_prob_tetraploid"))
    call = clean(row.get("nn_ploidy_call")).lower()
    call = {"d": "diploid", "dip": "diploid", "t": "tetraploid", "tet": "tetraploid"}.get(call, call)
    if not nn_pass(row.get("nn_qc_pass")):
        status = "NN_QC_NOT_PASSED"
    elif not math.isfinite(q) or not 0 <= q <= 1:
        status = "NN_SCORE_UNAVAILABLE"
    elif call == "unknown" and q <= .5:
        status = "NN_BELOW_ANCHOR_CONFIDENCE"
    elif call not in {"diploid", "tetraploid"}:
        status = "NN_CALL_UNAVAILABLE"
    elif call != ("tetraploid" if q >= .5 else "diploid"):
        status = "NN_CALL_SCORE_CONFLICT"
    elif call == "tetraploid" and q >= threshold:
        status = "QC_PASS_HIGH_TETRAPLOID_NN"
    else:
        status = "NN_BELOW_ANCHOR_CONFIDENCE"
    return {
        "ploidy_basis": status, "nn_prob_tetraploid": q if math.isfinite(q) and 0 <= q <= 1 else "NA",
        "nn_qc_pass": row.get("nn_qc_pass", ""), "nn_ploidy_call": call,
        "nn_anchor_min_confidence": threshold,
    }


def diploid_sources(context, library):
    """List the documented origins of each donor, including competing A+A cultures."""
    sources = {}
    for donor in context.donors(library):
        info = context.lookup(library, donor)
        routes = set()
        if info["culture_metadata_status"] != "AVAILABLE":
            routes.add("INCOMPLETE_METADATA")
        if info["explicit_diploid_input_recorded"]:
            routes.add("EXPLICIT")
        if info["fusion_parent_input_recorded"]:
            routes.add("FUSION_PARENT")
        if any(r["genotype"] == donor + "+" + donor for r in context.records(library, donor)):
            routes.add("HOMOTET")
        sources[donor] = frozenset(routes)
    return sources


_PENDING_PARENT = "FUSION_PARENT_AWAITING_OBSERVED_LOCAL_POPULATION"
HOMOTET_OR_DIPLOID = "SAME_DONOR_DIPLOID_AND_HOMOTET_COMPATIBLE"


def confirm_parent_populations(rows, min_cells):
    """Confirm a contributor population with other qualified barcodes in the same GEM."""
    def group(row):
        return row["library"], capture_barcode_key(row["barcode"], row["library"])[1], row["donor"]

    counts = Counter(group(row) for row in rows
                     if row["diploid_support_basis"] in {_PENDING_PARENT, DIPLOID_SOURCE_BASIS})
    for row in rows:
        key = group(row)
        enough_peers = key[1] is not None and counts[key] - 1 >= max(2, min_cells)
        row["local_diploid_population_supported"] = enough_peers
        if row["diploid_support_basis"] != _PENDING_PARENT:
            continue
        if enough_peers:
            row.update(diploid_supported=True, diploid_support_basis=DIPLOID_SOURCE_BASIS)
        else:
            row["diploid_support_basis"] = "PARENT_POPULATION_INSUFFICIENT_IN_CAPTURE"


def assess_cell(row, *, sources=None, nn_confidence=None, joint=None, joint_min_llr=20.0, evidence_mode=None):
    """Assess single donors with a plausible diploid source and independent nuclear support.

    A reported one-donor candidate with insufficient evidence remains visible
    in coverage counts but cannot count as an observed diploid parent.
    """
    raw = canonical_genotype(row.get("original_demux_assignment"))
    final = canonical_genotype(row.get("reconciled_donor_genotype"))
    proposal = canonical_genotype(row.get("proposed_donor_genotype"))
    native_single = clean(row.get("original_demux_type")).upper() == "S" and len(donor_components(raw)) == 1
    applied = (nn_pass(row.get("reassignment_applied"))
               and reconciliation_action_class(row.get("final_action")) == "CHANGE"
               and final == proposal and len(donor_components(final)) == 1)
    final_single = len(donor_components(final)) == 1
    if not (applied or native_single or final_single):
        return None
    donor = final if applied or not native_single else raw
    evidence = _nuclear_evidence(row, donor, joint, joint_min_llr, evidence_mode)
    routes = (sources or {}).get(donor, ())
    if isinstance(routes, str):
        routes = (routes,)
    expected = clean(row.get("capture_expected_genotypes")).split("|")
    homotet = "HOMOTET" in routes or donor + "+" + donor in expected
    reported_ploidy = clean(row.get("reconciled_biological_ploidy")).upper()
    current_ploidy = clean(row.get("current_ploidy")).upper()
    result = _ploidy(row, nn_confidence)
    if final != donor:
        reason = "RECONCILED_GENOTYPE_CONFLICT" if final else "RECONCILED_GENOTYPE_UNAVAILABLE"
    elif not (applied or native_single):
        reason = "LACKS_NATIVE_OR_APPLIED_SINGLE_DONOR_ASSIGNMENT"
    elif reported_ploidy in {"T", "TET", "TETRAPLOID", "HOMOTYPIC", "HETEROTYPIC"}:
        reason = "RECONCILED_PLOIDY_CONFLICT"
    elif not applied and current_ploidy in {"T", "TET", "TETRAPLOID", "HOMOTYPIC"}:
        reason = "CURRENT_PLOIDY_CONFLICT"
    elif evidence not in {"RNA_STRONG", "RNA_ATAC_STRONG_CONCORDANT", "RNA_ATAC_DEMUX_CONCORDANT_RESOLVED"}:
        reason = "OCCUPANCY_OR_DONOR_EVIDENCE_INSUFFICIENT_OR_CONFLICTING"
    elif result["ploidy_basis"] == "QC_PASS_HIGH_TETRAPLOID_NN":
        reason = "CONFLICTING_TETRAPLOID_EVIDENCE"
    elif capture_barcode_key(row.get("barcode"), row.get("library"))[1] is None:
        reason = "PHYSICAL_CAPTURE_UNRESOLVED"
    elif row.get("capture_ploidy_context") == "UNKNOWN":
        reason = "PHYSICAL_CAPTURE_SOURCE_UNRESOLVED"
    elif homotet:
        # Nuclear evidence identifies A in both A and A+A. Neither a low
        # expression-based NN score nor the shared cassette separates them.
        # These rows must not seed the leave-one-out diploid population.
        reason = HOMOTET_OR_DIPLOID
    elif "INCOMPLETE_METADATA" in routes:
        reason = "INCOMPLETE_CAPTURE_SOURCE_INFORMATION"
    elif "EXPLICIT" in routes:
        reason = DIPLOID_SOURCE_BASIS
    elif "FUSION_PARENT" in routes:
        reason = _PENDING_PARENT
    else:
        reason = "NO_DISTINGUISHABLE_DIPLOID_SOURCE_IN_CAPTURE"
    result.update(donor=donor, donor_evidence=evidence or "INSUFFICIENT_OR_CONFLICTING",
                  donor_assignment_basis=("APPLIED_CORRECTION" if applied else
                                         "RAW_SINGLE_DONOR" if native_single else "RECONCILED_SINGLE_DONOR_ONLY"),
                  diploid_support_basis=reason, diploid_supported=reason == DIPLOID_SOURCE_BASIS)
    return result


def supported_fusion_genotype(row, *, nn_confidence=None, joint=None, joint_min_llr=20.0, evidence_mode=None):
    """High-NN, fusion-compatible observations; physical culture membership still requires allocation evidence.

    An unresolved exact pair or a dosage-identical A+A cannot provide an
    independent fusion-occupancy anchor from concordant SNP counts and the NN.
    """
    genotype = canonical_genotype(row.get("reconciled_donor_genotype"))
    if len(set(donor_components(genotype))) != 2 or len(donor_components(genotype)) != 2:
        return ""
    corrected = (nn_pass(row.get("reassignment_applied")) and
                 reconciliation_action_class(row.get("final_action")) == "CHANGE" and
                 canonical_genotype(row.get("proposed_donor_genotype")) == genotype)
    if not corrected and (clean(row.get("original_demux_type")).upper() != "D"
            or canonical_genotype(row.get("original_demux_assignment")) != genotype):
        return ""
    if clean(row.get("reconciled_biological_ploidy")).upper() not in {"T", "TET", "TETRAPLOID"}:
        return ""
    prefix = "" if corrected else "current_"
    physical = "proposed_physical_state" if corrected else "current_physical_state"
    if physical in row and clean(row.get(physical)) != "SINGLE_CELL":
        return ""
    if not _nuclear_evidence(row, genotype, joint, joint_min_llr, evidence_mode):
        return ""
    occupancy = row.get("occupancy_resolution_status" if corrected else "current_occupancy_status")
    if (occupancy == EMPIRICAL_FUSION or
            row.get(prefix + "empirical_ploidy_compatibility") == "FUSION_PROXY_LIKE" or
            _ploidy(row, nn_confidence)["ploidy_basis"] == "QC_PASS_HIGH_TETRAPLOID_NN"):
        return genotype
    return ""
