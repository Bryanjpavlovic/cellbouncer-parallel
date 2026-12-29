#!/usr/bin/env python3
"""Symmetric nomination and explicitly scoped assay evidence.

Likelihoods are compared only within their assay. These are configurable
decision predicates, not probabilities of a correct identity. Final Brier
ranking is performed on a declared common site design by the native scorer.
"""
import json
import math
from pathlib import Path
from collections import Counter, defaultdict
from functools import lru_cache

from identity_reconciliation_common import canonical_genotype, clean, donor_components, ffloat
from identity_replay_context import active as replay_active, policy as replay_policy


ALLOWED = {"SINGLET_IDENTITY_CANDIDATE", "BIOLOGICAL_SINGLE_CELL_ALLOWED", "LEGAL", "ALLOWED"}
BAD_FITS = {"FAIL", "FAILED", "MODEL_FAILED", "FIT_FAILED", "ERROR",
            "NONCONVERGED", "INVALID", "INVALID_PROFILE", "NO_ADEQUATE_FIT"}
# These native RNA statuses reject the requested nuisance fit. They are not
# weak passing fits: fit_selected_candidate publishes its production likelihood
# only when fit_success is true. Keep the rival in the certification check and
# expose the known lack of an adequate fit instead of a schema UNKNOWN.
RNA_NO_ADEQUATE_FIT_STATUSES = {
    "TWO_DIMENSIONAL_BOUNDARY_PROFILE_SUPPORT_TOO_WEAK",
    "TWO_DIMENSIONAL_BOUNDARY_PROFILE_TOO_BROAD",
    "BOUNDARY_LIKELIHOOD_SUPPORT_TOO_WEAK",
    "UNIDENTIFIABLE_WEAK_C_LIKELIHOOD",
    "UNIDENTIFIABLE_FLAT_C_LIKELIHOOD",
    "UNIDENTIFIABLE_FLAT_PROFILE_C_LIKELIHOOD",
    "UNIDENTIFIABLE_NEARLY_FLAT_PROFILE_C_LIKELIHOOD",
}


def number(row, *keys, default=math.nan):
    for key in keys:
        value = ffloat(row.get(key))
        if math.isfinite(value):
            return value
    return default


def likelihood(row, assay):
    return number(row, "atac_log_likelihood", "log_likelihood") if assay == "atac" else number(row, "rna_log_likelihood", "nuclear_log_likelihood", "log_likelihood")


def nn_pass(value):
    """An absent or unrecognised NN result is never a passing result."""
    return clean(value).upper() in {"1", "TRUE", "YES", "PASS", "PASSED", "QC_PASS", "OK"}


def _token(value):
    # UNAVAILABLE is an enum here, not a missing-value spelling to discard.
    return str(value or "").strip().upper()


def _producer_state(row, assay):
    """Preserve explicit producer limitations before inspecting finite scores."""
    fields = ("fit_status", "score_status", f"{assay}_fit_status",
              f"{assay}_score_status", "nuclear_score_status" if assay == "rna"
              else "atac_status")
    if assay == "rna":
        fields += ("rna_candidate_fit_status",)
    tokens = {_token(row.get(key)) for key in fields} - {"", "NA", ".", "NONE"}
    if any(token.endswith("NO_ADEQUATE_FIT") for token in tokens):
        return "NO_ADEQUATE_FIT"
    if any(token in BAD_FITS or any(part in token for part in (
            "FAILED", "INVALID", "UNSUPPORTED", "NONCONVERGED")) for token in tokens):
        return "MODEL_FAILED"
    if tokens & {"NOT_REQUESTED", "ATAC_NOT_REQUESTED", "RNA_NOT_REQUESTED"}:
        return "NOT_REQUESTED"
    if tokens & {"MISSING", "UNAVAILABLE", "ATAC_UNAVAILABLE", "RNA_UNAVAILABLE", "NUCLEAR_UNAVAILABLE",
                 "NOT_EVALUATED", "NOT_MEASURED"}:
        return "MISSING"
    if tokens & {"INSUFFICIENT", "ATAC_INSUFFICIENT", "RNA_INSUFFICIENT", "NUCLEAR_INSUFFICIENT",
                 "LOW_EVIDENCE", "NO_OBSERVATIONS", "NO_COMMON_EVIDENCE", "NO_DISTINGUISHING_EVIDENCE",
                 "PANEL_NONDISCRIMINATING", "GENOTYPE_EQUIVALENT_ON_OBSERVED_SITES"}:
        return "INSUFFICIENT"
    normal = {"PASS", "PASSED", "OK", "AVAILABLE", "SUCCESS", "CONVERGED",
              "ATAC_SUPPORTS_ALTERNATIVE", "ATAC_SUPPORTS_CURRENT",
              "ATAC_NONDISCRIMINATING", "NONDISCRIMINATING", "LIMITED_EVIDENCE"}
    rejected = RNA_NO_ADEQUATE_FIT_STATUSES if assay == "rna" else set()
    if tokens - normal - rejected:
        return "UNKNOWN"
    if tokens & rejected:
        return "NO_ADEQUATE_FIT"
    return ""


def _tie_tolerance(policy):
    tolerance = float(policy.get("identity_likelihood_tie_tolerance", 1e-9))
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("identity_likelihood_tie_tolerance must be finite and nonnegative")
    return tolerance


@lru_cache(maxsize=8192)
def _genotype_expectation_key(genotype):
    """A and A+A have equal donor dosage; their tie is a ploidy question."""
    counts = Counter(donor_components(genotype))
    divisor = 0
    for count in counts.values():
        divisor = math.gcd(divisor, count)
    return tuple((donor, count // divisor) for donor, count in sorted(counts.items()))


def _context_matches(assay, left, right):
    fields = (("selected_ambient_profile", "rna_score_model") if assay == "rna" else
              ("atac_ambient_profile_id", "atac_selected_endpoint", "atac_comparison_model"))
    return all(clean(left.get(field)) == clean(right.get(field)) for field in fields)


def _candidate_fit_state(row, assay):
    """Nomination follows native candidate fit, not its old-current pair gate."""
    if not row:
        return "MISSING"
    if assay == "atac" and clean(row.get("atac_ambient_status")):
        value = _token(row.get("atac_ambient_status"))
        if value in {"PASS", "UPPER_BOUNDARY"}:
            return ""
        if value in {"WEAKLY_IDENTIFIED", "UNIDENTIFIABLE"}:
            return "LIMITED"
        if value in {"NO_CALLABLE_FRAGMENTS", "NO_COMMON_EVIDENCE"}:
            return "INSUFFICIENT"
        return "MODEL_FAILED"
    if assay == "rna" and (clean(row.get("rna_candidate_fit_status")) or clean(row.get("fit_status"))):
        return _producer_state({"fit_status": row.get("rna_candidate_fit_status") or row.get("fit_status")}, assay)
    return _producer_state(row, assay)


def _winner_evidence(assay, winners, decision_candidates, scores, folds, policy,
                     current_genotype):
    """Certify the top genotype class against all legal non-equivalent rivals."""
    if not winners:
        states = {_candidate_fit_state(scores.get(clean(c.get("hypothesis_id")), {}), assay)
                  for c in decision_candidates.values()}
        for state in ("MODEL_FAILED", "NO_ADEQUATE_FIT", "UNKNOWN", "INSUFFICIENT", "NOT_REQUESTED"):
            if state in states:
                return state
        return "MISSING"
    winner = winners[0]
    winner_hid = clean(decision_candidates[winner].get("hypothesis_id"))
    winner_row = scores.get(winner_hid, {})
    classes = {_genotype_expectation_key(g) for g in decision_candidates}
    limited = False
    for genotype, candidate in decision_candidates.items():
        score = scores.get(clean(candidate.get("hypothesis_id")), {})
        state = _candidate_fit_state(score, assay)
        if state in {"MODEL_FAILED", "NO_ADEQUATE_FIT", "UNKNOWN"}:
            return state
        if state in {"MISSING", "NOT_REQUESTED"} or not math.isfinite(likelihood(score, assay)):
            return "MODEL_FAILED"
        if not _context_matches(assay, winner_row, score):
            return "MODEL_FAILED"
        limited |= state == "LIMITED"
    if len(classes) < 2:
        return "INSUFFICIENT"
    # Legacy two-class data already contains the complete current/alternative
    # pair; retain that exact evidence contract without inventing extra data.
    native = folds.get(winner_hid, {}) if assay == "rna" else winner_row
    scope_key = "competition_scope" if assay == "rna" else "atac_competition_scope"
    if not clean(native.get(scope_key)):
        if len(classes) != 2 or current_genotype not in decision_candidates:
            return "MODEL_FAILED"
        if _genotype_expectation_key(winner) == _genotype_expectation_key(current_genotype):
            rivals = [g for g in decision_candidates if _genotype_expectation_key(g) != _genotype_expectation_key(winner)]
            values = [pair_state(assay, scores.get(clean(decision_candidates[current_genotype].get("hypothesis_id")), {}),
                                 scores.get(clean(decision_candidates[g].get("hypothesis_id")), {}),
                                 folds.get(clean(decision_candidates[g].get("hypothesis_id")), {}), policy)
                      for g in rivals]
            wanted = "CURRENT"
        else:
            values = [pair_state(assay, scores.get(clean(decision_candidates[current_genotype].get("hypothesis_id")), {}),
                                 winner_row, folds.get(winner_hid, {}), policy)]
            wanted = "PROPOSAL"
        if all(value == "STRONG_" + wanted for value in values):
            return "WEAK" if limited else "STRONG"
        for limitation in ("MODEL_FAILED", "NO_ADEQUATE_FIT", "UNKNOWN", "INFORMATIVE_AMBIGUOUS",
                           "MISSING", "NOT_REQUESTED", "INSUFFICIENT"):
            if limitation in values:
                return limitation
        return "WEAK"
    if clean(native.get(scope_key)) != "ALL_NON_EQUIVALENT":
        return "MODEL_FAILED"
    status = _token(native.get("competition_status" if assay == "rna" else "atac_competition_status"))
    ambiguous_top = status in {"AMBIGUOUS_TOP", "AMBIGUOUS_TOP_IDENTITY_CLASSES"}
    if status != "COMPLETE" and not ambiguous_top:
        return "MODEL_FAILED"
    if len({_genotype_expectation_key(g) for g in winners}) != 1 and not ambiguous_top:
        return "MODEL_FAILED"
    expected = len(classes) - 1
    if assay == "rna":
        if (number(native, "competition_candidate_count") != len(decision_candidates) or
                number(native, "competition_rival_count") != expected or
                number(native, "competition_evaluated_rival_count") != expected):
            return "MODEL_FAILED"
        native_winner = canonical_genotype(native.get("competition_winner_genotype"))
        if (native_winner not in winners or clean(native.get("competition_winner_hypothesis_id")) !=
                clean(decision_candidates[native_winner].get("hypothesis_id"))):
            return "MODEL_FAILED"
        depth = number(native, "competition_min_discriminating_depth")
        sites = number(native, "competition_min_discriminating_sites")
        delta = number(native, "competition_min_delta_ll")
    else:
        if (number(native, "atac_competition_expected_rival_count") != expected or
                number(native, "atac_competition_rival_count") != expected):
            return "MODEL_FAILED"
        depth = number(native, "atac_competition_min_discriminating_fragments")
        sites = math.nan
        delta = number(native, "atac_delta_ll_vs_nearest_rival")
    rival_lls = [likelihood(scores[clean(c.get("hypothesis_id"))], assay)
                 for g, c in decision_candidates.items()
                 if _genotype_expectation_key(g) != _genotype_expectation_key(winner)]
    expected_delta = likelihood(winner_row, assay) - max(rival_lls)
    if (not math.isfinite(delta) or not math.isclose(delta, expected_delta, rel_tol=1e-9,
            abs_tol=_tie_tolerance(policy)) or not math.isfinite(depth) or depth < 0):
        return "MODEL_FAILED"
    low = float(policy.get("nuclear_low_information_depth", 500) if assay == "rna"
                else policy.get("atac_min_informative_fragments", 20))
    if ambiguous_top:
        # A literal likelihood tie is not automatically informative ambiguity.
        # Check the tied top classes themselves, not a possibly sparse distant
        # rival that supplies the global minimum. All top-v-row pairs use the
        # same deterministic representative and remain diagnostic only.
        representative = canonical_genotype(native.get("competition_winner_genotype") if assay == "rna"
                                             else native.get("atac_winner_donor_genotype"))
        if representative not in winners:
            return "MODEL_FAILED"
        for genotype in winners:
            if _genotype_expectation_key(genotype) == _genotype_expectation_key(representative):
                continue
            hid = clean(decision_candidates[genotype].get("hypothesis_id"))
            pair = folds.get(hid, {}) if assay == "rna" else scores.get(hid, {})
            pair_status = _token(pair.get("winner_pair_comparison_status") if assay == "rna"
                                 else pair.get("atac_winner_comparison_status"))
            pair_depth = number(pair, "winner_pair_discriminating_depth" if assay == "rna"
                                else "atac_winner_discriminating_fragments")
            if pair_status not in {"INFORMATIVE", "COMPLETE", "GENOTYPE_EQUIVALENT_ON_OBSERVED_SITES", "NO_COMMON_EVIDENCE", "NO_DISTINGUISHING_EVIDENCE"} or not math.isfinite(pair_depth) or pair_depth < 0:
                return "MODEL_FAILED"
            if pair_depth >= low:
                return "INFORMATIVE_AMBIGUOUS"
        return "INSUFFICIENT"
    if depth < low or (math.isfinite(sites) and sites == 0):
        return "INSUFFICIENT"
    threshold = float(policy.get("nuclear_strong_delta_ll" if assay == "rna" else "atac_support_delta_ll", 100))
    strong = delta >= threshold and not limited
    if assay == "rna":
        strong = (strong and depth >= float(policy.get("nuclear_min_informative_depth", 5000))
                  and number(native, "competition_min_depth_normalized_delta") >= float(policy.get("nuclear_strong_depth_normalized_delta", .01))
                  and number(native, "competition_min_fold_evaluable_count", default=0) >= int(policy.get("site_fold_min_evaluable", 4))
                  and number(native, "competition_min_fold_support_fraction", default=-1) >= float(policy.get("site_fold_support_fraction", .8)))
    return "STRONG" if strong else "WEAK"


def _winner_opposition(assay, selected, winners, by_g, scores, folds, policy):
    """Retain an assay's exclusion of selected even if its top identity is ambiguous."""
    selected_hid = clean(by_g[selected].get("hypothesis_id"))
    native = folds.get(selected_hid, {}) if assay == "rna" else scores.get(selected_hid, {})
    if assay == "rna":
        status = _token(native.get("winner_pair_comparison_status"))
        winner = canonical_genotype(native.get("competition_winner_genotype"))
        depth = number(native, "winner_pair_discriminating_depth")
    else:
        status = _token(native.get("atac_winner_comparison_status"))
        winner = canonical_genotype(native.get("atac_winner_donor_genotype"))
        depth = number(native, "atac_winner_discriminating_fragments")
    if not status:
        return "UNKNOWN"
    if winner not in winners:
        return "MODEL_FAILED"
    if status in {"NO_COMMON_EVIDENCE", "GENOTYPE_EQUIVALENT_ON_OBSERVED_SITES", "NO_DISTINGUISHING_EVIDENCE"}:
        return "INSUFFICIENT"
    if status not in {"COMPLETE", "INFORMATIVE", "PASS"} or not math.isfinite(depth) or depth < 0:
        return "MODEL_FAILED"
    low = float(policy.get("nuclear_low_information_depth", 500) if assay == "rna"
                else policy.get("atac_min_informative_fragments", 20))
    if depth < low:
        return "INSUFFICIENT"
    delta = likelihood(scores[clean(by_g[winner].get("hypothesis_id"))], assay) - likelihood(scores.get(selected_hid, {}), assay)
    return "INFORMATIVE" if math.isfinite(delta) and delta > _tie_tolerance(policy) else "INFORMATIVE_AMBIGUOUS"


def pair_state(assay, current, alternative, fold, policy):
    """Evidence for the proposed endpoint relative to current, in one assay."""
    if not alternative or not current:
        return "MISSING"
    if not _context_matches(assay, current, alternative):
        # Both absent permits legacy raw-score compatibility; a one-sided or
        # mismatched profile cannot prove common nuisance conditions.
        return "MODEL_FAILED"
    producer_states = {_producer_state(row, assay) for row in (current, alternative)}
    for state in ("NO_ADEQUATE_FIT", "MODEL_FAILED", "UNKNOWN", "NOT_REQUESTED",
                  "MISSING", "INSUFFICIENT"):
        if state in producer_states:
            return state
    left, right = likelihood(current, assay), likelihood(alternative, assay)
    delta = right-left if math.isfinite(left) and math.isfinite(right) else number(
        alternative, f"{assay}_delta_ll_vs_current", "delta_ll_vs_current")
    depth_keys = (("pair_discriminating_depth", "atac_informative_depth",
                   "informative_depth", "fragments_used") if assay == "atac" else
                  ("pair_discriminating_depth", "nuclear_informative_depth", "informative_depth"))
    depth = number(alternative, *depth_keys, default=0)
    sites = number(alternative, "pair_discriminating_sites", "discriminating_sites")
    if assay == "rna":
        sites = number(fold, "pair_discriminating_sites", default=sites)
        depth = number(fold, "pair_discriminating_depth", default=depth)
    if (math.isfinite(sites) and sites < 0) or depth < 0:
        return "MODEL_FAILED"
    if math.isfinite(sites) and sites == 0:
        return "INSUFFICIENT"
    if not math.isfinite(delta):
        return "MODEL_FAILED" if depth > 0 else "INSUFFICIENT"
    # Losing is not low information. A finite informative tie is ambiguous.
    low = float(policy.get("nuclear_low_information_depth", 500)) if assay == "rna" else float(policy.get("atac_min_informative_fragments", 20))
    if depth < low:
        return "INSUFFICIENT"
    if assay == "rna":
        threshold = float(policy.get("nuclear_strong_delta_ll", 100))
        norm = abs(delta) / depth if depth else 0.0
        if delta < 0:
            frac = number(fold, "fold_current_support_fraction")
            if not math.isfinite(frac):
                count = number(fold, "folds_supporting_current")
                evaluable = number(fold, "folds_evaluable")
                frac = count / evaluable if math.isfinite(count) and evaluable > 0 else math.nan
        else:
            frac = number(fold, "fold_support_fraction")
        strong = (abs(delta) >= threshold
                  and norm >= float(policy.get("nuclear_strong_depth_normalized_delta", .01))
                  and depth >= float(policy.get("nuclear_min_informative_depth", 5000))
                  and number(fold, "folds_evaluable", default=0) >= int(policy.get("site_fold_min_evaluable", 4))
                  and math.isfinite(frac) and 0 <= frac <= 1
                  and frac >= float(policy.get("site_fold_support_fraction", .8)))
    else:
        threshold = float(policy.get("atac_support_delta_ll", 100))
        raw_status = _token(alternative.get("atac_status"))
        strong = abs(delta) >= threshold
        # A stricter producer verdict cannot be promoted by this adapter.
        if raw_status and raw_status not in {"ATAC_SUPPORTS_ALTERNATIVE", "ATAC_SUPPORTS_CURRENT", "PASS", "OK"}:
            strong = False
    if abs(delta) <= _tie_tolerance(policy):
        return "INFORMATIVE_AMBIGUOUS"
    return ("STRONG_" if strong else "WEAK_") + ("PROPOSAL" if delta > 0 else "CURRENT")


def upstream_donor_anchor(current, assignment, diagnostic, minimum_llr=20.0):
    """Recover a native resolved demux call as prior evidence for donor composition only.

    The demux winner is resolved only with positive maximin and complete
    comparisons. Use the direct-runner LLR floor from the joint demux caller.
    Ploidy flags and tetra_refine's roster-derived confidence do not enter.
    """
    if not assignment or not diagnostic or not nn_pass(diagnostic.get("selection_resolved")):
        return ""
    barcode = clean(assignment.get("barcode"))
    donor = canonical_genotype(assignment.get("assignment"))
    if not barcode or barcode != clean(diagnostic.get("barcode")) or not donor:
        return ""
    if (_genotype_expectation_key(current) != _genotype_expectation_key(donor)
            or donor != canonical_genotype(diagnostic.get("assignment"))
            or donor != canonical_genotype(diagnostic.get("candidate_identity"))):
        return ""
    kind = clean(assignment.get("type")).upper()
    if (kind != clean(diagnostic.get("singlet_doublet")).upper()
            or (kind, len(donor_components(donor))) not in {("S", 1), ("D", 2)}):
        return ""
    runner_state = _token(diagnostic.get("runnerup_comparison_state"))
    worst_state = _token(diagnostic.get("worst_comparison_state"))
    min_margin = number(diagnostic, "min_margin")
    runner_llr = number(diagnostic, "llr_vs_runner_up")
    if (runner_state != "PRESENT_NONZERO" or worst_state != "PRESENT_NONZERO"
            or _token(diagnostic.get("missing_comparison_alternatives")) != "NONE"
            or not (number(assignment, "score") > 0 and min_margin > 0)
            or not (runner_llr >= minimum_llr and number(diagnostic, "total_depth") > 0)):
        return ""
    if clean(diagnostic.get("maximin_score")) and not number(diagnostic, "maximin_score") > 0:
        return ""
    return canonical_genotype(current)


def _exact_donor_vote(assay, retained, rival, baseline, by_g, scores, folds, policy):
    """Grade the two named nuclear endpoints. A menu-wide winner alone cannot vote."""
    left_id = clean(by_g[retained].get("hypothesis_id"))
    right_id = clean(by_g[rival].get("hypothesis_id"))
    left, right = scores.get(left_id, {}), scores.get(right_id, {})
    if not left or not right:
        return "MISSING"
    if not _context_matches(assay, left, right):
        return "MODEL_FAILED"
    if any(canonical_genotype(record.get("current_donor_genotype")) not in ("", baseline)
           for record in (by_g[retained], by_g[rival], left, right)):
        return "MODEL_FAILED"
    limited = False
    for endpoint in (left, right):
        state = _candidate_fit_state(endpoint, assay)
        if state == "LIMITED":
            limited = True
        elif state:
            return state
    ll_delta = likelihood(right, assay) - likelihood(left, assay)
    if not math.isfinite(ll_delta):
        return "MODEL_FAILED"
    if _genotype_expectation_key(retained) == _genotype_expectation_key(rival):
        return "INSUFFICIENT"

    baseline_pair = retained == baseline
    if assay == "atac":
        if baseline_pair:
            depth = number(right, "pair_discriminating_depth")
        else:
            depth = math.nan
            for row, other, other_id in ((left, rival, right_id), (right, retained, left_id)):
                for scope in ("winner", "nearest_rival"):
                    if (clean(row.get(f"atac_{scope}_hypothesis_id")) == other_id
                            and canonical_genotype(row.get(f"atac_{scope}_donor_genotype")) == other):
                        status_field = "atac_winner_comparison_status" if scope == "winner" else "atac_nearest_rival_status"
                        if _token(row.get(status_field)) in {"PASS", "COMPLETE", "INFORMATIVE", "AVAILABLE"}:
                            depth = number(row, f"atac_{scope}_discriminating_fragments")
                            break
                if math.isfinite(depth):
                    break
        if not math.isfinite(depth) or depth < float(policy.get("atac_min_informative_fragments", 20)):
            return "INSUFFICIENT"
        if abs(ll_delta) < float(policy.get("atac_support_delta_ll", 100)) or abs(ll_delta) <= _tie_tolerance(policy):
            return "INSUFFICIENT"
        strength = "WEAK" if limited else "STRONG"
        return strength + ("_PROPOSAL" if ll_delta > 0 else "_CURRENT")

    if baseline_pair:
        pair, scope, sign = folds.get(right_id, {}), "pair", 1
        positive, negative = "fold_support_fraction", "fold_current_support_fraction"
        fold_count = "folds_evaluable"
    else:
        pair = None
        for candidate_id, other, other_id, sign in ((right_id, retained, left_id, 1),
                                                   (left_id, rival, right_id, -1)):
            data = folds.get(candidate_id, {})
            if (clean(data.get("nearest_rival_hypothesis_id")) == other_id and
                    canonical_genotype(data.get("nearest_rival_donor_genotype")) == other):
                pair = data
                break
        if pair is None:
            return "INSUFFICIENT"
        scope = "nearest_pair"
        positive, negative = "nearest_fold_candidate_support_fraction", "nearest_fold_rival_support_fraction"
        fold_count = "nearest_fold_evaluable_count"
    if _token(pair.get(scope + "_comparison_status")) not in {"PASS", "COMPLETE", "INFORMATIVE"}:
        return "INSUFFICIENT"
    delta = number(pair, "pair_common_delta_ll" if baseline_pair else "nearest_common_delta_ll")
    depth = number(pair, scope + "_discriminating_depth")
    sites = number(pair, scope + "_discriminating_sites")
    fraction = number(pair, positive if delta > 0 else negative)
    if (not math.isfinite(delta) or not math.isfinite(depth) or not math.isfinite(sites) or sites <= 0
            or depth < float(policy.get("nuclear_low_information_depth", 500))
            or number(pair, fold_count, default=0) < int(policy.get("site_fold_min_evaluable", 4))
            or not (float(policy.get("site_fold_support_fraction", .8)) <= fraction <= 1)):
        return "INSUFFICIENT"
    delta *= sign
    # Fold evidence and the fitted likelihood use different nuisance models.
    # An endpoint requires support from both on their respective scales.
    magnitude = min(abs(delta), abs(ll_delta))
    if delta * ll_delta < 0 and magnitude >= float(policy.get("nuclear_strong_delta_ll", 100)):
        return "INFORMATIVE_AMBIGUOUS"
    if delta * ll_delta <= 0 or abs(delta) <= _tie_tolerance(policy):
        return "INSUFFICIENT"
    if (magnitude >= float(policy.get("nuclear_strong_delta_ll", 100))
            and depth >= float(policy.get("nuclear_min_informative_depth", 5000))
            and magnitude / depth >= float(policy.get("nuclear_strong_depth_normalized_delta", .01))):
        strength = "STRONG"
    elif magnitude >= float(policy.get("nuclear_suggestive_delta_ll", 20)):
        strength = "WEAK"
    else:
        return "INSUFFICIENT"
    return strength + ("_PROPOSAL" if delta > 0 else "_CURRENT")


def release_vote_policy(manifest, measurements):
    if replay_active():
        return dict(replay_policy())
    from evidence_files import json_digest, persistent_stamp
    from identity_reconciliation_common import DEFAULT_IDENTITY_POLICY, DEFAULT_IDENTITY_POLICY_SHA256, POLICY_VERSION

    policy = manifest.get("decision_thresholds")
    if policy is None and manifest["policy_sha256"] == DEFAULT_IDENTITY_POLICY_SHA256:
        policy = DEFAULT_IDENTITY_POLICY
    if policy is None:
        # Older custom-policy manifests retain the actual policy file and effective digest.
        for name, stamp in measurements.items():
            if not name.endswith(".json") or stamp[-1] is None or name.endswith(".capture_keys.json"):
                continue
            path = Path(name)
            if persistent_stamp(path) != stamp:
                continue
            try:
                overrides = json.loads(path.read_text())
            except (UnicodeError, ValueError):
                continue
            if isinstance(overrides, dict):
                candidate = {**DEFAULT_IDENTITY_POLICY, **overrides, "policy_version": POLICY_VERSION}
                if json_digest(candidate) == manifest["policy_sha256"]:
                    policy = candidate
                    break
    if policy is None or json_digest(policy) != manifest["policy_sha256"]:
        raise ValueError("Cannot verify the saved donor thresholds")
    return dict(policy)


def release_pair_votes(decisions_root, library, *, candidate_audit=None):
    """Load the measured likelihoods/folds once per capture, using the decision generation's policy.

    The returned per-barcode callable grades exactly (left, right). CURRENT means
    left even when neither endpoint is the original demux assignment.
    """
    from evidence_files import persistent_stamp
    from atac_ambient import MODELS, model_version
    from identity_reconciliation import (_capture_assay_tables, _assay_barcode_index, _align_assay_barcode_keys,
                                         _demux_donor_anchors, capture_roster, metadata_map)
    from identity_reconciliation_common import capture_barcode_key, iter_tsv, _diploid_capture_rivals, read_assignments

    manifest = json.loads((Path(decisions_root) / "reconciliation_manifest.json").read_text())
    measurements = manifest["input_generations"]["measurements"]
    mode = manifest["evidence_mode"]
    if mode not in {"rna", "rna-atac"}:
        raise ValueError(f"Unknown evidence mode for {library}: {mode}")
    policy = release_vote_policy(manifest, measurements)

    suffixes = ["identity_candidates.tsv.gz", "identity_hypothesis_scores.tsv.gz", "identity_site_fold_scores.tsv.gz",
                "ambient_candidate_fits.tsv"]
    if mode == "rna-atac":
        suffixes.append("atac_identity_scores.tsv.gz")
    paths = {}
    for suffix in suffixes:
        names = [Path(name) for name in measurements if Path(name).name == f"{library}.{suffix}"]
        if len(names) != 1:
            raise ValueError(f"{library}: expected one recorded {suffix}")
        paths[suffix] = names[0]
    for suffix in ("assignments", "diagnostics.gz"):
        names = [Path(name) for name in measurements if Path(name).name == f"{library}_demuxed.{suffix}"]
        if len(names) > 1:
            raise ValueError(f"{library}: ambiguous demux {suffix} source")
        if names:
            paths[suffix] = names[0]
    def verify_source_paths():
        for suffix, path in paths.items():
            if replay_active():
                # Optional producer products may have been absent in the original run.
                # Required assay tables are read below and report their actual path.
                if suffix not in {"assignments", "diagnostics.gz", "ambient_candidate_fits.tsv"} and not path.is_file():
                    raise FileNotFoundError(f"Saved donor data is unavailable: {path}")
                continue
            try:
                stamp = persistent_stamp(path)
            except FileNotFoundError:
                stamp = [str(path), None]
            if stamp != measurements[str(path)]:
                raise ValueError(f"Saved donor data changed: {path}")
    verify_source_paths()
    nuclear_root = paths["identity_hypothesis_scores.tsv.gz"].parent
    if any(paths[k].parent != nuclear_root for k in ("identity_site_fold_scores.tsv.gz", "ambient_candidate_fits.tsv")):
        raise ValueError(f"{library}: incompatible nuclear file locations")
    atac_root = paths["atac_identity_scores.tsv.gz"].parent if mode == "rna-atac" else None
    candidates, rna, folds, atac = _capture_assay_tables(
        library, None, paths["identity_candidates.tsv.gz"].parent, nuclear_root, atac_root, mode)
    anchors = {}
    if all(k in paths and (paths[k].is_file() if replay_active() else measurements[str(paths[k])][-1] is not None)
           for k in ("assignments", "diagnostics.gz")):
        prefix = str(paths["assignments"]).removesuffix(".assignments")
        if str(paths["diagnostics.gz"]) != prefix + ".diagnostics.gz":
            raise ValueError(f"{library}: assignment and diagnostic paths do not identify the same demux")
        anchors = _align_assay_barcode_keys(
            _demux_donor_anchors(prefix, read_assignments(str(paths["assignments"]))), candidates, library)
    verify_source_paths()
    aliases = _assay_barcode_index(candidates, library)
    ambient_rna = (paths["ambient_candidate_fits.tsv"].is_file() if replay_active() else
                   measurements[str(paths["ambient_candidate_fits.tsv"])][-1] is not None)
    context = "UNKNOWN"
    roster = local_pairs = frozenset()
    rosters = [Path(p) for p in measurements if Path(p).name == "library_expected_genotypes.tsv"]
    if len(rosters) == 1:
        roster_path, = rosters
        if not replay_active() and persistent_stamp(roster_path) != measurements[str(roster_path)]:
            raise ValueError(f"Saved capture roster changed: {roster_path}")
        context, roster = capture_roster(library, candidates, metadata_map(roster_path.parent).get(library, {}))
        if context == "DIPLOID_ONLY":
            local_pairs = _diploid_capture_rivals("|".join(sorted(roster))) - roster
    # The assessment flag can also be false because a release endpoint was
    # appended after the original menu was produced. The audit is the published
    # pre-cap inventory; it includes actual unscored rivals as well as kept ones.
    # Read the actual independently selected top identities, including tied
    # nominees, from the decision generation. The roster is used for ploidy
    # and eligibility only; it cannot nominate a challenger.
    nominations = {}
    nomination_states = {}
    decision_path = Path(decisions_root) / f"{library}.reconciled_cells.tsv.gz"
    have_nominations = False
    if decision_path.is_file():
        before = None if replay_active() else persistent_stamp(decision_path)
        for row in iter_tsv(str(decision_path)):
            if not replay_active() and not {"rna_best_identity", "atac_best_identity", "assay_nominated_identities"} <= row.keys():
                raise ValueError(f"{decision_path}: missing the recorded per-assay nominations")
            if row["library"] != library:
                raise ValueError(f"{decision_path}: misfiled donor nomination")
            key = capture_barcode_key(row["barcode"], library)
            if key in nominations:
                raise ValueError(f"{decision_path}: duplicate donor nomination for {key}")
            names = defaultdict(set)
            for assay in ("rna", "atac") if mode == "rna-atac" else ("rna",):
                g = canonical_genotype(row.get(assay + "_best_identity"))
                if g:
                    names[g].add(assay.upper() + "_NOMINEE")
            for value in clean(row.get("assay_nominated_identities")).split("|"):
                g = canonical_genotype(value)
                if g and g not in names:
                    names[g].add("RECORDED_ASSAY_NOMINEE")
            nominations[key] = names
            nomination_states[key] = {a: clean(row.get(a + "_identity_evidence_state")) for a in ("rna", "atac")}
        if not replay_active() and persistent_stamp(decision_path) != before:
            raise ValueError(f"Saved assay nominations changed during comparison: {decision_path}")
        have_nominations = True
    inventory = {}
    scored = {}
    technical_nominations = {}
    audit_legal = {}
    if candidate_audit is not None:
        audit_stamp = None if replay_active() else persistent_stamp(candidate_audit)
        for row in iter_tsv(str(candidate_audit)):
            if clean(row["library"]) != library:
                raise ValueError(f"{library}: wrong capture in candidate audit")
            key = aliases.get(capture_barcode_key(row["barcode"], library))
            if key is None:
                continue
            eligibility = row["candidate_eligibility"]
            donor = canonical_genotype(row["candidate_canonical"])
            sources = set(clean(row.get("candidate_source")).split(","))
            sources.update(clean(row.get("candidate_origin")).split(","))
            origins = {name for name in sources if name in {
                "AUDIT_CONSTRAINED_WINNER", "AUDIT_UNCONSTRAINED_WINNER", "ATAC_INDEPENDENT_WINNER",
                "ATAC_AUDIT_CONSTRAINED_WINNER", "ATAC_AUDIT_UNCONSTRAINED_WINNER"}}
            evidence = clean(row.get("native_audit_evidence"))
            for assay_source, record in (json.loads(evidence) if evidence else {}).items():
                if record.get("role") == "winner":
                    origins.add(assay_source + "_WINNER")
            technical = eligibility == "TECHNICAL_ONLY"
            barcode_key = capture_barcode_key(row["barcode"], library)
            if (donor and origins and barcode_key in nominations
                    and (not technical or context == "DIPLOID_ONLY" and len(set(donor_components(donor))) == 2)):
                nominations[barcode_key][donor].update(origins)
            if eligibility == "TECHNICAL_ONLY":
                # Keep an actually nominated two-donor mixture as a real
                # rival in a diploid capture. A roster alone cannot nominate it.
                if (context == "DIPLOID_ONLY" and donor and len(set(donor_components(donor))) == 2
                        and (clean(row.get("native_audit_evidence"))
                             or sources & {"CURRENT_DEMUX", "CURRENT_REFINED", "ATAC_INDEPENDENT_WINNER",
                                           "ATAC_INDEPENDENT_RUNNER", "RNA_EXPECTED_ROSTER_RUNNER"})):
                    technical_nominations.setdefault(key, set()).add(donor)
                continue
            if eligibility not in {"SET_ASIDE", "SCOREABLE"} or not donor:
                raise ValueError(f"{library}/{key}: invalid candidate audit entry {eligibility!r}")
            inventory.setdefault(key, set()).add(donor)
            if eligibility == "SCOREABLE":
                scored.setdefault(key, set()).add(donor)
            if clean(row.get("biological_admissibility")) in ALLOWED:
                audit_legal.setdefault(key, set()).add(donor)
        if not replay_active() and persistent_stamp(candidate_audit) != audit_stamp:
            raise ValueError(f"Saved candidate audit changed during comparison: {candidate_audit}")

    def for_cell(barcode):
        native_key = aliases.get(capture_barcode_key(barcode, library))
        menu = candidates.get(native_key, ())
        nominated_pairs = technical_nominations.get(native_key, set())
        by_donor = {}
        baselines = set()
        for candidate in menu:
            if clean(candidate.get("library")) not in (library, library.removeprefix("lib")):
                raise ValueError(f"{library}/{barcode}: cross-capture hypothesis")
            baseline = canonical_genotype(candidate.get("current_donor_genotype"))
            donor = canonical_genotype(candidate.get("donor_genotype"))
            if baseline:
                baselines.add(baseline)
            if donor and (donor == baseline or donor in local_pairs or donor in nominated_pairs
                          or clean(candidate.get("biological_admissibility")) in ALLOWED):
                if donor in by_donor and candidate["hypothesis_id"] != by_donor[donor]["hypothesis_id"]:
                    raise ValueError(f"{library}/{barcode}: ambiguous measured endpoint {donor}")
                by_donor[donor] = candidate
        if len(baselines) > 1:
            raise ValueError(f"{library}/{barcode}: multiple native reference donors")
        baseline = next(iter(baselines), "")
        tables = {"rna": rna.get(native_key, {}) if ambient_rna else {}}
        if mode == "rna-atac":
            tables["atac"] = atac.get(native_key, {})
        fold = folds.get(native_key, {})

        def fitted(assay, record):
            if not math.isfinite(likelihood(record, assay)):
                return False
            if assay == "rna":
                return bool(clean(record.get("rna_candidate_fit_status")))
            atac_model = record.get("atac_model_mode")
            return (atac_model in MODELS and record.get("atac_comparison_model") == model_version(atac_model, fixed=True)
                    and bool(clean(record.get("atac_ambient_profile_id")))
                    and bool(clean(record.get("atac_ambient_status")))
                    and 0 <= number(record, "atac_ambient_fraction") <= 1)

        def actual_endpoint(g):
            g = canonical_genotype(g)
            if g in by_donor:
                return g
            equivalent = [name for name in by_donor if _genotype_expectation_key(name) == _genotype_expectation_key(g)]
            return equivalent[0] if len(equivalent) == 1 else g

        def votes(left, right):
            left, right = actual_endpoint(left), actual_endpoint(right)
            if not baseline or left not in by_donor or right not in by_donor:
                return {assay: "MISSING" for assay in tables}
            # Most producer contrasts are relative to the original current genotype.
            reverse = right == baseline and left != baseline
            a, b = (right, left) if reverse else (left, right)
            result = {}
            for assay, scores in tables.items():
                endpoints = []
                for g in (a, b):
                    rec = scores.get(by_donor[g]["hypothesis_id"], {})
                    if rec and canonical_genotype(rec.get("donor_genotype")) != g:
                        raise ValueError(f"{library}/{barcode}: {assay} hypothesis does not identify {g}")
                    endpoints.append(rec)
                if not all(fitted(assay, r) for r in endpoints):
                    result[assay] = "MISSING"
                    continue
                state = _exact_donor_vote(assay, a, b, baseline, by_donor, scores, fold, policy)
                if (assay == "rna" and state == "INFORMATIVE_AMBIGUOUS"
                        and all(clean(endpoints[0].get(field)) for field in ("rna_score_model", "selected_ambient_profile"))
                        and _context_matches(assay, *endpoints)):
                    side = "CURRENT" if likelihood(endpoints[0], assay) > likelihood(endpoints[1], assay) else "PROPOSAL"
                    state += "_ADJUSTED_" + side
                if reverse and state.endswith(("_CURRENT", "_PROPOSAL")):
                    strength, endpoint = state.rsplit("_", 1)
                    state = strength + ("_PROPOSAL" if endpoint == "CURRENT" else "_CURRENT")
                result[assay] = state
            return result

        def has_native_pair(assay, left, right):
            # Fitted endpoints alone do not prove a common-observation contrast.
            left, right = actual_endpoint(left), actual_endpoint(right)
            if left not in by_donor or right not in by_donor:
                return False
            a, b = (right, left) if right == baseline else (left, right)
            ah, bh = (by_donor[g]["hypothesis_id"] for g in (a, b))
            scores = tables.get(assay, {})
            first, second = scores.get(ah, {}), scores.get(bh, {})
            if not all(fitted(assay, r) for r in (first, second)) or not _context_matches(assay, first, second):
                return False
            statuses = {"PASS", "INFORMATIVE", "COMPLETE", "AVAILABLE", "LOW_INFORMATION", "NO_COMMON_EVIDENCE",
                        "NO_DISTINGUISHING_EVIDENCE", "GENOTYPE_EQUIVALENT_ON_OBSERVED_SITES"}
            if a == baseline:
                if assay == "rna":
                    return _token(fold.get(bh, {}).get("pair_comparison_status")) in statuses
                return (math.isfinite(number(second, "pair_discriminating_depth")) and
                        number(second, "pair_discriminating_depth") >= 0)
            for sid, other_id, other in ((ah, bh, b), (bh, ah, a)):
                rec = fold.get(sid, {}) if assay == "rna" else scores.get(sid, {})
                if (assay == "rna" and clean(rec.get("competition_winner_hypothesis_id")) == other_id
                        and canonical_genotype(rec.get("competition_winner_genotype")) == other
                        and _token(rec.get("winner_pair_comparison_status")) in statuses):
                    return True
                prefixes = (("nearest_rival", "nearest_pair_comparison_status"),) if assay == "rna" else (
                    ("atac_winner", "atac_winner_comparison_status"), ("atac_nearest_rival", "atac_nearest_rival_status"))
                for prefix, status_col in prefixes:
                    if (clean(rec.get(prefix + "_hypothesis_id")) == other_id
                            and canonical_genotype(rec.get(prefix + "_donor_genotype")) == other
                            and _token(rec.get(status_col)) in statuses):
                        return True
            return False

        def native_pairs():
            """Enumerate exact contrasts represented by the saved native rows."""
            for donor, candidate in by_donor.items():
                hid = candidate["hypothesis_id"]
                atac_row = tables.get("atac", {}).get(hid, {})
                for other in (baseline, fold.get(hid, {}).get("nearest_rival_donor_genotype"),
                              atac_row.get("atac_winner_donor_genotype"),
                              atac_row.get("atac_nearest_rival_donor_genotype")):
                    other = canonical_genotype(other)
                    if other and other != donor:
                        yield donor, other
        # A partial or unmatched historical audit gives no proof of scope.
        # The caller still checks the actual native axis rows and capture roster.
        menu_names = {canonical_genotype(c.get("donor_genotype")) for c in menu}
        votes.assays = tuple(tables)
        anchor = anchors.get(native_key)
        votes.baseline_anchor = (baseline if anchor and _genotype_expectation_key(anchor) ==
                                 _genotype_expectation_key(baseline) else "")
        votes.native_pairs = native_pairs
        votes.has_native_pair = has_native_pair
        votes.legal_donors = frozenset(g for g, record in by_donor.items()
                                      if clean(record.get("biological_admissibility")) in ALLOWED)
        votes.measured_donors = frozenset(g for g, record in by_donor.items()
            if any(fitted(assay, scores.get(record["hypothesis_id"], {})) for assay, scores in tables.items()))
        votes.capture_ploidy_context = context
        votes.capture_expected_genotypes = frozenset(roster)
        votes.technical_nominations = frozenset(nominated_pairs)
        votes.occupancy_rivals = local_pairs | nominated_pairs
        votes.required_donors = None
        votes.audited_legal_donors = frozenset()
        if native_key in inventory and scored.get(native_key) == menu_names:
            votes.required_donors = inventory[native_key] | nominated_pairs | roster
            votes.audited_legal_donors = frozenset(audit_legal.get(native_key, ()))
        if have_nominations or replay_active():
            key = capture_barcode_key(barcode, library)
            if replay_active():
                fresh = choose_alternative(menu, baseline, tables.get("rna", {}), tables.get("atac", {}),
                                           fold, policy, mode, baseline_anchor=anchors.get(native_key))
                names = defaultdict(set)
                for donor, labels in nominations.get(key, {}).items():
                    names[donor].update(o for o in labels if not o.endswith("_NOMINEE"))
                for assay in tables:
                    donor = canonical_genotype(fresh.get(assay + "_best_identity"))
                    if donor:
                        names[donor].add(assay.upper() + "_NOMINEE")
                for value in clean(fresh.get("assay_nominated_identities")).split("|"):
                    donor = canonical_genotype(value)
                    if donor and donor not in names:
                        names[donor].add("RECORDED_ASSAY_NOMINEE")
                nominations[key] = names
                nomination_states[key] = {a: clean(fresh.get(a + "_identity_evidence_state")) for a in tables}
            if key not in nominations:
                raise ValueError(f"{library}/{barcode}: no saved nomination record for this barcode")
            saved = nominations[key]
            origins = {g: {o for o in labels if not o.endswith("_NOMINEE")} for g, labels in saved.items()}
            for assay, scores in tables.items():
                label = assay.upper() + "_NOMINEE"
                eligible = {g: c for g,c in by_donor.items() if g in votes.legal_donors}
                values = {g: likelihood(scores.get(c["hypothesis_id"], {}), assay) for g,c in eligible.items()
                          if _candidate_fit_state(scores.get(c["hypothesis_id"], {}), assay) in {"", "LIMITED", "INSUFFICIENT"}}
                values = {g: v for g,v in values.items() if math.isfinite(v)}
                span = max(values.values()) - min(values.values()) if values else 0.
                top_score = max(values.values(), default=-math.inf)
                top = [g for g,v in values.items() if top_score - v <= _tie_tolerance(policy)]
                state = nomination_states[key].get(assay, "")
                separated = span > _tie_tolerance(policy)
                informative = state.startswith(("STRONG_", "WEAK_")) or state == "INFORMATIVE_AMBIGUOUS"
                tied_measured = (len({_genotype_expectation_key(g) for g in top}) > 1 and
                                 _winner_evidence(assay, top, eligible, scores, fold, policy, baseline) == "INFORMATIVE_AMBIGUOUS")
                for donor, labels in saved.items():
                    if label in labels and (separated or informative or tied_measured):
                        origins[donor].add(label)
                    if "RECORDED_ASSAY_NOMINEE" in labels and donor in top and (separated or tied_measured):
                        origins[donor].add(assay.upper() + "_TIED_NOMINEE")
            votes.nomination_sources = {g: names for g,names in origins.items() if names}
            votes.required_donors = frozenset(votes.nomination_sources)
            votes.audited_legal_donors = frozenset(audit_legal.get(native_key, ()))
        return votes
    return for_cell


def _donor_challengers(current, alternatives, by_g, sources, folds, policy, baseline_anchor):
    """Test each nominated donor class against the retained endpoint; compare live replacements directly."""
    anchored = bool(baseline_anchor) and _genotype_expectation_key(baseline_anchor) == _genotype_expectation_key(current)
    if current not in by_g:
        # Without a matched baseline row there is no measured A-versus-rival
        # contrast. A verified upstream A can still account for that donor.
        return ("CURRENT_SUPPORTED", current, {}) if anchored else ("INSUFFICIENT", "", {})
    direct = {}
    classes = {}
    for donor in alternatives:
        key = _genotype_expectation_key(donor)
        if key == _genotype_expectation_key(current):
            continue
        classes.setdefault(key, donor)
    nominated = set(classes)
    # A lower-ranked donor can still credibly displace the baseline when the
    # nominal winner was measured at too few distinguishing sites. Do not use
    # easy, lower-ranked losing controls to establish that the baseline is good.
    for donor, candidate in by_g.items():
        key = _genotype_expectation_key(donor)
        if key in classes or key == _genotype_expectation_key(current) or clean(candidate.get("biological_admissibility")) not in ALLOWED:
            continue
        cid, aid = clean(candidate.get("hypothesis_id")), clean(by_g[current].get("hypothesis_id"))
        if any(likelihood(scores.get(cid, {}), assay) - likelihood(scores.get(aid, {}), assay)
               >= float(policy.get("nuclear_suggestive_delta_ll", 20) if assay == "rna"
                        else policy.get("atac_support_delta_ll", 100))
               for assay, scores in sources.items()):
            classes[key] = donor
    for donor in classes.values():
        direct[donor] = {assay: _exact_donor_vote(assay, current, donor, current, by_g, scores, folds, policy)
                         for assay, scores in sources.items()}
    discordant = [donor for donor, votes in direct.items() if "INFORMATIVE_AMBIGUOUS" in votes.values()]
    if discordant:
        # Retain an independently established baseline only if both the
        # measured common-site RNA direction and strong ATAC favor that same
        # baseline on every discordant comparison. Even a suggestive graded
        # vote for any other donor precludes this retention rule.
        if (anchored
                and all(direct[donor].get("rna") == "INFORMATIVE_AMBIGUOUS"
                        and direct[donor].get("atac") == "STRONG_CURRENT"
                        and number(folds.get(clean(by_g[donor].get("hypothesis_id")), {}),
                                   "pair_common_delta_ll") < 0 for donor in discordant)
                and not any(vote in {"STRONG_PROPOSAL", "WEAK_PROPOSAL"}
                            for votes in direct.values() for vote in votes.values())):
            return "CURRENT_SUPPORTED", current, direct
        return "CONFLICT", "", direct
    challenged = [g for g, v in direct.items() if "STRONG_PROPOSAL" in v.values()]
    supported_current = anchored or any("STRONG_CURRENT" in direct[classes[key]].values() for key in nominated)
    if not challenged:
        # A reproducible suggestive challenger with no countervailing direct
        # support for the baseline cannot be resolved by beating another donor.
        if any("WEAK_PROPOSAL" in votes.values() and "STRONG_CURRENT" not in votes.values()
               for votes in direct.values()):
            return "CONFLICT" if supported_current else "INSUFFICIENT", "", direct
        return ("CURRENT_SUPPORTED", current, direct) if supported_current else ("INSUFFICIENT", "", direct)

    def clear_proposal(votes):
        return ("STRONG_PROPOSAL" in votes.values() and "INFORMATIVE_AMBIGUOUS" not in votes.values()
                and not any(v.endswith("_CURRENT") for v in votes.values()))

    # A stable suggestive challenger can block a substitution until the chosen
    # endpoint is separated from it. It cannot initiate a substitution by itself.
    other_live = [g for g, votes in direct.items()
                  if any(v.endswith("_PROPOSAL") for v in votes.values())]
    supported = []
    for candidate in challenged:
        if not clear_proposal(direct[candidate]):
            continue
        for other in other_live:
            if other == candidate:
                continue
            votes = {assay: _exact_donor_vote(assay, other, candidate, current, by_g, scores, folds, policy)
                     for assay, scores in sources.items()}
            if not clear_proposal(votes):
                break
        else:
            supported.append(candidate)
    if len(supported) == 1:
        return "PROPOSAL_SUPPORTED", supported[0], direct
    return "CONFLICT", "", direct


def choose_alternative(candidates, current_genotype, rna, atac, folds, policy,
                       evidence_mode="rna", prior_proposal=None, baseline_anchor=None):
    """Nominate independently and retain contrast-specific assay opposition."""
    current_genotype = canonical_genotype(current_genotype)
    by_g = {}
    for candidate in candidates:
        genotype = canonical_genotype(candidate.get("donor_genotype"))
        if genotype and (genotype == current_genotype or clean(candidate.get("biological_admissibility")) in ALLOWED):
            if genotype in by_g and clean(by_g[genotype].get("hypothesis_id")) != clean(candidate.get("hypothesis_id")):
                raise ValueError("multiple hypothesis IDs for canonical genotype: " + genotype)
            by_g[genotype] = candidate
    legal = {g: c for g, c in by_g.items() if clean(c.get("biological_admissibility")) in ALLOWED}
    current_hid = clean(by_g.get(current_genotype, {}).get("hypothesis_id"))
    sources = {"rna": rna}
    if evidence_mode == "rna-atac":
        sources["atac"] = atac
    ranked = {}
    for assay, scores in sources.items():
        values = []
        for genotype, candidate in by_g.items():
            hid = clean(candidate.get("hypothesis_id")); score = scores.get(hid, {})
            scored_genotype = canonical_genotype(score.get("donor_genotype"))
            if scored_genotype and scored_genotype != genotype:
                raise ValueError(f"{assay.upper()} scored identity differs from candidate {hid}: {scored_genotype} != {genotype}")
            ll = likelihood(score, assay)
            # Old-current depth/nuisance gates must not censor independent
            # nominations. Their native fit validity is considered separately.
            if (genotype in legal and math.isfinite(ll) and _candidate_fit_state(score, assay)
                    in {"", "INSUFFICIENT", "LIMITED"}):
                values.append((genotype, ll))
        ranked[assay] = sorted(values, key=lambda item: (-item[1], item[0]))
    tolerance = _tie_tolerance(policy)
    top = {assay: [g for g, ll in values if values[0][1] - ll <= tolerance]
           for assay, values in ranked.items() if values}
    winner_strength = {assay: _winner_evidence(assay, top.get(assay, []), legal,
                        scores, folds, policy, current_genotype)
                       for assay, scores in sources.items()}
    nominees = {g for values in top.values() for g in values}
    alternatives = sorted(nominees - {current_genotype})
    if not alternatives:
        for values in ranked.values():
            others = [(g, ll) for g, ll in values if g != current_genotype]
            if others:
                alternatives.extend(g for g, ll in others if others[0][1] - ll <= tolerance)
        alternatives = sorted(set(alternatives))
    if not alternatives:
        alternatives = sorted(set(legal) - {current_genotype})

    def matches(genotype, winners):
        return any(_genotype_expectation_key(genotype) == _genotype_expectation_key(g) for g in winners)

    def states(genotype):
        hid = clean(by_g[genotype].get("hypothesis_id")); result = {}
        for assay, scores in sources.items():
            strength = winner_strength[assay]; winners = top.get(assay, [])
            if not winners:
                result[assay] = strength
            elif matches(genotype, winners):
                result[assay] = strength + "_PROPOSAL" if strength in {"STRONG", "WEAK"} else strength
            elif matches(current_genotype, winners) and strength in {"STRONG", "WEAK"}:
                result[assay] = strength + "_CURRENT"
            elif strength in {"MODEL_FAILED", "NO_ADEQUATE_FIT", "MISSING", "NOT_REQUESTED", "UNKNOWN"}:
                result[assay] = strength
            else:
                opposition = _winner_opposition(assay, genotype, winners, by_g, scores, folds, policy) if winners else "UNKNOWN"
                if opposition == "UNKNOWN":
                    # Legacy pairs can preserve a real conflict, but cannot
                    # certify a new multiway identity without scope evidence.
                    old = pair_state(assay, scores.get(current_hid, {}), scores.get(hid, {}), folds.get(hid, {}), policy)
                    if old in {"STRONG_CURRENT", "WEAK_CURRENT", "INFORMATIVE_AMBIGUOUS"}:
                        opposition = "INFORMATIVE"
                if opposition == "INFORMATIVE":
                    result[assay] = "WEAK_CURRENT" if matches(current_genotype, winners) else "INFORMATIVE_AMBIGUOUS"
                elif opposition == "INSUFFICIENT" and strength != "INFORMATIVE_AMBIGUOUS":
                    result[assay] = "INSUFFICIENT"
                else:
                    result[assay] = "INFORMATIVE_AMBIGUOUS" if strength == "INFORMATIVE_AMBIGUOUS" else opposition
            if current_genotype in legal:
                continue
            # The biological menu establishes the ranking among real lines.
            # A separate direct contrast tests the retained technical state.
            current_row = scores.get(current_hid, {})
            direct = pair_state(assay, current_row, scores.get(hid, {}), folds.get(hid, {}), policy)
            legal_state = result[assay]
            if not scores:
                result[assay] = "MISSING"
            elif not current_row or not math.isfinite(likelihood(current_row, assay)):
                result[assay] = "MODEL_FAILED"
            elif direct in {"STRONG_CURRENT", "WEAK_CURRENT"}:
                # Eliminating this nomination is justified even if another
                # biological candidate could fit better than the current state.
                result[assay] = direct if matches(genotype, winners) else "INFORMATIVE_AMBIGUOUS"
            elif len(legal) == 1 or legal_state == "STRONG_PROPOSAL":
                result[assay] = direct
            elif legal_state == "WEAK_PROPOSAL" and direct != "STRONG_PROPOSAL":
                result[assay] = direct
        return result

    evaluations = {g: states(g) for g in alternatives}
    grade = lambda g: sum(state == "STRONG_PROPOSAL" for state in evaluations[g].values())
    selected = min(alternatives, key=lambda g: (-grade(g), g)) if alternatives else None
    # When the entire top tier has the baseline donor composition (A and
    # A+A), the best distinct donor is the relevant independent control.
    donor_candidates = list(alternatives)
    if not any(not matches(g, [current_genotype]) for g in donor_candidates):
        for values in ranked.values():
            distinct = [(g, ll) for g, ll in values if not matches(g, [current_genotype])]
            if distinct:
                donor_candidates.extend(g for g, ll in distinct if distinct[0][1] - ll <= tolerance)
    donor_status, supported_genotype, direct = _donor_challengers(
        current_genotype, donor_candidates, by_g, sources, folds, policy, baseline_anchor)
    if donor_status == "PROPOSAL_SUPPORTED":
        selected = supported_genotype
    if prior_proposal is not None:
        pinned = canonical_genotype(prior_proposal)
        if donor_status == "PROPOSAL_SUPPORTED" and pinned != supported_genotype:
            donor_status = "CONFLICT"
        selected = pinned if pinned in by_g else None
    selected_states = dict(evaluations[selected] if selected in evaluations else states(selected) if selected in by_g else {})
    if evidence_mode != "rna-atac":
        selected_states["atac"] = "NOT_REQUESTED"
    informative_winners = set()
    candidate_ambiguity = False
    for assay, winners in top.items():
        strength = winner_strength[assay]
        if selected_states.get(assay) in {"STRONG_CURRENT", "WEAK_CURRENT"}:
            informative_winners.add(_genotype_expectation_key(current_genotype))
        elif strength in {"STRONG", "WEAK"}:
            informative_winners.update(_genotype_expectation_key(g) for g in winners)
        elif selected and not matches(selected, winners):
            opposition = _winner_opposition(assay, selected, winners, by_g, sources[assay], folds, policy)
            if opposition in {"INFORMATIVE", "INFORMATIVE_AMBIGUOUS"}:
                informative_winners.update(_genotype_expectation_key(g) for g in winners)
        if strength == "INFORMATIVE_AMBIGUOUS":
            candidate_ambiguity = True
    reported_nominees = {g for assay, winners in top.items() for g in (
        [current_genotype] if selected_states.get(assay, "").endswith("_CURRENT") and current_genotype not in legal else winners)}
    # The recorded best identity and nomination flags retain the menu-wide
    # diagnostics. Assay evidence states describe the named current/proposal pair.
    endpoint_states = direct.get(selected, selected_states)
    return {
        "assay_nomination_conflict": len(informative_winners) > 1,
        "assay_candidate_ambiguity": candidate_ambiguity,
        "candidate": by_g.get(selected, {}), "genotype": selected,
        "donor_challenger_status": donor_status, "supported_donor_genotype": supported_genotype,
        "current_score": rna.get(current_hid, {}),
        "rna_score": rna.get(clean(by_g.get(selected, {}).get("hypothesis_id")), {}),
        "rna_identity_evidence_state": endpoint_states.get("rna", "MISSING"),
        "atac_identity_evidence_state": endpoint_states.get("atac", "NOT_REQUESTED" if evidence_mode != "rna-atac" else "MISSING"),
        "rna_best_identity": (current_genotype if selected_states.get("rna", "").endswith("_CURRENT")
                              else ranked["rna"][0][0] if ranked.get("rna") else ""),
        "atac_best_identity": (current_genotype if selected_states.get("atac", "").endswith("_CURRENT")
                               else ranked["atac"][0][0] if ranked.get("atac") else ""),
        "assay_nominated_identities": "|".join(sorted(reported_nominees)),
        "candidate_selection_policy": "WITHIN_ASSAY_NOMINATION_DIRECT_DONOR_CONTRAST_V7",
    }
