"""Adjudicate donor composition using same-site comparisons from a single barcode."""
import json
import math
from functools import lru_cache
from collections import defaultdict
from itertools import combinations

from identity_assay_evidence import _genotype_expectation_key
from identity_reconciliation_common import DEMUX_BASELINE_RETENTION, canonical_genotype, donor_components, exclusive_mixture_contrasts


DIRECT_FIELDS = (
    "direct_score_reference", "direct_comparison_status", "direct_comparison_winner",
    "direct_comparison_complete", "direct_comparison_remaining", "direct_comparison_tested",
    "direct_diploid_comparison", "direct_comparison_warning", "direct_comparison_trace",
)


def _trace_pair(left, right, side, detail):
    assays = {}
    for name in sorted(detail):
        grade = dict(detail[name])
        # Native producer terminology is relative to this one contrast.
        # Neither endpoint need be the cell's incumbent assignment.
        native = grade.get("native", "")
        for suffix, endpoint in (("_CURRENT", "_LEFT"), ("_PROPOSAL", "_RIGHT")):
            if native.endswith(suffix):
                grade["native"] = native[:-len(suffix)] + endpoint
                break
        assays[name] = grade
    return {"left": left, "right": right,
            "winner": {1: "LEFT", -1: "RIGHT", 0: "NONE"}[side], "assays": assays}


def copy_nomination_proof(nominated, retained, winner, pairs):
    """Record every competing nominee, its origin and its exact oriented comparison."""
    win = _genotype_expectation_key(winner)
    sources = {g: set(origins) for g, origins in nominated.items() if _genotype_expectation_key(g) != win}
    if retained and _genotype_expectation_key(retained) != win:
        sources.setdefault(retained, set()).add("RETAINED")
    return {"nomination_sources": {g: sorted(sources[g]) for g in sorted(sources)},
            "nominee_pairs": [_trace_pair(*item) for item in pairs]}


def decision_trace(reason, pairs, eliminated_retained_donor="", *, copy_proof=None, tested_donor_mixtures=None):
    """Persist the decisive contrasts in their actual scoring orientation."""
    records = [_trace_pair(*item) for item in pairs]
    if len(records) > 2 or not reason:
        raise ValueError("Decision trace requires a reason and at most two decisive comparisons")
    trace = {"reason": reason, "pairs": records}
    if eliminated_retained_donor:
        trace["eliminated_retained_donor"] = eliminated_retained_donor
    if tested_donor_mixtures is not None:
        trace["tested_donor_mixtures"] = tested_donor_mixtures
    if copy_proof is not None:
        trace["copy_nomination_proof"] = copy_proof
    return json.dumps(trace, separators=(",", ":"))


def _direction_evidence(assessment, row, *, ambient):
    """Grade one exact native Brier contrast, oriented toward candidate B (+1)."""
    if not row:
        return 0, False, False, "NOT_MEASURED", False
    status = row.get("evidence_status") or "UNAVAILABLE"
    if status == "INFORMATIVE":
        status = assessment.ambient_axis_status(row) if ambient else row.get("axis_status")
        if ambient and not _usable_fit(row):
            status = row.get("ambient_extension_status") or row.get("candidate_status") or "NO_VALID_FIT"
    if status != "AVAILABLE" or row.get("evidence_status") != "INFORMATIVE":
        return 0, False, False, status or "UNAVAILABLE", False
    n, d, w, axis = (assessment.number(row.get(k)) for k in
                     ("axis_N", "axis_D", "axis_W", "axis_position_raw"))
    if not (all(math.isfinite(v) for v in (n, d, w, axis)) and d > 0 and w > 0
            and math.isclose(axis, 100 * n / d, rel_tol=1e-10, abs_tol=1e-10)):
        raise ValueError("Invalid native donor comparison statistics")
    direction = {"FINAL_SIDE": 1, "COMPETITOR_SIDE": -1}.get(row.get("direction"), 0)
    if not direction or math.isclose(axis, 50, rel_tol=0, abs_tol=1e-12):
        return 0, False, True, "TIED", False
    if direction * (axis - 50) < 0:
        raise ValueError("Native donor direction disagrees with its axis")
    stable = (row.get("drop_top_site_preserves_direction") == "TRUE"
              and row.get("drop_top_five_sites_preserves_direction") != "FALSE"
              and row.get("leave_one_fold_out_preserves_direction") != "FALSE"
              and row.get("leave_one_fold_out_status") != "FOLD_RECONSTRUCTION_MISMATCH")
    if not stable:
        return direction, False, True, "UNSTABLE_DIRECTION", False
    # Along the exact A--B allele-expectation axis, the 50:50 interpolation
    # is at 50 and the endpoints are 0 and 100. With squared error, the
    # preferred endpoint must itself fit better than this interpolation.
    # This is an effect-size screen, independent of the LL and NN scales.
    depth, sites, minimum = (assessment.number(row.get(k)) for k in
                             ("discriminating_depth", "discriminating_sites", "minimum_evidence"))
    qualified = (all(math.isfinite(v) for v in (depth, sites, minimum))
                 and depth >= minimum > 0 and sites >= 2
                 and direction * (axis - 50) > 25
                 and row.get("drop_top_five_sites_preserves_direction") == "TRUE"
                 and row.get("leave_one_fold_out_status") == "PRESERVED_ALL"
                 and row.get("leave_one_fold_out_preserves_direction") == "TRUE")
    return direction, True, True, "", qualified


_FIT_FLAGS = frozenset(("NEITHER_ABOVE_LEGACY_THRESHOLD", "BOTH_ABOVE_LEGACY_THRESHOLD",
                        "CANDIDATE_A_ONLY_ABOVE_LEGACY_THRESHOLD", "CANDIDATE_B_ONLY_ABOVE_LEGACY_THRESHOLD"))


def _assignment_vote(evidence, flag):
    # Retain the historical five-field contract, including its reason string,
    # for archived overlays, copy controls, coverage requests and adjudication.
    if flag == "BOTH_ABOVE_LEGACY_THRESHOLD" and evidence[1]:
        return evidence[0], False, True, "UNSTABLE_DIRECTION", False
    return evidence


def axis_direction_and_fit(assessment, row, *, ambient):
    """Grade one saved axis. Positive points to candidate B.

    evidence is the directional five-tuple. assignment is the conservative
    compatibility vote. Only assignment can feed the existing call resolver.
    The fit flag names the native A/B endpoints, independently of direction.
    """
    flag = (row or {}).get("raw_residual_threshold_flag") or "UNAVAILABLE"
    evidence = _direction_evidence(assessment, row, ambient=ambient)
    return dict(evidence=evidence, assignment=_assignment_vote(evidence, flag), fit=flag,
                fit_known=flag in _FIT_FLAGS, warning=flag == "BOTH_ABOVE_LEGACY_THRESHOLD")


def _axis_evidence(assessment, row, *, ambient):
    """Compatibility vote for assignment. Use axis_direction_and_fit for review."""
    return _assignment_vote(_direction_evidence(assessment, row, ambient=ambient),
                            (row or {}).get("raw_residual_threshold_flag"))


def _parent_contrast(left, right):
    a, b = set(donor_components(left)), set(donor_components(right))
    return (len(a) == 2 and len(b) == 1 and b < a) or (len(b) == 2 and len(a) == 1 and a < b)


def _review_entry(evidence, flag, sign, source):
    # The trace orients both directional grade and one-sided flags to left/right.
    side = {"CANDIDATE_A_ONLY_ABOVE_LEGACY_THRESHOLD": -sign,
            "CANDIDATE_B_ONLY_ABOVE_LEGACY_THRESHOLD": sign}.get(flag)
    above = ("LEFT" if side == 1 else "RIGHT" if side == -1 else
             "BOTH" if flag == "BOTH_ABOVE_LEGACY_THRESHOLD" else
             "NEITHER" if flag == "NEITHER_ABOVE_LEGACY_THRESHOLD" else "UNKNOWN")
    return {"source": source, "direction": _trace_grade(_oriented_vote(evidence, sign)),
            "direction_reason": evidence[3], "fit_above_threshold": above}


def _axis_vote(assessment, row, *, ambient):
    return _axis_evidence(assessment, row, ambient=ambient)[:3]


def _matching_rows(records, name):
    if name in records:
        yield records[name]
    key = _genotype_expectation_key(name)
    for other, row in records.items():
        if other != name and _genotype_expectation_key(other) == key:
            yield row


def _star_evidence(assessment, tables, name, *, ambient, review=None, sign=1):
    records = tables.get(assessment.AMBIENT_MODEL if ambient else assessment.REFERENCE_MODEL, {})
    choices = list(_matching_rows(records, name))
    if ambient and (not choices or all(assessment.number(r.get("common_sites")) == 0 for r in choices)):
        choices.extend(_matching_rows(tables.get(assessment.PAIRED_AMBIENT_MODEL, {}), name))
    if review is None:
        votes = [_axis_evidence(assessment, row, ambient=ambient) for row in choices]
    else:
        votes = []
        for row in choices:
            result = axis_direction_and_fit(assessment, row, ambient=ambient)
            votes.append(result["assignment"])
            review.append(_review_entry(result["evidence"], result["fit"], sign, "NATIVE"))
    qualified = {v[0] for v in votes if v[4]}
    stable = {v[0] for v in votes if v[1]}
    if len(qualified) > 1 or (not qualified and len(stable) > 1):
        return (0, False, True, "DOSAGE_EQUIVALENT_SCORES_CONFLICT", False), len(qualified) > 1
    return max(votes, key=lambda v: (v[4], v[1], v[2]), default=(0, False, False, "NOT_MEASURED", False)), False


def _star_vote(assessment, tables, name, *, ambient):
    vote, conflict = _star_evidence(assessment, tables, name, ambient=ambient)
    return vote[:3], conflict


def _adjusted_row(assessment, tables, rival):
    row = tables.get(assessment.AMBIENT_MODEL, {}).get(rival)
    if not row or assessment.number(row.get("common_sites")) == 0:
        return tables.get(assessment.PAIRED_AMBIENT_MODEL, {}).get(rival, row)
    return row


def _usable_fit(row):
    return (row.get("ambient_extension_status") or row.get("candidate_status")) in {"AVAILABLE", "", "NA"}


def _common_site_direction(assessment, records, left, right, *, ambient):
    """Differences between all-menu mean losses compare two nominees directly.

    The pair-specific residual, fold and site-removal fields on these rows refer
    to each nominee versus the anchor. They cannot grade left versus right.
    """
    a, b = records.get(left, {}), records.get(right, {})
    # Native common-site means are defined over all eligible endpoints and
    # the reference. Off-menu technical/audit endpoints can skip sites.
    if any(r.get("biological_admissibility") not in assessment.LEGAL for r in (a, b)):
        return 0
    sites = assessment.number(a.get("common_sites"))
    if not sites > 0 or sites != assessment.number(b.get("common_sites")):
        return 0
    if ambient and not (_usable_fit(a) and _usable_fit(b)):
        return 0
    x, y = (assessment.number(r.get("candidate_observed_brier_mean_common")) for r in (a, b))
    if not all(math.isfinite(v) and 0 <= v <= 1 for v in (x, y)) or math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-15):
        return 0
    return 1 if x < y else -1


@lru_cache(maxsize=16384)
def dosage_pair(first, second):
    """Name a physical donor-dosage contrast independently of row orientation."""
    left, right = _genotype_expectation_key(first), _genotype_expectation_key(second)
    if not left or not right or left == right:
        raise ValueError(f"Targeted comparison has no distinct endpoints: {first}/{second}")
    return (left, right) if left < right else (right, left)


def _oriented_vote(vote, sign):
    # Older in-memory callers supplied four fields, without an effect-size
    # measurement. Those directions can corroborate but cannot qualify alone.
    direction, stable, measured, reason, *qualified = vote
    return direction * sign, stable, measured, reason, bool(qualified and qualified[0])


def _trace_grade(vote):
    direction, stable, measured, reason, qualified = vote
    if not direction:
        return "TIED" if measured and reason == "TIED" else "UNAVAILABLE"
    strength = "QUALIFIED" if qualified else "STABLE" if stable else "WEAK"
    return strength + ("_LEFT" if direction == 1 else "_RIGHT")


def _both_assays_support_copy_winner(detail, side=1):
    """Both assays must independently favor this endpoint on raw and fitted same-site scores."""
    if side not in (1, -1) or set(detail) != {"rna", "atac"}:
        return False
    direction = "QUALIFIED_LEFT" if side == 1 else "QUALIFIED_RIGHT"
    opposite = {"STRONG_PROPOSAL", "STRONG_RIGHT"} if side == 1 else {"STRONG_CURRENT", "STRONG_LEFT"}
    return all(grade.get("raw") == direction and grade.get("adjusted") == direction
               and grade.get("native") not in opposite for grade in detail.values())


def _combine_axis(saved, targeted):
    """Compare equivalent measurements of the same endpoint and assay."""
    if saved[4] and targeted[4] and saved[0] == -targeted[0]:
        return (0, False, True, "SAVED_AND_TARGETED_COMPARISONS_CONFLICT", False), True
    if saved[1] and targeted[1] and saved[0] == -targeted[0] and not (saved[4] or targeted[4]):
        return (0, False, True, "SAVED_AND_TARGETED_COMPARISONS_DISAGREE", False), False
    # When equally informative, prefer the exact pair-specific observations.
    return max((targeted, saved), key=lambda v: (v[4], v[1], v[2])), False


def _pair(assessment, models, reference, left, right, grades, anchored_retention=False, targeted=None, trace=None, target_review=None):
    """Return winner (+1 left), genuine conflict, adjusted support and audit flags."""
    qualified_sides = set()
    native_strong = set()
    corrected_sides = set()
    raw_stable, adjusted = {}, {}
    weaker = {}
    split_grades = set()
    warnings = set()
    left_key, right_key = map(_genotype_expectation_key, (left, right))
    ref_key = _genotype_expectation_key(reference)
    report_parent = trace is not None and _parent_contrast(left, right)
    for assay in sorted(models.keys() | grades.keys() | (targeted or {}).keys()):
        if assay not in {"rna", "atac"}:
            raise ValueError(f"Unknown donor assay: {assay}")
        tables = models.get(assay, {})
        grade = grades.get(assay, "")
        prefix = assay.upper() + "_"
        assay_conflict = False
        votes = []
        review = {}
        for i, ambient in enumerate((False, True)):
            records_for_review = [] if report_parent else None
            if ref_key in (left_key, right_key):
                rival = right if left_key == ref_key else left
                vote, collision = _star_evidence(assessment, tables, rival, ambient=ambient,
                                                 review=records_for_review,
                                                 sign=1 if left_key == ref_key else -1)
                vote = _oriented_vote(vote, 1 if left_key == ref_key else -1)
                if collision:
                    assay_conflict = True
                    warnings.add(prefix + "DOSAGE_EQUIVALENT_SCORES_CONFLICT")
            else:
                records = tables.get(assessment.AMBIENT_MODEL if ambient else assessment.REFERENCE_MODEL, {})
                direction = _common_site_direction(assessment, records, left, right, ambient=ambient)
                vote = (direction, False, bool(direction), "" if direction else "NOT_MEASURED", False)
            if targeted and assay in targeted:
                if report_parent:
                    for evidence, flag, ref_first in (target_review or {}).get((assay, ambient), ()):
                        sign = 1 if (left_key < right_key) == ref_first else -1
                        records_for_review.append(_review_entry(evidence, flag, sign, "TARGETED"))
                extra = _oriented_vote(targeted[assay][i], 1 if left_key < right_key else -1)
                if extra[3]:
                    warnings.add(f"TARGETED_{assay.upper()}_{'ADJUSTED' if ambient else 'RAW'}_{extra[3]}")
                vote, collision = _combine_axis(vote, extra)
                if collision:
                    assay_conflict = True
                    warnings.add(prefix + "SAVED_AND_TARGETED_COMPARISONS_CONFLICT")
            if records_for_review:
                review["adjusted" if ambient else "raw"] = records_for_review
            votes.append(vote)
        raw, corrected = votes
        if trace is not None:
            detail = {"native": grade or "NOT_MEASURED", "raw": _trace_grade(raw),
                      "adjusted": _trace_grade(corrected)}
            for label, vote in (("raw_reason", raw), ("adjusted_reason", corrected)):
                if vote[3]:
                    detail[label] = vote[3]
            if review:
                detail["parent_direction_and_fit"] = review
                for label, records in review.items():
                    # The compatibility reason also covered a fit-only veto.
                    # Do not display that veto as a directional failure.
                    if (detail.get(label + "_reason") == "UNSTABLE_DIRECTION"
                            and any(r["fit_above_threshold"] == "BOTH" for r in records)
                            and all(r["direction_reason"] != "UNSTABLE_DIRECTION" for r in records)):
                        detail[label + "_reason"] = "BOTH_ABOVE_LEGACY_THRESHOLD"
            trace[assay] = detail
        raw_stable[assay] = raw[0] if raw[1] else 0
        adjusted[assay] = corrected
        if corrected[4]:
            corrected_sides.add(corrected[0])
        if corrected[2] and corrected[3] == "TIED":
            warnings.add(prefix + "AMBIENT_AXIS_TIED")
        if raw[0] and corrected[0] and raw[0] != corrected[0]:
            warnings.update(("AMBIENT_DIRECTION_CHANGED", prefix + "AMBIENT_DIRECTION_CHANGED"))
        sign = {"STRONG_CURRENT": 1, "STRONG_PROPOSAL": -1,
                "WEAK_CURRENT": 1, "WEAK_PROPOSAL": -1}.get(grade, 0)
        if grade.startswith("STRONG_") and sign:
            native_strong.add(sign)
            qualified_sides.add(sign)
            if corrected[4] and corrected[0] == -sign:
                assay_conflict = True
            if raw[0] == -sign:
                warnings.add(prefix + "RAW_AXIS_OPPOSES")
        elif grade.startswith("WEAK_") and sign:
            weaker[assay] = sign
        elif grade.startswith("INFORMATIVE_AMBIGUOUS"):
            # Competing likelihood fits within one assay are an abstention.
            # Only actual qualified directional evidence can veto another assay.
            split_grades.add(assay)
            warnings.update(("WITHIN_ASSAY_CONFLICT", prefix + "WITHIN_ASSAY_CONFLICT"))
        pair_agrees = raw[0] != 0 and raw[0] == corrected[0]
        if assay in split_grades:
            fitted_side = {"INFORMATIVE_AMBIGUOUS_ADJUSTED_CURRENT": 1,
                           "INFORMATIVE_AMBIGUOUS_ADJUSTED_PROPOSAL": -1}.get(grade, 0)
            # Two incompatible fitted measurements in the same assay cannot
            # independently establish the winner. Keep the dissent local.
            if not fitted_side or not pair_agrees or corrected[0] != fitted_side:
                raw_stable[assay] = 0
                pair_agrees = False
        if raw[4] and corrected[4] and pair_agrees:
            qualified_sides.add(raw[0])
            warnings.add(prefix + "RAW_AND_AMBIENT_BRIER_SUPPORT")
        if assay_conflict:
            qualified_sides.update((1, -1))
            warnings.update(("WITHIN_ASSAY_CONFLICT", prefix + "WITHIN_ASSAY_CONFLICT"))

    if len(native_strong) > 1:
        warnings.add("OPPOSING_STRONG_NATIVE_ASSAYS")
    for side in qualified_sides:
        warnings.add("QUALIFIED_DONOR_PAIR_" + ("LEFT" if side == 1 else "RIGHT"))
    if len(qualified_sides) > 1:
        warnings.add("OPPOSING_QUALIFIED_DONOR_EVIDENCE")
        if len(corrected_sides) > 1:
            warnings.add("OPPOSING_ROBUST_ADJUSTED_ASSAYS")
        return 0, True, False, warnings
    if len(qualified_sides) == 1:
        side = next(iter(qualified_sides))
        for assay, sign in weaker.items():
            if sign == -side:
                warnings.update(("OPPOSING_WEAKER_ASSAY", "WEAK_" + assay.upper() + "_OPPOSES"))
        for assay, vote in adjusted.items():
            if vote[0] == -side:
                warnings.update(("OPPOSING_WEAKER_ASSAY", assay.upper() + "_AMBIENT_AXIS_OPPOSES"))
        if (anchored_retention and left == reference and side == 1
                and grades.get("rna") == "INFORMATIVE_AMBIGUOUS_ADJUSTED_PROPOSAL"
                and grades.get("atac") == "STRONG_CURRENT" and -1 not in corrected_sides):
            warnings.add(DEMUX_BASELINE_RETENTION)
        return side, False, True, warnings

    # Concordant raw observations in two assays have corroborating power. The
    # corrected evidence must support that direction for a release decision.
    raw_sides = set(raw_stable.values())
    if len(raw_stable) == 2 and len(raw_sides) == 1 and 0 not in raw_sides:
        side = next(iter(raw_sides))
        if not any(v[2] and not v[0] or v[0] == -side for v in adjusted.values()):
            corroborated = any(v[0] == side for v in adjusted.values())
            if corroborated or (not targeted and not split_grades):
                return side, False, corroborated, warnings
    return 0, False, False, warnings


def _native_or_axis_attempted(assessment, provider, models, overlay, assay, g, h, axis_ref):
    if assay in overlay or provider.has_native_pair(assay, g, h):
        return True
    l, r = _genotype_expectation_key(g), _genotype_expectation_key(h)
    if axis_ref not in (l, r):
        return False
    rival_key = r if l == axis_ref else l
    tables = models.get(assay, {})
    for name, raw in tables.get(assessment.REFERENCE_MODEL, {}).items():
        if _genotype_expectation_key(name) == rival_key:
            corrected = _adjusted_row(assessment, tables, name)
            if _axis_attempted(raw) and corrected is not None and _axis_attempted(corrected, ambient=True):
                return True
    return False


def _live_axis_gaps(assessment, barcode, reference, models, provider, targeted, retained,
                    live, request_pair, pending=None, evaluated=None):
    """Find unmeasured corrected contrasts that can still decide a nominated donor.

    A completed weak/tied pair and an exact measurement without informative sites
    are results. A weak native likelihood with no fitted common-site measurement
    is a different situation. Do not alter the decision threshold to bridge it.
    """
    pending = pending or {}
    names = defaultdict(list)
    origins = defaultdict(set)
    for name, sources in provider.nomination_sources.items():
        key = _genotype_expectation_key(name)
        if key:
            names[key].append(name)
            origins[key].update(sources)
    anchor = _genotype_expectation_key(retained)
    names[anchor].append(retained)
    origins[anchor].add("RETAINED")
    first_gap = []
    axis_ref = _genotype_expectation_key(reference)
    # If a newly measured anchor contrast favors a challenger, its native
    # coverage against *every* other nominee becomes mandatory. Include those
    # conditional missing measurements in this same inventory.
    future_challengers = {r if l == anchor else l for (l, r) in pending if anchor in (l, r)}
    edges = sorted(combinations(sorted(names), 2), key=lambda edge: anchor not in edge)
    for edge in edges:
        left, right = edge
        decision_edge = left in live or right in live
        conditional = anchor not in edge and (left in future_challengers or right in future_challengers)
        if not decision_edge and not conditional:
            continue
        saved = targeted.get(edge, {})
        if all(assay in saved or assay in pending.get(edge, ()) for assay in provider.assays):
            continue
        g, h = (retained if key == anchor else min(names[key], key=lambda n: (len(donor_components(n)), n))
                for key in edge)
        native_gaps = {a for a in provider.assays if conditional
                       and not _native_or_axis_attempted(assessment, provider, models, saved, a, g, h, axis_ref)}
        if not decision_edge and not native_gaps:
            continue
        if evaluated is None:
            detail = {}
            win, conflict, adjusted, _ = _pair(assessment, models, reference, g, h, provider(g, h),
                                                targeted=saved, trace=detail)
            evidence = (g, h, 0, detail)
        else:
            win, conflict, adjusted, evidence = evaluated(left, right)
        if edge not in pending and not native_gaps and (conflict or (win and adjusted)):
            continue
        for assay in sorted(provider.assays):
            if assay in saved or (not decision_edge and assay not in native_gaps):
                continue
            tables = models.get(assay, {})
            if assay not in native_gaps and axis_ref in edge:
                rival = right if left == axis_ref else left
                fitted = (row for model in (assessment.AMBIENT_MODEL, assessment.PAIRED_AMBIENT_MODEL)
                          for name, row in tables.get(model, {}).items() if _genotype_expectation_key(name) == rival)
                if any(_axis_attempted(row, ambient=True) for row in fitted):
                    continue
            # For two challengers, saved all-menu means may suggest a direction,
            # but their depth, fold and site-removal diagnostics belong to the
            # anchor. Only an exact pair artifact qualifies as an attempt.
            if anchor in edge:
                future_challengers.add(right if left == anchor else left)
            if not first_gap:
                trace_left, trace_right, _, detail = evidence
                trace_grade = dict(detail.get(assay, {"native": "MISSING", "raw": "UNAVAILABLE", "adjusted": "UNAVAILABLE"}))
                trace_grade["adjusted_reason"] = "EXACT_PAIR_NOT_MEASURED"
                first_gap = [(trace_left, trace_right, 0, {assay: trace_grade})]
            if request_pair is not None and assay not in pending.get(edge, ()):
                origin = "+".join(sorted(origins[left])) + "_VS_" + "+".join(sorted(origins[right]))
                request_pair(assay, barcode, g, h, origin)
    return first_gap


def _nominated_pairs(assessment, barcode, reference, models, provider, targeted, request_pair, retained):
    """Discover and consume exactly the same unordered pairs, independently per assay."""
    sources = defaultdict(set)
    spellings = defaultdict(set)
    for name, origins in provider.nomination_sources.items():
        key = _genotype_expectation_key(name)
        if key:
            sources[key].update(origins)
            spellings[key].add(name)
    anchor = _genotype_expectation_key(retained)
    axis_ref = _genotype_expectation_key(reference)
    sources[anchor].add("RETAINED")
    spellings[anchor].add(retained)
    reps = {key: retained if key == anchor else min(names, key=lambda n: (len(donor_components(n)), n))
            for key, names in spellings.items()}
    missing = False
    first_missing = []
    pending_assays = defaultdict(set)
    measured = set()
    assays = provider.assays

    def check(left, right, grade_needed=False):
        nonlocal missing
        g, h = reps[left], reps[right]
        edge = tuple(sorted((left, right)))
        overlay = targeted.get(edge, {})
        pending = False
        for assay in assays:
            found = _native_or_axis_attempted(assessment, provider, models, overlay, assay, g, h, axis_ref)
            if found:
                measured.update(edge)
            else:
                pending = missing = True
                pending_assays[edge].add(assay)
                if not first_missing:
                    first_missing.append((g, h, 0, {assay: {"native": "MISSING", "raw": "UNAVAILABLE", "adjusted": "UNAVAILABLE"}}))
                if request_pair:
                    origin = "+".join(sorted(sources[left])) + "_VS_" + "+".join(sorted(sources[right]))
                    request_pair(assay, barcode, g, h, origin)
        if pending or not grade_needed:
            return None
        votes = provider(g, h)
        side, _, adjusted, _ = _pair(assessment, models, reference, g, h, votes, targeted=overlay)
        return side if adjusted else 0

    rivals = sorted(set(reps) - {anchor})
    current = {rival: check(anchor, rival, grade_needed=len(rivals) > 1) for rival in rivals}
    for left, right in combinations(rivals, 2):
        # A challenger can become the winner only by beating the incumbent.
        # Inventory also includes edges that may become decisive once a missing
        # incumbent contrast is measured. An observed tie cannot do this.
        if current[left] in (None, -1) or current[right] in (None, -1):
            check(left, right)
    if missing and request_pair is not None:
        # A missing anchor measurement can change which nominee survives. Cover
        # the still-possible contenders during this inventory, using completed
        # anchor wins to prune nominees already beaten by an evaluated pair.
        possible = {r for r, side in current.items() if side != 1}
        if -1 not in current.values():
            possible.add(anchor)
        _live_axis_gaps(assessment, barcode, reference, models, provider, targeted, retained,
                        possible, request_pair, pending_assays)
    return missing, measured, first_missing


def _axis_attempted(row, *, ambient=False):
    unavailable = {None, "", "NA", "MISSING", "NOT_REQUESTED", "CAPTURE_KEY_UNRESOLVED"}
    if row.get("evidence_status") in unavailable or row.get("axis_status") in unavailable:
        return False
    if ambient:
        if row.get("ambient_extension_status") in {
                "CANDIDATE_KEYED_FITTED_PARAMETERS_UNAVAILABLE", "AMBIENT_INPUT_UNAVAILABLE",
                "AMBIENT_FITS_NOT_REQUESTED", "AMBIENT_PROFILE_NOT_REQUESTED"}:
            return False
        if row.get("expectation_fit_status") == "NOT_APPLICABLE_OR_UNAVAILABLE" or row.get("expectation_model_version") == "UNAVAILABLE":
            return False
    return True


def direct_evidence(library, barcode, reference, models, *, pair_votes=None, targeted=None, request_pair=None, retained=None, inventory_only=False, targeted_review=None):
    """Certify a winner only after checking the exact candidate against every rival.

    `models` is the authenticated score_groups result for each assay.
    `pair_votes(left,right)` supplies the native, per-assay intensity of the
    comparison between those two genotypes, with CURRENT referring to left.
    """
    import final_identity_assessment as assessment

    reference = canonical_genotype(reference)
    retained = canonical_genotype(retained) or reference
    tested = set()
    warnings = set()
    retention_pairs = set()

    def result(status, remaining, *, complete=False, winner="", diploid=False, reason="", pairs=(),
               baseline_retained=False, eliminated_retained_donor="", copy_proof=None, tested_donor_mixtures=None):
        if inventory_only:
            return None
        if retention_pairs:
            warnings.add(DEMUX_BASELINE_RETENTION if baseline_retained else "DEMUX_RETENTION_ON_PARTIAL_COMPARISON")
        if targeted:
            warnings.add("TARGETED_DONOR_COMPARISONS_MEASURED")
            if status != "SUPPORTED":
                warnings.add("TARGETED_DONOR_COMPARISON_INCONCLUSIVE")
        if copy_proof is not None:
            prior = warnings - {"BILATERAL_EXACT_COPY_CONTROLS", "DEMUX_RETENTION_ON_PARTIAL_COMPARISON"}
            copy_proof["previous_warnings"] = sorted(prior | {DEMUX_BASELINE_RETENTION})
        return dict(zip(DIRECT_FIELDS, (
            reference or "NA", status, winner or "NA", str(complete).upper(),
            "|".join(sorted(remaining)) or "NA", "|".join(sorted(tested)) or "NA",
            "PASS" if diploid else "INSUFFICIENT", "|".join(sorted(warnings)) or "NONE",
            decision_trace(reason or status, pairs, eliminated_retained_donor, copy_proof=copy_proof,
                           tested_donor_mixtures=tested_donor_mixtures),
        )))

    if not reference:
        return result("INSUFFICIENT", (), reason="NO_SCORE_REFERENCE")
    required = getattr(pair_votes, "required_donors", None)
    required = {canonical_genotype(g) for g in required or ()}
    required_keys = {_genotype_expectation_key(g) for g in required}
    occupancy_keys = {_genotype_expectation_key(g) for g in (getattr(pair_votes, "occupancy_rivals", ()) or ())}
    relevant_keys = required_keys | occupancy_keys
    menus = []
    allowed = set()
    complete = True
    for assay, tables in models.items():
        if assay not in {"rna", "atac"} or assessment.REFERENCE_MODEL not in tables:
            raise ValueError(f"{library}/{barcode}: invalid donor score input for {assay}")
        for model, records in tables.items():
            if model not in {assessment.REFERENCE_MODEL, assessment.AMBIENT_MODEL, assessment.PAIRED_AMBIENT_MODEL}:
                continue
            for name, r in records.items():
                endpoints = (r.get("candidate_a"), r.get("donor_genotype"), r.get("candidate_b"), r.get("final_donor_genotype"))
                expected = (name, name, reference, reference)
                if (r.get("library") != library or r.get("barcode") != barcode
                    or str(r.get("assay", "")).lower() != assay or r.get("expectation_model") != model
                    or endpoints != expected and tuple(canonical_genotype(g) for g in endpoints) != expected):
                    raise ValueError(f"{library}/{barcode}: mismatched native {assay} donor endpoints")
        rows = tables[assessment.REFERENCE_MODEL]
        names = {name for name, r in rows.items() if r.get("biological_admissibility") in assessment.LEGAL}
        allowed.update(names)
        names.update(g for g in rows if _genotype_expectation_key(g) in relevant_keys)
        if reference in rows:
            names.add(reference)
        menus.append(names)
        tested.update(names)
        complete = complete and reference in rows and all(assessment.truth(r.get("candidate_scope_complete")) for r in rows.values())
    if not models:
        # An assessment was not always published for a held cell. Its native
        # adjusted likelihoods and exact folded contrasts may still be present.
        native_assays = set(getattr(pair_votes, "assays", ()))
        if not native_assays or not native_assays <= {"rna", "atac"}:
            return result("INSUFFICIENT", (), reason="NO_ASSAY_EVIDENCE")
        allowed.update(getattr(pair_votes, "legal_donors", ()))
        native_menu = set(getattr(pair_votes, "measured_donors", allowed))
        tested.update(g for g in native_menu if g in allowed or g == reference or _genotype_expectation_key(g) in relevant_keys)
        complete = False  # Native-only reuse always needs a verified scoped inventory.
        warnings.add("NATIVE_ADJUSTED_COMPARISONS_ONLY")
    nominated = getattr(pair_votes, "nomination_sources", None)
    if nominated is not None:
        warnings.add("NOMINATED_DONOR_COMPARISONS")
        named = {retained, *nominated}
        scope = {_genotype_expectation_key(g) for g in named}
        if any(set(edge) - scope for edge in targeted or ()):
            raise ValueError(f"{library}/{barcode}: targeted comparison outside recorded donor nominations")
        allowed.update(getattr(pair_votes, "legal_donors", ()))
        allowed.update(getattr(pair_votes, "audited_legal_donors", ()))
        saved = {_genotype_expectation_key(g) for g in tested}
        tested.update(g for g in getattr(pair_votes, "measured_donors", ())
                      if g in allowed or _genotype_expectation_key(g) in relevant_keys)
        # Keep existing measurements available, including controls that
        # established a positive diploid conclusion in the earlier release.
        # Supplied measurement files and pins are verified before this point.
        # Expose exactly the named pairs still absent in each assay. A completed
        # comparison with low coverage, a tie, or opposite signs remains measured.
        missing, measured, first_missing = _nominated_pairs(assessment, barcode, reference, models, pair_votes,
                                                            targeted or {}, request_pair, retained)
        if inventory_only and missing:
            return None
        tested.update(g for g in named if _genotype_expectation_key(g) in measured or g == retained)
        if missing:
            warnings.add("ABSENT_NOMINATED_COMPARISON")
            return result("INCOMPLETE_MENU", named, reason="MISSING_NOMINATED_COMPARISON", pairs=first_missing)
        # The extra biological controls for a positive diploid conclusion
        # still require actual coverage. The nominee-only donor scope cannot
        # promote a single-donor nuclear result to a positive copy-number call.
        complete = True
        supplemented = {g for g in tested if _genotype_expectation_key(g) not in saved}
        measured_keys = {_genotype_expectation_key(g) for g in tested}
    else:
        consistent_menus = all(names == tested for names in menus)
        measured_keys = {_genotype_expectation_key(g) for g in tested}
        supplemented = set()
        if menus and consistent_menus and reference in tested and required_keys:
            # The signed assessment may be narrower than the measured native
            # menu. Exact native grades can cover an endpoint absent from both
            # assessment assays. A disagreement between the two menus stays visible.
            for name in getattr(pair_votes, "measured_donors", ()):
                key = _genotype_expectation_key(name)
                if key in relevant_keys and key not in measured_keys:
                    supplemented.add(name)
            if supplemented:
                tested.update(supplemented)
                allowed.update(supplemented.intersection(getattr(pair_votes, "legal_donors", ())))
                measured_keys.update(map(_genotype_expectation_key, supplemented))
                warnings.add("SUPPLEMENTED_WITH_NATIVE_DONOR_COMPARISONS")
        independent_scope = bool(required_keys) and required_keys <= measured_keys
        if (reference not in tested or not consistent_menus or
                (required_keys and not independent_scope) or (not complete and not independent_scope)):
            missing = {name for name in required if _genotype_expectation_key(name) not in measured_keys}
            if missing:
                warnings.add("REQUIRED_DONORS_ABSENT")
            return result("INCOMPLETE_MENU", tested | missing, reason="INCOMPLETE_NATIVE_MENU")
    if not complete:
        warnings.add("VERIFIED_CAPTURE_SPECIFIC_MENU")
    classes = defaultdict(list)
    for name in sorted(tested):
        classes[_genotype_expectation_key(name)].append(name)
    incumbent = retained if nominated is not None else reference
    refkey = _genotype_expectation_key(incumbent)
    if len(classes) < 2:
        return result("INSUFFICIENT", tested, reason="NO_DISTINCT_DONOR_COMPARISON")
    # Identical donor dosage (A, A+A) contributes one distinct nuclear
    # competitor. Select the anchor if present, otherwise prefer a singleton.
    reps = {key: incumbent if key == refkey else min(names, key=lambda n: (len(donor_components(n)), n))
            for key, names in classes.items()}
    cache = {}
    pair_trace = {}
    qualified = {}
    anchor = getattr(pair_votes, "baseline_anchor", "")
    reference_votes = {}
    anchored_retention = False
    split_baseline = False
    if anchor and incumbent == reference and _genotype_expectation_key(anchor) == refkey:
        reference_votes = {key: pair_votes(reference, rep) for key, rep in reps.items() if key != refkey}
        # Apply the original donor-retention exception only for the whole
        # measured capture menu, and never to a replacement donor.
        anchored_retention = all(
            not any(v in {"WEAK_PROPOSAL", "STRONG_PROPOSAL"} for v in grades.values())
            and (not any(v.startswith("INFORMATIVE_AMBIGUOUS") for v in grades.values())
                 or (grades.get("rna") == "INFORMATIVE_AMBIGUOUS_ADJUSTED_PROPOSAL"
                     and grades.get("atac") == "STRONG_CURRENT"))
            for grades in reference_votes.values())
        split_baseline = anchored_retention and any(grades.get("rna") == "INFORMATIVE_AMBIGUOUS_ADJUSTED_PROPOSAL"
                                                    for grades in reference_votes.values())
        if split_baseline:
            # A robust measured ambient axis favoring any rival contradicts
            # the narrow baseline-retention exception, whichever split needed it.
            for key in reference_votes:
                for tables in models.values():
                    (direction, stable, _), disagrees = _star_vote(assessment, tables, reps[key], ambient=True)
                    if disagrees or (stable and direction == -1):
                        anchored_retention = False
                        break
                added = (targeted or {}).get(tuple(sorted((refkey, key))), {})
                orient = 1 if refkey < key else -1
                if any(adjusted[1] and adjusted[0]*orient == -1 for _, adjusted in added.values()):
                    anchored_retention = False
                if not anchored_retention:
                    break

    def compare(left, right):
        # The demux-retention rule evaluates the incumbent as the current donor,
        # including when a later diagnostic scan visits this pair in reverse.
        if anchored_retention and right == refkey:
            left, right = right, left
        if (right, left) in cache:
            win, conflict, adjusted = cache[right, left]
            return win, conflict, adjusted
        if (left, right) not in cache:
            g, h = reps[left], reps[right]
            if left == refkey and right in reference_votes:
                grades = reference_votes[right]
            else:
                grades = pair_votes(g, h) if pair_votes else {}
            pair_measurements = (targeted or {}).get(tuple(sorted((left, right))))
            detail = {}
            side, conflict, adjusted, notes = _pair(assessment, models, reference, g, h, grades,
                                                    anchored_retention, pair_measurements, trace=detail,
                                                    target_review=(targeted_review or {}).get(tuple(sorted((left, right)))))
            directions = frozenset(key for key, label in (
                (left, "QUALIFIED_DONOR_PAIR_LEFT"), (right, "QUALIFIED_DONOR_PAIR_RIGHT")
            ) if label in notes)
            edge = tuple(sorted((left, right)))
            qualified[edge] = directions
            pair_trace[edge] = (g, h, side, detail)
            warnings.update(notes - {"QUALIFIED_DONOR_PAIR_LEFT", "QUALIFIED_DONOR_PAIR_RIGHT", DEMUX_BASELINE_RETENTION})
            if DEMUX_BASELINE_RETENTION in notes:
                retention_pairs.add((left, right))
            win = left if side == 1 else right if side == -1 else None
            cache[left, right] = win, conflict, adjusted
        return cache[left, right]

    # A nomination is specific to this cell. Other saved endpoints can supply
    # positive counterevidence and ploidy controls, but cannot nominate themselves
    # through a tie, weak disagreement, or an unavailable fit.
    candidates = set(classes) if nominated is None else scope & set(classes)
    allowed_keys = set(classes) & {_genotype_expectation_key(g) for g in allowed}
    remaining = set(candidates)
    contenders = []
    for rival in sorted(candidates - {refkey}):
        win, _, adjusted = compare(refkey, rival)
        if nominated is not None and not adjusted:
            continue
        if win == refkey:
            remaining.discard(rival)
        elif win == rival:
            remaining.discard(refkey)
            contenders.append(rival)
    if refkey in remaining:
        contenders.append(refkey)
    blockers = []
    for candidate in contenders:
        if candidate not in remaining or candidate not in allowed_keys:
            continue
        adjusted_wins = []
        all_controls_supported = True
        # Check true nominees before optional controls. A new donor needs
        # a direct win against the incumbent as well as each other nominee.
        rivals = sorted(candidates - {candidate}) + sorted(set(classes) - candidates)
        for rival in rivals:
            win, conflict, adjusted = compare(candidate, rival)
            edge = tuple(sorted((candidate, rival)))
            if win == candidate and (adjusted or nominated is None):
                if adjusted:
                    adjusted_wins.append(rival)
                continue
            if rival not in candidates and not (win == rival and adjusted or rival in qualified[edge]):
                all_controls_supported = False
                if conflict or any(assay["native"].startswith("INFORMATIVE_AMBIGUOUS")
                                   for assay in pair_trace[edge][3].values()):
                    warnings.add("OPTIONAL_CONTROL_INTERNAL_DISAGREEMENT")
                continue
            blockers.append((candidate, rival))
            if win == rival:
                remaining.discard(candidate)
            break
        else:
            if not adjusted_wins:
                warnings.add("NO_CORROBORATING_AMBIENT_COMPARISON")
                continue
            name = reps[candidate]
            if name not in allowed:
                name = next(g for g in classes[candidate] if g in allowed)
            donor = set(donor_components(name))
            # A baseline win against a required rival (or the only supporting
            # evidence) can retain the incumbent donor, never establish ploidy.
            # An optional baseline win is diagnostic when separate wins suffice.
            baseline_wins = {r for r in adjusted_wins if (candidate, r) in retention_pairs}
            independent_wins = set(adjusted_wins) - baseline_wins
            required_baseline = baseline_wins & candidates
            baseline_retained = bool(required_baseline or (baseline_wins and not independent_wins))
            order = lambda k: (k != refkey, k not in candidates, k)
            decisive_rivals = [min(required_baseline or independent_wins or baseline_wins, key=order)]
            decision = "DIRECT_DONOR_WINNER"
            copy_proof = None
            if (nominated is not None
                    and getattr(pair_votes, "capture_ploidy_context", "") == "DIPLOID_ONLY"):
                # Genotype alone cannot establish diploidy. Require demonstrated
                # wins over a different singleton and a donor-containing mixture.
                # Each actually nominated mixture must also be directly defeated.
                nominated_mixtures = {key for key in candidates if len(key) == 2}
                # The signed provider records local roster pairs and mixtures
                # observed in this barcode's technical candidate audit.
                local_donors = {d for key in occupancy_keys for d, _ in key}
                singles = [k for k in independent_wins if len(k) == 1 and k[0][0] in local_donors]
                mixtures = [k for k in occupancy_keys.intersection(independent_wins)
                            if len(k) == 2 and donor.intersection(d for d, _ in k)]
                eligible_dip = (not baseline_retained and len(donor) == 1 and nominated_mixtures.issubset(independent_wins)
                                and bool(singles) and bool(mixtures))
                # An opposing fitted control can disable the demux-retention
                # branch above. That cannot make the copy claim easier. A
                # qualified correction favoring a nominated or physical rival
                # still counts when the other chosen controls are favorable.
                copy_opposed = False
                if split_baseline and candidate == refkey:
                    for rival in ((candidates | occupancy_keys) & classes.keys()) - {candidate}:
                        first, _, _, assays = pair_trace[tuple(sorted((candidate, rival)))]
                        other = "QUALIFIED_RIGHT" if _genotype_expectation_key(first) == candidate else "QUALIFIED_LEFT"
                        if any(grade["adjusted"] == other for grade in assays.values()):
                            copy_opposed = True
                            eligible_dip = False
                            warnings.add("QUALIFIED_COPY_CONTROL_OPPOSITION")
                            break
                if (baseline_retained and not copy_opposed and len(donor) == 1
                        and not getattr(pair_votes, "defer_native_copy_controls", False)):
                    # Retaining the demux donor establishes no physical state.
                    # Check whether independent site/fold-stable measurements
                    # already establish the same donor against *every* nominee
                    # and against both physical controls in this pure capture.
                    roster = getattr(pair_votes, "capture_expected_genotypes", ())
                    if name in roster and all(len(donor_components(g)) == 1 for g in roster):
                        bilateral = set()
                        for rival in adjusted_wins:
                            _, _, side, assays = pair_trace[tuple(sorted((candidate, rival)))]
                            if _both_assays_support_copy_winner(assays, side):
                                bilateral.add(rival)
                        current_rivals = scope - {candidate}
                        if current_rivals <= bilateral:
                            singles = [k for k in bilateral if len(k) == 1 and k[0][0] in roster]
                            mixtures = [k for k in occupancy_keys & bilateral
                                        if len(k) == 2 and donor.intersection(d for d, _ in k)]
                            if singles and mixtures:
                                copy_proof = copy_nomination_proof(nominated, retained, name, [
                                    pair_trace[tuple(sorted((candidate, k)))]
                                    for k in sorted(current_rivals)])
                                previous = [pair_trace[tuple(sorted((candidate, r)))] for r in decisive_rivals]
                                copy_proof["previous_decision"] = json.loads(decision_trace(decision, previous))
                                eligible_dip = True
                                baseline_retained = False
                                warnings.add("BILATERAL_EXACT_COPY_CONTROLS")
                if eligible_dip:
                    decisive_rivals = [min(singles, key=order), min(mixtures, key=order)]
                    decision = "DIRECT_DIPLOID_CONTROLS"
            else:
                other_single = any(len(k) == 1 and k != candidate for k in classes)
                pair = any(len(k) == 2 and donor.intersection(d for d, count in k) for k in classes)
                eligible_dip = (not baseline_wins and len(donor) == 1 and other_single and pair and all_controls_supported
                                and ((bool(models) and not supplemented)
                                     or bool(occupancy_keys) and occupancy_keys <= measured_keys))
            if candidate != refkey and refkey in adjusted_wins:
                warnings.add("QUALIFIED_RETAINED_DONOR_OPPOSITION")
            if nominated is not None and any(_genotype_expectation_key(g) == candidate for g in nominated):
                # The retained donor is also tested even when no assay nominated it.
                # Preserve whether this winner was independently nominated.
                warnings.add("DIRECT_WINNER_ASSAY_NOMINATED")
            mixture_proof = None
            if (not eligible_dip and not baseline_retained and len(donor) == 1 and name in donor
                    and "DIRECT_WINNER_ASSAY_NOMINATED" in warnings
                    and getattr(pair_votes, "capture_ploidy_context", "") == "TETRAPLOID_POSSIBLE"):
                roster = getattr(pair_votes, "capture_expected_genotypes", ())
                if {g for g in roster if name in donor_components(g)} == {name}:
                    # The winning path has already visited every tested class.
                    # Preserve the actual direction of each A vs A+B measurement,
                    # even for optional controls that cannot win donor release.
                    mixtures = [_trace_pair(*pair_trace[tuple(sorted((candidate, r)))])
                                for r in sorted(classes) if len(r) == 2 and name in {d for d, _ in r}]
                    if exclusive_mixture_contrasts(name, tested, mixtures):
                        mixture_proof = mixtures
            return result("SUPPORTED", classes[candidate], complete=True, winner=name, diploid=eligible_dip,
                          reason=decision, baseline_retained=baseline_retained, copy_proof=copy_proof,
                          tested_donor_mixtures=mixture_proof,
                          pairs=[pair_trace[tuple(sorted((candidate, r)))] for r in decisive_rivals])
    # Earlier searches can stop at the first inconclusive pair. Classify a
    # conflict using all obtainable direct comparisons, including non-anchor
    # partners recorded in the native folds or ATAC winner/nearest-rival rows.
    # Other non-anchor pairs have no strength or conflict without a native vote.
    if pair_votes:
        native_pairs = getattr(pair_votes, "native_pairs", None)
        if native_pairs is None:
            for left, right in combinations(classes, 2):
                if left in candidates or right in candidates:
                    compare(left, right)
        else:
            for g, h in native_pairs():
                left, right = _genotype_expectation_key(g), _genotype_expectation_key(h)
                if (left != right and left in classes and right in classes
                        and (left in candidates or right in candidates)):
                    compare(*sorted((left, right)))

    for left, right in targeted or ():
        if left in classes and right in classes:
            compare(left, right)

    # Establish the surviving *nominated* alternatives first. Uninformative
    # roster controls have no standing in the set of plausible identities.
    defeats = defaultdict(set)
    lost = set()
    conflicting_pairs = []
    for (left, right), (winner, conflict, adjusted) in cache.items():
        if left not in candidates or right not in candidates:
            continue
        if winner is not None and adjusted and (left, right) not in retention_pairs:
            loser = right if winner == left else left
            defeats[winner].add(loser)
            lost.add(loser)
        elif conflict:
            conflicting_pairs.append((left, right))
    leading = candidates - lost
    accounted = set(leading)
    pending = list(leading)
    while pending:
        other = defeats.get(pending.pop(), set()) - accounted
        accounted.update(other)
        pending.extend(other)
    cycle = candidates - accounted
    credible = leading | cycle
    if cycle:
        warnings.add("NO_CONSISTENT_WINNER")

    surviving = set(credible)
    conflict = bool(cycle)
    decisive = []
    for left, right in conflicting_pairs:
        edge = tuple(sorted((left, right)))
        if left not in credible and right not in credible:
            warnings.add("CONFLICT_BETWEEN_DEFEATED_ALTERNATIVES")
        elif nominated is None or qualified[edge]:
            conflict = True
            decisive.append(edge)
            if nominated is None:
                surviving.update(edge)
    for rival in sorted(set(classes) - candidates):
        for candidate in sorted(credible):
            win, split, adjusted = compare(candidate, rival)
            edge = tuple(sorted((candidate, rival)))
            if win != candidate and (win == rival and adjusted or rival in qualified[edge]):
                surviving.add(rival)
                decisive.append(edge)
                conflict = True
                if win == rival and adjusted:
                    defeats[rival].add(candidate)
            elif split:
                warnings.add("OPTIONAL_CONTROL_INTERNAL_DISAGREEMENT")

    # A prior donor can lose supported status only on an actual comparison
    # with a still-live challenger, not on an artifact of the search order.
    opposition = []
    for rival in sorted(surviving - {refkey}):
        win, _, adjusted = compare(refkey, rival)
        edge = tuple(sorted((refkey, rival)))
        if win != refkey and (win == rival and adjusted or rival in qualified[edge]):
            opposition.append(edge)
    if opposition:
        warnings.add("QUALIFIED_RETAINED_DONOR_OPPOSITION")
    eligible = allowed_keys & candidates
    if not credible & eligible:
        warnings.add("ONLY_NONBIOLOGICAL_ENDPOINTS_REMAIN")
        technical = {_genotype_expectation_key(g) for g in getattr(pair_votes, "technical_nominations", ())
                     if len(set(donor_components(g))) == 2}
        if getattr(pair_votes, "capture_ploidy_context", "") == "DIPLOID_ONLY" and eligible:
            for key in sorted(surviving & technical):
                if eligible <= defeats.get(key, set()):
                    edge = tuple(sorted((key, min(eligible))))
                    names = {name for survivor in surviving for name in classes[survivor]}
                    return result("CONFLICT", names, complete=True, reason="NOMINATED_MIXTURE_DEFEATS_SINGLETONS",
                                  pairs=[pair_trace[edge]])
        return result("CONFLICT", tested, reason="NO_SUPPORTED_BIOLOGICAL_ENDPOINT",
                      pairs=[pair_trace[edge] for edge in (opposition or decisive)[:2]])

    evidence = opposition + decisive
    inconclusive = [tuple(sorted((a, b))) for a, b in blockers if a in surviving or b in surviving]
    if cycle and not evidence:
        evidence.extend(edge for edge in pair_trace if set(edge) <= cycle)
    evidence.extend(inconclusive)
    if not evidence:
        evidence.extend(edge for edge in pair_trace if set(edge) <= surviving)
    names = {name for key in surviving for name in classes[key]}
    status = "CONFLICT" if conflict else "INSUFFICIENT"
    reason = ("NO_CONSISTENT_WINNER" if cycle else "COMPETING_DONOR_EVIDENCE" if conflict
              else "NO_DECISIVE_DONOR_COMPARISON")
    # The displayed pair excerpt can omit a loss or involve optional controls.
    # Record elimination only for the actual nominated anchor defeated by an
    # adjusted comparison and absent from the completed graph's survivor set.
    excluded = incumbent if refkey in candidates and refkey in lost - surviving else ""
    if nominated is not None:
        # A third nominee can beat both members of a split. A qualified loss,
        # an irreconcilable split on a required edge, or positive evidence for
        # a control against this nominee rules out a complete direct win.
        viable = eligible & leading
        for left, right in conflicting_pairs:
            if qualified[tuple(sorted((left, right)))]:
                viable.difference_update((left, right))
        for candidate in tuple(viable):
            for control in set(classes) - candidates:
                win, _, adjusted = compare(candidate, control)
                if (win == control and adjusted) or control in qualified[tuple(sorted((candidate, control)))]:
                    viable.discard(candidate)
                    break

        def evaluated(left, right):
            win, split, confirmed = compare(left, right)
            return win, split, confirmed, pair_trace[tuple(sorted((left, right)))]

        gap = _live_axis_gaps(assessment, barcode, reference, models, pair_votes, targeted or {}, retained,
                              viable, request_pair, evaluated=evaluated) if viable else []
        if gap:
            warnings.add("ABSENT_NOMINATED_COMPARISON")
            # The nominees are known. Preserve observed conflict versus insufficient
            # evidence while explicitly marking the pending corrected measurement.
            return result(status, names, reason="MISSING_NOMINATED_ADJUSTED_COMPARISON", pairs=gap)
    return result(status, names, complete=True, reason=reason, eliminated_retained_donor=excluded,
                  pairs=[pair_trace[edge] for edge in list(dict.fromkeys(evidence))[:2]])
