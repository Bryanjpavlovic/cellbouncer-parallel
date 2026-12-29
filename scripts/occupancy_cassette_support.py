"""Grade shared-cassette RNA evidence against design-defined diploids in the same capture."""
from bisect import bisect_left
from collections import Counter, defaultdict
import json
from pathlib import Path
from functools import lru_cache
from math import isqrt, sqrt
from statistics import NormalDist

from occupancy_population import capture_barcode_key


REFERENCE_ROUTES = {
    ("EXPLICIT_DIPLOID_INPUT", "EXPLICIT_DIPLOID_INPUT"): "explicit",
    ("USEL-Dip", "FUSION_PARENT_INPUT"): "culture",
}
REFERENCE_SOURCE = "SAME_CAPTURE_SUPPORTED_SINGLE_ROUTE_DIPLOIDS_OTHER_DONORS_HALF_OCTAVE_GENE_UMIS"
CASSETTE_EVIDENCE_RULE = "fluoro_gem_depth_matched_other_donor_upper_tails_v2"
ORIGIN_DECISION_FIELDS = {
    "physical_adjudication_method": "gem_scoped_endpoint_empirical_occupancy_v3",
    "diploid_origin_rule": "observed_diploid_capture_provenance_fluoro_v2",
    "diploid_origin_marker_feature_id": "fluoro",
    "diploid_origin_marker_evidence_rule": CASSETTE_EVIDENCE_RULE,
}


def check_origin_decision_fields(manifest):
    """Verify the decision method, including when no cassette counts were measurable."""
    if not isinstance(manifest, dict):
        raise ValueError("Expected a reconciliation manifest object")
    differences = [f"{key}={manifest.get(key)!r} (expected {value!r})"
                   for key, value in ORIGIN_DECISION_FIELDS.items()
                   if manifest.get(key) != value]
    if str(manifest.get("capture_workbook_status", "")).startswith("VERIFIED_") and manifest.get("capture_workbook_parse") != "OK":
        differences.append(f"verified capture workbook parse: {manifest.get('capture_workbook_parse')!r}")
    if differences:
        raise ValueError("Decision provenance differs from the installed reconciliation method. "
                         "Refresh decisions and validation with IDENTITY_RECONCILE_ONLY. "
                         + ", ".join(differences))


def require_origin_decision_manifest(path):
    try:
        manifest = json.loads(Path(path).read_text(encoding="utf-8"))
        check_origin_decision_fields(manifest)
    except (OSError, ValueError) as exc:
        raise ValueError(f"{path}: {exc}") from exc


CASSETTE_SUPPORT_FIELDS = [
    "diploid_origin_marker_evidence", "marker_origin_reference_source",
    "marker_depth_stratum_min_umis", "marker_depth_stratum_max_umis",
    *(f"marker_{route}_ref_{key}" for route in ("explicit", "culture")
      for key in ("design_n", "n", "donors_n", "ge", "upper_tail_p")),
    "marker_explicit_ref_max_donor_upper", "marker_culture_ref_min_donor_lower",
    "diploid_origin_favored_by_marker", "marker_origin_preference_basis",
]


def _supported(row):
    return str(row.get("diploid_supported", "")).strip().lower() in {"1", "true", "yes"}


def _donor(row):
    for field in ("donor", "diploid_origin_donor"):
        value = str(row.get(field) or "").strip()
        if value.upper() not in {"", ".", "NA", "NONE", "UNKNOWN"}:
            return value
    return ""


def _nonnegative_count(value):
    try:
        count = int(str(value))
    except (TypeError, ValueError):
        return None
    return count if count >= 0 else None


def _measurement(row):
    status = row.get("marker_shared_cassette_status")
    count = _nonnegative_count(row.get("marker_shared_cassette_umis"))
    if (status == "DETECTED" and count is not None and count > 0
            or status == "MEASURED_ZERO" and count == 0):
        return count
    return None


def _depth_band(depth):
    """Integer endpoints of fixed half-octaves [2**(j/2), 2**((j+1)/2))."""
    if depth is None:
        return None
    if depth == 0:
        return (0, 0)
    power = 1 << (depth.bit_length() - 1)
    first_upper = isqrt(2 * power * power)
    if depth <= first_upper:
        return (power, first_upper)
    return (first_upper + 1, 2 * power - 1)


def _wilson(k, n, z):
    rate = k / n
    z2 = z * z
    center = rate + z2 / (2 * n)
    margin = z * sqrt(rate * (1 - rate) / n + z2 / (4 * n * n))
    scale = 1 + z2 / n
    return (max(0., (center - margin) / scale), min(1., (center + margin) / scale))


def score_cassette_origins(rows):
    """Annotate rows in place, preserving all physical origin and ploidy calls.

    Raw integer fluoro counts and total Gene Expression UMIs come from the same
    filtered capture matrix. Reference inclusion precedes marker measurement.
    Comparisons use the query's integer half-octave depth stratum (width <=
    sqrt(2) in fold space) and exclude *all* cells of the query donor. Upper-tail
    ranks (k+1)/(n+1) count ties. They are neither origin nor ambient probabilities.

    For a positive mixed-route diploid, a secondary culture preference requires
    two other donors per route and complete separation of donor-specific tail
    frequency intervals. We use Wilson score intervals with nominal 95% joint
    Bonferroni coverage across the contributing donor groups for this query.
    These describe conditional sample frequencies and do not account for shared
    biological variation among cells of a donor or imply independent cultures.
    """
    def source_capture(row):
        library = row.get("library")
        if not library:
            return None
        _, group = capture_barcode_key(row.get("barcode"), library)
        # Opaque legacy cell IDs remain in their own library namespace, separate
        # from every physical GEM group. The native MEX reader requires a GEM key.
        return library, group

    design = Counter()
    donor_design = Counter()
    measured = defaultdict(lambda: defaultdict(list))
    for row in rows:
        route = REFERENCE_ROUTES.get((row.get("diploid_origin"), row.get("culture_origin_context")))
        donor = _donor(row)
        capture = source_capture(row)
        if (not route or not donor or not capture or not _supported(row)
                or row.get("culture_metadata_status", "AVAILABLE") != "AVAILABLE"):
            continue
        design[capture, route] += 1
        donor_design[capture, route, donor] += 1
        count = _measurement(row)
        depth = _nonnegative_count(row.get("marker_cell_total_gene_umis"))
        if count is not None and depth is not None and count <= depth:
            measured[capture, _depth_band(depth), route][donor].append(count)
    for group in measured.values():
        for observations in group.values():
            observations.sort()

    @lru_cache(maxsize=8192)
    def compare(capture, donor, band, count):
        result = {}
        donor_counts = {}
        for route in ("explicit", "culture"):
            prefix = f"marker_{route}_ref_"
            result[prefix + "design_n"] = design[capture, route] - donor_design[capture, route, donor]
            counts = measured.get((capture, band, route), {}) if band and donor else {}
            peers = [values for other, values in counts.items() if other != donor]
            n = sum(len(values) for values in peers)
            result[prefix + "n"] = n if band and donor else "NA"
            result[prefix + "donors_n"] = len(peers) if band and donor else "NA"
            donor_counts[route] = []
            if count is not None and n:
                donor_counts[route] = [(len(v) - bisect_left(v, count), len(v)) for v in peers]
                k = sum(x for x, _ in donor_counts[route])
                result[prefix + "ge"] = k
                result[prefix + "upper_tail_p"] = (k + 1) / (n + 1)
            else:
                result[prefix + "ge"] = "NA"
                result[prefix + "upper_tail_p"] = "NA"
        total_donors = sum(len(v) for v in donor_counts.values())
        if total_donors:
            z = NormalDist().inv_cdf(1 - .05 / (2 * total_donors))
            for route, suffix, pick, bound in (("explicit", "max_donor_upper", max, 1),
                                              ("culture", "min_donor_lower", min, 0)):
                intervals = [_wilson(k, n, z)[bound] for k, n in donor_counts[route]]
                result[f"marker_{route}_ref_{suffix}"] = pick(intervals, default="NA")
        return result

    for row in rows:
        donor = _donor(row)
        capture = source_capture(row)
        depth = _nonnegative_count(row.get("marker_cell_total_gene_umis"))
        band = _depth_band(depth)
        count = _measurement(row)
        if count is not None and depth is not None and count > depth:
            count = None
        row.update(dict.fromkeys(CASSETTE_SUPPORT_FIELDS, "NA"))
        row["marker_origin_reference_source"] = REFERENCE_SOURCE
        row["diploid_origin_favored_by_marker"] = "NO_PREFERENCE"
        if band:
            row["marker_depth_stratum_min_umis"], row["marker_depth_stratum_max_umis"] = band
        row.update(compare(capture, donor, band, count))
        if count is None:
            evidence = "NO_VALID_CASSETTE_MEASUREMENT"
        elif count == 0:
            evidence = "MEASURED_ZERO"
        elif not band:
            evidence = "POSITIVE_WITHOUT_COMPARABLE_DEPTH"
        elif not donor or not capture:
            evidence = "POSITIVE_WITHOUT_CAPTURE_OR_DONOR"
        else:
            explicit = row["marker_explicit_ref_n"] > 0
            culture = row["marker_culture_ref_n"] > 0
            evidence = {
                (True, True): "POSITIVE_COMPARED_TO_BOTH_ROUTES",
                (True, False): "POSITIVE_COMPARED_TO_EXPLICIT_ONLY",
                (False, True): "POSITIVE_COMPARED_TO_CULTURE_ONLY",
                (False, False): "POSITIVE_WITHOUT_MEASURED_DEPTH_MATCHED_REFERENCES",
            }[explicit, culture]
        row["diploid_origin_marker_evidence"] = evidence
        if evidence != "POSITIVE_COMPARED_TO_BOTH_ROUTES":
            basis = evidence
        elif not _supported(row):
            basis = "DIPLOID_SUPPORT_INSUFFICIENT"
        elif (row.get("diploid_origin") != "EXPLICIT_OR_USEL"
              or row.get("culture_origin_context") != "BOTH_EXPLICIT_AND_FUSION_PARENT"
              or row.get("culture_metadata_status", "AVAILABLE") != "AVAILABLE"):
            basis = "TWO_LOCAL_ROUTES_UNCONFIRMED"
        elif min(row["marker_explicit_ref_donors_n"], row["marker_culture_ref_donors_n"]) < 2:
            basis = "FEWER_THAN_TWO_OTHER_DONORS_PER_ROUTE"
        elif row["marker_culture_ref_min_donor_lower"] > row["marker_explicit_ref_max_donor_upper"]:
            row["diploid_origin_favored_by_marker"] = "USEL-Dip"
            basis = "CULTURE_TAIL_HIGHER_ACROSS_OTHER_DONORS"
        else:
            basis = "DONOR_TAIL_INTERVALS_OVERLAP_OR_REVERSE"
        row["marker_origin_preference_basis"] = basis
    return rows
