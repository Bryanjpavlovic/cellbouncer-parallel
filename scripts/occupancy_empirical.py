"""Compare per-cell evidence against observed populations in the same capture.

NN reference ranks compare diploid singlets, documented fusion-compatible
cells and pairs without a documented fusion. Matched upstream doublet and
parental mitochondrial measurements contribute when available. The ranks
measure empirical compatibility with each observed reference class.
"""
from bisect import bisect_left, bisect_right
from collections import defaultdict
import json
import math
import re

from identity_assay_evidence import nn_pass
from identity_reconciliation_common import canonical_genotype, clean, donor_components, ffloat
from mt_pairwise_contract import SCHEMA, validated_pairs
from occupancy_population import (capture_barcode_key, nn_call_agrees, BELOW_MINIMUM, FUSION_UNRESOLVED,
                                  HOMOTET_CONFOUND, PAIR_CLEAR, PAIR_CONFOUND)

EMPIRICAL_FUSION = "EMPIRICAL_FUSION_SINGLET_SUPPORTED"
EMPIRICAL_DOUBLET = "EMPIRICAL_TWO_DIPLOID_COCAPTURE_SUPPORTED"
FUSION_PROXY_LIKE = "FUSION_PROXY_LIKE"
DIPLOID_PROXY_LIKE = "DIPLOID_PROXY_LIKE"
OVERLAP_OR_INSUFFICIENT = "OVERLAP_OR_INSUFFICIENT"
EMPIRICAL_FIELDS = (
    "empirical_ploidy_compatibility", "empirical_ploidy_reference_tests", "empirical_same_genotype_nn_ranks",
    "empirical_occupancy_basis", "empirical_nn_reference_ranks",
    "empirical_occupancy_control_tests",
)
# These upstream algorithms generate per-cell measurements independently of the
# final donor call. Keep the specific method/run label when matching controls.
_METHOD = re.compile(r"(ATAC_AMULET|AMULET|SCRUBLET|SCDBLFINDER|DOUBLETFINDER|ARCHR)(:[A-Za-z0-9_.-]+)?$", re.I)
_FUSION = "FUSION_SINGLET"
_DOUBLET = "TWO_DIPLOID_COCAPTURE"
_ALPHA = 0.05  # Predeclared per-query two-sided rank test. No cohort FDR or posterior claim.


def empirical_mt_contrast(donor_rows, genotype, *, parsed=None):
    """Signed direct parent log-evidence per covered molecule, not a mixture fraction."""
    parents = donor_components(genotype)
    if len(set(parents)) != 2 or len(parents) != 2 or not set(parents) <= donor_rows.keys():
        return None
    if any(r.get("schema_version") != SCHEMA for r in donor_rows.values()):
        return None
    a, b = sorted(parents)
    try:
        edge = (validated_pairs(donor_rows) if parsed is None else parsed)[a][b]
        depth = edge["shared_molecules"]
        delta = edge["nominal_delta"]
    except (KeyError, TypeError, StopIteration, ValueError):
        return None
    if (edge["tier"] != "DIRECT" or not edge["eligible"] or edge["distinguishing_sites"] <= 0
            or depth <= 0 or not isinstance(delta, (float, int)) or not math.isfinite(delta)):
        return None
    return delta / depth, depth, edge["shared_sites"], edge["distinguishing_sites"], edge["metadata_distinguishing_sites"]


def empirical_mt_pair_evidence(donor_rows, genotype, *, parsed=None, minimum_log_bf=4.0):
    """Compare the two recorded parental haplotypes on the native log-likelihood scale.

    Identical parental alleles cancel in the direct contrast. No unknown
    distinguishing-molecule denominator or physical mixture fraction is inferred.
    """
    parents = donor_components(genotype)
    if len(parents) != 2 or len(set(parents)) != 2 or not set(parents) <= donor_rows.keys():
        return None
    if any(r.get("schema_version") != SCHEMA for r in donor_rows.values()):
        return None
    if not math.isfinite(minimum_log_bf) or minimum_log_bf < 0:
        raise ValueError("Invalid mitochondrial evidence threshold")
    a, b = sorted(parents)
    try:
        pairs = validated_pairs(donor_rows) if parsed is None else parsed
        edge = pairs[a][b]
    except (KeyError, TypeError, ValueError):
        return None

    def beats(x, y):
        contrast = pairs[x][y]
        low = contrast["lower_delta"]
        required = max(minimum_log_bf, contrast["min_log_bf"])
        return contrast["eligible"] and low is not None and low > 0 and low >= required

    preferred = a if beats(a, b) else b if beats(b, a) else ""
    outside = sorted(d for d in pairs if d not in parents and all(beats(d, parent) for parent in parents))
    return dict(parent_a=a, parent_b=b, preferred_parent=preferred,
                outside_donors_supported_over_both=outside, minimum_log_bf=minimum_log_bf,
                **{k: edge[k] for k in ("tier", "eligible", "nominal_delta", "lower_delta", "upper_delta",
                                        "min_log_bf", "shared_sites", "distinguishing_sites", "shared_molecules",
                                        "metadata_distinguishing_sites", "model_sites", "model_molecules")})


def _depth_band(value):
    val = ffloat(value)
    return math.floor(math.log2(val) * 2) if math.isfinite(val) and val >= 1 else None


_UNINFORMATIVE = {"MISSING", "INSUFFICIENT", "NOT_REQUESTED"}


def _stratum(row, mode):
    library = clean(row.get("library"))
    gem = capture_barcode_key(row.get("barcode"), library)[1]
    assays = ("rna", "atac") if mode == "rna-atac" else ("rna",)
    depth = []
    for assay in assays:
        if clean(row.get(assay + "_identity_evidence_state")) in _UNINFORMATIVE:
            depth.append(None)
        else:
            field = "nuclear_informative_depth" if assay == "rna" else "atac_informative_depth"
            band = _depth_band(row.get(field))
            if band is None:
                return None
            depth.append(band)
    return (library, gem, *depth) if library and gem and any(b is not None for b in depth) else None


def assay_support(row, genotype, mode, all_requested=False):
    if any(nn_pass(row.get(column)) for column in ("assay_nomination_conflict", "assay_candidate_ambiguity")):
        return False
    parts = donor_components(genotype)
    positive = False
    for assay in (("rna", "atac") if mode == "rna-atac" else ("rna",)):
        state = clean(row.get(assay + "_identity_evidence_state"))
        if state in _UNINFORMATIVE and not all_requested:
            continue
        direction = state.partition("_")[2] if state.startswith(("STRONG_", "WEAK_")) else ""
        endpoint = {"CURRENT": clean(row.get("current_refined_assignment")) or row.get("original_demux_assignment"),
                    "PROPOSAL": row.get("proposed_donor_genotype")}.get(direction)
        winner = canonical_genotype(row.get(assay + "_best_identity"))
        for observed in (endpoint, winner):
            other = donor_components(observed)
            if other != parts and not (1 <= len(other) <= 2 and 1 <= len(parts) <= 2
                                       and len(set(other) | set(parts)) == 1):
                return False
        if all_requested and not state.startswith("STRONG_"):
            return False
        positive |= state.startswith("STRONG_")
    return positive


def _nn_score(row):
    score = ffloat(row.get("nn_prob_tetraploid"))
    if nn_pass(row.get("nn_qc_pass")) and nn_call_agrees(row.get("nn_ploidy_call"), score):
        return score
    return None


def _species(row):
    raw = row.get("empirical_parent_species") or {}
    if isinstance(raw, str):
        raw = json.loads(clean(raw) or "{}")
    missing = {"", "UNKNOWN", "UNRESOLVED", "MIXED", "OTHER", "UNASSIGNED"}
    return {k: clean(v).upper() for k, v in raw.items() if clean(v).upper() not in missing}


def _doublet_measurement(row):
    method = _METHOD.fullmatch(clean(row.get("occupancy_doublet_method")))
    value = ffloat(row.get("occupancy_doublet_score"))
    if not method or not math.isfinite(value):
        return None
    name = method[1].upper()
    name = "ATAC_AMULET" if name == "AMULET" else name
    # Only ranks from this method and exact source/scale tag are compared.
    # Count and enrichment scores need not be probabilities.
    return name + (method[2] or ""), value


def _pair_mt(row, genotype):
    comparisons = row.get("empirical_mt_pair_evidence") or {}
    if isinstance(comparisons, str):
        comparisons = json.loads(clean(comparisons) or "{}")
    return comparisons.get(genotype, {})


def _native_channels(row, genotype, mode, score):
    """Match the biology and the physical sensor before comparing unrelated lines."""
    ps = donor_components(genotype)
    species = _species(row)
    if len(ps) != 2 or len(set(ps)) != 2 or not all(species.get(d) for d in ps):
        return (), {}
    names = [species[d] for d in ps]
    native = {"nn": score} if score is not None else {}
    measured = _doublet_measurement(row)
    if measured:
        native[measured[0]] = measured[1]
    mt = row.get("empirical_mt")
    if isinstance(mt, str):
        mt = json.loads(clean(mt) or "{}")
    values = (mt or {}).get(genotype) or ()
    if len(values) == 5:
        value, depth, sites, distinct, catalogue = values
        # A mixture of shared non-discriminating and discriminating molecules
        # dilutes a log BF by a genotype-specific, unobserved denominator. Only
        # compare fully informative observed panels in a common site/depth and
        # catalogue-size stratum. The direct scorer uses the same fixed error
        # model for each opposite homozygous parental allele on these sites.
        if sites >= 2 and sites == distinct and catalogue >= distinct:
            if math.isfinite(ffloat(value)) and _depth_band(depth) is not None:
                if names[0] == names[1]:
                    measurement, scale = abs(value), "absolute_direct_mt"
                else:
                    measurement, scale = value if names[0] < names[1] else -value, "oriented_direct_mt"
                native[f"{scale}:{sites}:{catalogue}:{_depth_band(depth)}"] = measurement
    # On mixed panels there is no informative-molecule denominator. Instead
    # measure which parental species wins a decisive direct test. Only
    # reference cells with this same ascertainment can contribute, and only
    # if replicated fusion AND co-capture populations calibrate the result.
    # Restrict to mixed panels to avoid counting the same MT data twice.
    mt_pair = _pair_mt(row, genotype)
    preferred = mt_pair.get("preferred_parent")
    if (names[0] != names[1] and mt_pair.get("tier") == "DIRECT"
            and mt_pair.get("eligible") and preferred in ps and not mt_pair.get("outside_donors_supported_over_both")):
        distinct, shared = mt_pair["distinguishing_sites"], mt_pair["shared_sites"]
        catalogue, depth = mt_pair["metadata_distinguishing_sites"], mt_pair["shared_molecules"]
        if 2 <= distinct < shared and catalogue >= distinct and depth >= shared:
            threshold = max(mt_pair["minimum_log_bf"], mt_pair["min_log_bf"])
            # Distinguishing sites, catalogue size and observed MT coverage
            # determine detection power; use the existing half-octave bins.
            bands = ":".join(str(_depth_band(x)) for x in (distinct, catalogue, shared, depth))
            name = f"parent_species_preference_direct_mt:{threshold:g}:{bands}"
            native[name] = int(species[preferred] == min(names))
    return tuple(sorted(names)), native


def _rank(sorted_values, value, remove=None):
    n = len(sorted_values) - (remove is not None)
    if n == 0:
        return {"n": 0}
    le = bisect_right(sorted_values, value) - int(remove is not None and remove <= value)
    ge = n - bisect_left(sorted_values, value) + int(remove is not None and remove < value)
    # Two-sided finite-sample rank test with inclusive ties and a plus-one adjustment.
    p = min(1., 2 * (min(le, ge) + 1) / (n + 1))
    return {"n": n, "le": le, "ge": ge, "two_sided_p": p}


def _json(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True)


class EmpiricalOccupancy:
    def __init__(self, rows, populations, global_lines, expected_genotypes, evidence_mode):
        self.mode = evidence_mode
        self.tetraploid_min = populations.tetraploid_min
        self.proxies = defaultdict(list)
        self.own_proxy = {}
        self.exact_values = defaultdict(list)
        self.own_composition = {}
        self.native_groups = defaultdict(set)
        self.native_values = defaultdict(list)
        expected_genotypes = set(expected_genotypes)
        self.documented_pairs = {g for g in expected_genotypes if len(donor_components(g)) == 2
                                 and len(set(donor_components(g))) == 2 and g in global_lines}
        capture_donors = {d for g in expected_genotypes for d in donor_components(g)}
        # Pool reference cells over an unavailable modality only for matching
        # one-assay queries in this capture. Full data retains both depth bins.
        if not hasattr(rows, "__len__"):
            rows = tuple(rows)
        partial = {key for row in rows if self.mode == "rna-atac"
                   and any(clean(row.get(a + "_identity_evidence_state")) in _UNINFORMATIVE for a in ("rna", "atac"))
                   and (key := _stratum(row, self.mode)) and None in key[2:]}
        for row in rows:
            genotype = canonical_genotype(row.get("original_demux_assignment"))
            current = canonical_genotype(row.get("current_refined_assignment")) or genotype
            key = (row["library"], row["barcode"])
            stratum = _stratum(row, self.mode)
            if not stratum or not assay_support(row, genotype, self.mode):
                continue
            targets = [stratum]
            if self.mode == "rna-atac" and None not in stratum:
                targets.extend(key for key in ((*stratum[:3], None), (*stratum[:2], None, stratum[3]))
                               if key in partial)
            score = _nn_score(row)
            parts = donor_components(genotype)
            typ = clean(row.get("original_demux_type"))
            if score is not None and ((len(parts) == 1 and typ == "S") or
                    (len(parts) == 2 and typ == "D" and genotype in expected_genotypes)):
                for target in targets:
                    self.exact_values[target, genotype, "composition"].append(score)
                self.own_composition[key] = (genotype, score)
            if current != genotype:
                continue
            proxy = None
            if (len(parts) == 1 and typ == "S" and genotype in capture_donors
                    and genotype + "+" + genotype not in expected_genotypes
                    and not nn_pass(row.get("explicit_multiplet_evidence"))
                    and clean(row.get("current_droplet_flag")).upper() not in {"POSSIBLE_DOUBLET", "LIKELY_DOUBLET"}):
                donor_count = populations.counts.get((stratum[:2], genotype), 0)
                if "empirical_mt_pair_evidence" in row:
                    # The upstream 'diploid' call may itself come from this NN.
                    # Require an observed, concordant singlet from an explicit
                    # diploid line OR a donor population established by other
                    # cells in this GEM. Admit the whole group's QC-passing
                    # score distribution, even its high tetraploid-score tail.
                    # Using the minimum leave-one-out count for the whole group
                    # prevents selecting high- and low-scoring cells differently.
                    established = genotype in expected_genotypes or donor_count - 1 >= populations.min_cells
                else:
                    # Reproduce the earlier published reference labels.
                    ploidy = clean(row.get("current_ploidy")).upper()
                    established = (ploidy in {"D", "DIP", "DIPLOID"} or
                                   (ploidy in {"", "UNKNOWN", "PASSTHROUGH"}
                                    and donor_count >= populations.min_cells))
                if established:
                    proxy = "observed_diploid_proxy"
            elif len(parts) == 2 and len(set(parts)) == 2 and typ == "D":
                status, counts = populations.assess(row["barcode"], parts)
                if (genotype not in global_lines and status == PAIR_CONFOUND and all(
                        parent in capture_donors and parent + "+" + parent not in expected_genotypes for parent in parts)):
                    proxy = "observed_unmade_pair_proxy"
                elif (genotype in expected_genotypes and status == PAIR_CLEAR and
                      min(int(counts["local_population_donor_" + p + "_count"]) for p in ("a", "b")) == 0
                      and not nn_pass(row.get("explicit_multiplet_evidence"))
                      and clean(row.get("current_droplet_flag")) not in {"POSSIBLE_DOUBLET", "LIKELY_DOUBLET"}):
                    proxy = "observed_fusion_proxy"
            if proxy:
                if score is not None:
                    self.own_proxy[key] = (proxy, score)
                species = _species(row)
                context, features = _native_channels(row, genotype, self.mode, score)
                if proxy == "observed_diploid_proxy" and species.get(genotype):
                    context, features = (species[genotype],), ({"nn": score} if score is not None else {})
                for target in targets:
                    if score is not None:
                        self.proxies[target, proxy].append(score)
                        self.exact_values[target, genotype, proxy].append(score)
                    if context:
                        self.native_groups[target, context, proxy].add(genotype)
                        for method, value in features.items():
                            self.native_values[target, context, proxy, genotype, method].append(value)
        for group in (self.proxies, self.native_values, self.exact_values):
            for values in group.values():
                values.sort()

    def _exact_ranks(self, row, genotype, stratum, score):
        key = (row["library"], row["barcode"])
        own_g, own_score = self.own_composition.get(key, ("", None))
        own_proxy = self.own_proxy.get(key, ("",))[0]
        def rank(g, which):
            remove = own_score if own_g == g and which in {"composition", own_proxy} else None
            return _rank(self.exact_values.get((stratum, g, which), ()), score, remove)
        parent = {d: {"diploid_proxy": rank(d, "observed_diploid_proxy"),
                      "single_donor_genotype_ploidy_unverified": rank(d, "composition")}
                  for d in set(donor_components(genotype))}
        return {
            "parent_donors": parent,
            "exact_documented_composition_occupancy_unverified": rank(genotype, "composition"),
            "exact_parent_absence_fusion_proxy": rank(genotype, "observed_fusion_proxy"),
        }

    def _diploid_ranks(self, row, species, stratum, score, cutoff):
        proxy = "observed_diploid_proxy"
        key = (row["library"], row["barcode"])
        owned = self.own_proxy.get(key, ("", None))[0] == proxy
        own_donor, own_score = self.own_composition.get(key, ("", None))
        ranks = {}
        for donor in sorted(self.native_groups.get((stratum, (species,), proxy), ())):
            values = self.native_values[stratum, (species,), proxy, donor, "nn"]
            remove = own_score if owned and donor == own_donor else None
            if 2 / (len(values) + 1 - (remove is not None)) <= cutoff:
                ranks[donor] = _rank(values, score, remove)
        return ranks

    def _ploidy_comparison(self, row, genotype, stratum, score, exact):
        parts = donor_components(genotype)
        species = _species(row)
        if len(parts) == 1:
            pair = parts * 2
        elif len(parts) == 2:
            pair = parts
        else:
            return OVERLAP_OR_INSUFFICIENT, {}
        ctx = tuple(sorted(species.get(d, "") for d in pair))
        out = {"fusion": {}, "diploid": {}, "per_class_cutoff": _ALPHA}
        donors = set(parts)
        class_lists = []
        fusion_sets = []
        for other in sorted(self.native_groups.get((stratum, ctx, "observed_fusion_proxy"), ())):
            other_donors = set(donor_components(other))
            if donors == other_donors:
                continue
            vals = self.native_values[stratum, ctx, "observed_fusion_proxy", other, "nn"]
            if 2 / (len(vals) + 1) <= _ALPHA:
                out["fusion"][other] = _rank(vals, score)
                fusion_sets.append(other_donors - donors)
        for sp in sorted(set(ctx)):
            ranks = self._diploid_ranks(row, sp, stratum, score, _ALPHA)
            # Hold the putative diploid genotype itself out for single-donor
            # queries. A+B queries can use other observed A and B singlets.
            if len(donors) == 1:
                ranks.pop(parts[0], None)
            out["diploid"].update(ranks)
            class_lists.append(list(ranks))
        absent = exact["exact_parent_absence_fusion_proxy"]
        use_exact_fusion = 2 / (absent["n"] + 1) <= _ALPHA
        if use_exact_fusion:
            out["exact_fusion"] = {"measured_parent_absence_proxy": absent}
            out["comparison_scope"] = "callable_parent_absence_fusion_proxy"
            # Prefer actual parental diploid measurements when both are
            # available; otherwise the matched same-species cohorts above.
            actual = {d: x["diploid_proxy"] for d,x in exact["parent_donors"].items()}
            if all(2 / (x["n"] + 1) <= _ALPHA for x in actual.values()):
                out["diploid"] = actual
                class_lists = [list(actual)]
            fusion_results = [absent]
        elif any(a.isdisjoint(b) for i,a in enumerate(fusion_sets) for b in fusion_sets[i+1:]):
            out["comparison_scope"] = "held_out_pair_distinct_reference_partners"
            fusion_results = list(out["fusion"].values())
        else:
            return OVERLAP_OR_INSUFFICIENT, out
        if not all(class_lists) or len(out["diploid"]) < (len(donors) if use_exact_fusion else 2):
            return OVERLAP_OR_INSUFFICIENT, out
        fusion, dip = fusion_results, out["diploid"].values()
        if (all(r["two_sided_p"] > _ALPHA for r in fusion) and
                all(r["two_sided_p"] <= _ALPHA and r["le"] > r["ge"] for r in dip)):
            return FUSION_PROXY_LIKE, out
        if (all(r["two_sided_p"] > _ALPHA for r in dip) and
                all(r["two_sided_p"] <= _ALPHA and r["ge"] > r["le"] for r in fusion)):
            return DIPLOID_PROXY_LIKE, out
        return OVERLAP_OR_INSUFFICIENT, out

    def _native_comparison(self, row, genotype, stratum, score):
        context, features = _native_channels(row, genotype, self.mode, score)
        result = {"method": "within_GEM_independent_compositions_rank_test", "tests": {},
                  "library": stratum[0], "gem_group": stratum[1], "log2_half_octave_depth_bins": stratum[2:],
                  "query_channels": sorted(features)}
        source = clean(row.get("occupancy_doublet_method"))
        result["doublet_score_scope"] = ("MEASURED_UPSTREAM" if _doublet_measurement(row) else
            "METHOD_OR_SCORE_UNUSABLE" if source else "UNAVAILABLE")
        mt = row.get("empirical_mt")
        if isinstance(mt, str):
            mt = json.loads(clean(mt) or "{}")
        contrast = (mt or {}).get(genotype)
        result["parental_mt_scope"] = ("DECISIVE_PARENT_SPECIES_PREFERENCE_MATCHABLE"
            if any(k.startswith("parent_species_preference_direct_mt:") for k in features) else
            "INFORMATIVE_MOLECULE_DENOMINATOR_UNAVAILABLE"
            if contrast and contrast[2] != contrast[3] else
            "REFERENCE_MATCHABLE" if any("direct_mt:" in m for m in features) else
            "DIRECT_CONTRAST_UNMATCHABLE" if contrast else "NO_USABLE_DIRECT_CONTRAST")
        if len(context) != 2:
            result["limitation"] = "PARENT_SPECIES_UNAVAILABLE"
            return None, result
        parents = sorted(set(donor_components(genotype)))
        strata = {}
        calls = []
        for shared in ((), (parents[0],), (parents[1],)):
            call, record = self._reference_compositions(stratum, context, features, set(parents), set(shared))
            record["compatible_class"] = call or "UNRESOLVED"
            strata["shared:" + ("+".join(shared) or "none")] = record
            if record["eligible"]:
                calls.append(call)
        result["reference_strata"] = strata
        if not calls or None in calls or len(set(calls)) != 1:
            result["limitation"] = ("INSUFFICIENT_MATCHED_REFERENCE_COMPOSITIONS_OR_DEPTH" if not calls else
                                    "MATCHED_REFERENCE_DISTRIBUTIONS_OVERLAP_OR_CHANNELS_DISAGREE")
            return None, result
        winner = calls[0]
        cutoff = min(rec["per_channel_rejection_cutoff"] for rec in strata.values() if rec["eligible"])
        # A high NN score may support a fusion against measured parental controls.
        # Calling a co-capture requires an independent measurement in every stratum.
        nn_only = any(rec["eligible"] and rec.get("separating_channels") == ["nn"]
                      for rec in strata.values())
        dip_tests = result["tests"]["observed_diploid_proxy"] = {}
        if score is not None:
            for species in sorted(set(context)):
                dip_tests[species] = self._diploid_ranks(row, species, stratum, score, cutoff)
        if winner == _FUSION and nn_only and not all(
                ranks and all(v["two_sided_p"] <= cutoff and v["le"] > v["ge"] for v in ranks.values())
                for ranks in dip_tests.values()):
            result["limitation"] = "DIPLOID_DONOR_CONTROLS_INSUFFICIENT_OR_DISCORDANT"
            return None, result
        if winner == _DOUBLET and any(
                not set(rec.get("separating_channels", ())) - {"nn"} for rec in strata.values() if rec["eligible"]):
            result["limitation"] = "COCAPTURE_LACKS_INDEPENDENT_DISCRIMINATING_MEASUREMENT"
            return None, result
        return (EMPIRICAL_FUSION if winner == _FUSION else EMPIRICAL_DOUBLET), result

    def _reference_compositions(self, stratum, context, features, parents, shared):
        # In an experiment with one orangutan, different fusion lines may all
        # share that donor. Condition BOTH competing cohorts on the same shared
        # parent. Within that stratum require different reference partner lines.
        references = {}
        for proxy in ("observed_fusion_proxy", "observed_unmade_pair_proxy"):
            references[proxy] = [other for other in sorted(self.native_groups.get((stratum, context, proxy), ()))
                                 if parents & set(donor_components(other)) == shared]
        # Select channels only by reference availability, before observing any
        # query rank. A query-only sensor cannot negate calibrated NN evidence.
        channels = ["nn"] if features.get("nn", -1) >= self.tetraploid_min else []
        for method in sorted(features.keys() - {"nn"}):
            def has_controls(proxy):
                sets = [set(donor_components(other)) - shared for other in references[proxy]
                        if 2 / (len(self.native_values.get((stratum, context, proxy, other, method), ())) + 1) <= _ALPHA / 2]
                return any(a.isdisjoint(b) for i, a in enumerate(sets) for b in sets[i+1:])
            if all(has_controls(proxy) for proxy in references):
                channels.append(method)
        if not channels:
            return None, {"eligible": False, "comparison_channels": [], "unmatched_channels": sorted(features)}
        cutoff = _ALPHA / len(channels)
        record = {"per_channel_rejection_cutoff": cutoff, "comparison_channels": channels,
                  "unmatched_channels": sorted(features.keys() - set(channels)), "tests": {}, "eligible": True}
        outcomes = []
        for label, proxy in ((_FUSION, "observed_fusion_proxy"), (_DOUBLET, "observed_unmade_pair_proxy")):
            checks = {}
            partner_sets = []
            for other in references[proxy]:
                ref = set(donor_components(other))
                prefix = (stratum, context, proxy, other)
                if any(2 / (len(self.native_values.get((*prefix, m), ())) + 1) > cutoff for m in channels):
                    continue
                checks[other] = {m: _rank(self.native_values[(*prefix,m)], features[m]) for m in channels}
                partner_sets.append(ref - shared)
            record["tests"][proxy] = checks
            if not any(a.isdisjoint(b) for i,a in enumerate(partner_sets) for b in partner_sets[i+1:]):
                record["eligible"] = False
                continue
            if all(all(s["two_sided_p"] > _ALPHA for s in d.values()) for d in checks.values()):
                outcomes.append(label)
            else:
                separating = []
                for channel in channels:
                    ranks = [d[channel] for d in checks.values()]
                    if not all(r["two_sided_p"] <= cutoff for r in ranks):
                        continue
                    lower = all(r["ge"] > r["le"] for r in ranks)
                    higher = all(r["le"] > r["ge"] for r in ranks)
                    if channel == "nn":
                        if label == _DOUBLET and higher:
                            separating.append(channel)
                    elif lower or higher:
                        separating.append(channel)
                if separating:
                    record["separating_channels"] = separating
                else:
                    outcomes.append(None)
        return (outcomes[0] if record["eligible"] and len(outcomes) == 1 else None), record

    def _documented_fusion(self, row, genotype, baseline, stratum, score, result):
        current = canonical_genotype(row.get("current_refined_assignment")) or canonical_genotype(row.get("original_demux_assignment"))
        endpoint = "CURRENT" if genotype == current else "PROPOSAL"
        donor_status = clean(row.get("donor_challenger_status"))
        supported = donor_status == endpoint + "_SUPPORTED"
        species = clean(row.get("species_current_status" if endpoint == "CURRENT" else "species_alternative_status"))
        mt = _pair_mt(row, genotype)
        direction = result["empirical_ploidy_compatibility"]
        capture_known = capture_barcode_key(row.get("barcode"), row.get("library"))[1] is not None
        ploidy = json.loads(result["empirical_ploidy_reference_tests"] or "{}")
        ploidy["reference_source"] = "OBSERVED_SAME_LIBRARY_GEM_DEPTH_MATCHED_CELLS"
        ploidy["capture_proxy_direction"] = direction
        result["empirical_ploidy_reference_tests"] = _json(ploidy)

        matched = None
        proof = {}
        if supported and stratum is not None:
            context = tuple(sorted(_species(row).get(d, "") for d in donor_components(genotype)))
            if all(self.native_groups.get((stratum, context, proxy))
                   for proxy in ("observed_fusion_proxy", "observed_unmade_pair_proxy")):
                matched, proof = self._native_comparison(row, genotype, stratum, score)
        matched_limitation = proof.pop("limitation", "")
        measured = _doublet_measurement(row)
        measured_channels = {channel for rec in proof.get("reference_strata", {}).values() if rec["eligible"]
                             for channel in rec.get("comparison_channels", ())}
        if mt.get("outside_donors_supported_over_both"):
            mt_role = "OUTSIDE_HAPLOTYPE_FAVORED_OVER_BOTH_PARENTS"
        elif any("direct_mt:" in channel for channel in measured_channels):
            mt_role = "USED_IN_MATCHED_FUSION_COCAPTURE_TEST"
        elif mt.get("preferred_parent"):
            mt_role = "ONE_PARENT_HAPLOTYPE_FAVORED_OCCUPANCY_UNCALIBRATED"
        else:
            mt_role = "PARENTAL_PREFERENCE_UNRESOLVED_OR_UNMEASURED"
        proof.update(method="documented_fusion_and_observed_cocapture_v1", genotype=genotype,
                     baseline_parent_population_status=baseline, donor_challenger_status=donor_status,
                     endpoint=endpoint, species_status=species or "UNAVAILABLE",
                     parental_mt_native_comparison=mt or {"tier":"UNAVAILABLE"}, parental_mt_occupancy_role=mt_role,
                     upstream_doublet_measurement=({"method":measured[0], "score":measured[1]} if measured else None),
                     upstream_doublet_scope=("USED_IN_MATCHED_TEST" if measured and measured[0] in measured_channels
                                             else "MEASURED_WITHOUT_MATCHED_CONTROLS" if measured else "UNAVAILABLE"),
                     matched_fusion_cocapture_result=matched, matched_comparison_limitation=matched_limitation,
                     ploidy_direction=direction)
        # A method-specific raw doublet score is comparable only to controls
        # measured by that same method. The matched test above uses those ranks.
        failure = ""
        call = None
        if not supported:
            failure = "DOCUMENTED_PAIR_DONOR_ENDPOINT_NOT_SUPPORTED"
        elif nn_pass(row.get("explicit_multiplet_evidence")):
            failure = "INDEPENDENT_TECHNICAL_MULTIPLET_EVIDENCE"
        elif species == "CONTRADICTS" or mt.get("outside_donors_supported_over_both"):
            failure = "MEASURED_SPECIES_OR_MITOCHONDRIAL_EVIDENCE_OPPOSES_PAIR"
        elif matched == EMPIRICAL_DOUBLET and direction == FUSION_PROXY_LIKE:
            failure = "EMPIRICAL_PLOIDY_AND_OCCUPANCY_EVIDENCE_DISAGREE"
        elif matched == EMPIRICAL_DOUBLET and baseline != PAIR_CONFOUND:
            failure = "BOTH_PARENT_POPULATIONS_MUST_MEET_THE_OBSERVED_MINIMUM"
        elif matched:
            call = matched
        elif baseline == PAIR_CONFOUND:
            failure = "OBSERVED_PARENT_POPULATIONS_REQUIRE_FUSION_VERSUS_COCAPTURE_EVIDENCE"
        elif matched_limitation == "MATCHED_REFERENCE_DISTRIBUTIONS_OVERLAP_OR_CHANNELS_DISAGREE":
            failure = matched_limitation
        elif (baseline == PAIR_CLEAR and capture_known and assay_support(row, genotype, self.mode, all_requested=True)):
            call = EMPIRICAL_FUSION
        elif direction != FUSION_PROXY_LIKE:
            failure = "DOCUMENTED_PAIR_LACKS_CAPTURE_REFERENCE_FUSION_PLOIDY_SUPPORT"
        elif not capture_known:
            failure = "UNKNOWN_PHYSICAL_CAPTURE"
        else:
            call = EMPIRICAL_FUSION
        if failure:
            proof["limitation"] = failure
        result["empirical_occupancy_control_tests"] = _json(proof)
        result["empirical_occupancy_basis"] = (failure or ("NATIVE_MATCHED_PROXY_POPULATIONS_CONCORDANT"
            if matched else "DOCUMENTED_PAIR_WITH_CALLABLE_PARENT_ABSENCE_AND_CONCORDANT_ASSAYS"
            if baseline == PAIR_CLEAR and assay_support(row, genotype, self.mode, all_requested=True) else
            "DOCUMENTED_PAIR_WITH_CAPTURE_REFERENCE_FUSION_PLOIDY"))
        return call or (FUSION_UNRESOLVED if baseline == PAIR_CLEAR else baseline), result

    def assess(self, row, genotype, baseline_status):
        genotype = canonical_genotype(genotype)
        stratum = _stratum(row, self.mode)
        result = dict.fromkeys(EMPIRICAL_FIELDS, "")
        result["empirical_occupancy_basis"] = ("MISSING_GEM_OR_ASSAY_DEPTH" if not stratum else
            "NN_QC_SCORE_OR_CALL_UNAVAILABLE_OR_DISCORDANT")
        result["empirical_ploidy_compatibility"] = OVERLAP_OR_INSUFFICIENT
        score = _nn_score(row)
        # Previous publications did not contain the versioned parental-MT and
        # donor-decision evidence used here. Their validation reproduces the
        # recorded rule. The revised producer supplies the field even when empty.
        documented = genotype in self.documented_pairs and "empirical_mt_pair_evidence" in row
        if not stratum:
            if documented:
                return self._documented_fusion(row, genotype, baseline_status, stratum, score, result)
            return baseline_status, result
        direction = OVERLAP_OR_INSUFFICIENT
        if score is not None:
            exact = self._exact_ranks(row, genotype, stratum, score)
            direction, details = self._ploidy_comparison(row, genotype, stratum, score, exact)
            if direction == FUSION_PROXY_LIKE and score < self.tetraploid_min:
                direction = OVERLAP_OR_INSUFFICIENT
            result["empirical_ploidy_compatibility"] = direction
            result["empirical_ploidy_reference_tests"] = _json(details) if details else ""
            if len(donor_components(genotype)) == 2:
                result["empirical_same_genotype_nn_ranks"] = _json(exact)
                key = row["library"], row["barcode"]
                own_label, own_score = self.own_proxy.get(key, ("", None))
                result["empirical_nn_reference_ranks"] = _json({
                    proxy: _rank(self.proxies.get((stratum, proxy), ()), score, own_score if own_label == proxy else None)
                    for proxy in ("observed_diploid_proxy", "observed_fusion_proxy", "observed_unmade_pair_proxy")})
        if len(donor_components(genotype)) != 2:
            result["empirical_occupancy_basis"] = "NOT_APPLICABLE"
            return baseline_status, result
        if documented:
            return self._documented_fusion(row, genotype, baseline_status, stratum, score, result)
        if baseline_status not in {PAIR_CONFOUND, HOMOTET_CONFOUND, BELOW_MINIMUM}:
            result["empirical_occupancy_basis"] = ("PARENT_POPULATION_ABSENT_IN_CALLABLE_CAPTURE"
                if baseline_status in {PAIR_CLEAR, "NO_OBSERVED_SAME_DONOR_DIPLOID_POPULATION"} else
                "INSUFFICIENT_CAPTURE_LOCAL_PARENT_DETECTABILITY")
            return baseline_status, result
        if not assay_support(row, genotype, self.mode) or nn_pass(row.get("explicit_multiplet_evidence")):
            result["empirical_occupancy_basis"] = "ENDPOINT_GENOTYPE_OR_PHYSICAL_EVIDENCE_CONFLICT"
            return baseline_status, result
        call, proof = self._native_comparison(row, genotype, stratum, score)
        if call == EMPIRICAL_DOUBLET and direction == FUSION_PROXY_LIKE:
            call = None
            proof["limitation"] = "EMPIRICAL_PLOIDY_AND_OCCUPANCY_EVIDENCE_DISAGREE"
        elif baseline_status != PAIR_CONFOUND and call == EMPIRICAL_DOUBLET:
            call = None
            proof["limitation"] = "BOTH_PARENT_POPULATIONS_MUST_MEET_THE_OBSERVED_MINIMUM"
        result["empirical_occupancy_control_tests"] = _json(proof)
        result["empirical_occupancy_basis"] = ("NATIVE_MATCHED_PROXY_POPULATIONS_CONCORDANT" if call else
                                               proof["limitation"])
        return call or baseline_status, result

# These are properties of the installed comparison, not measurements of a capture.
REFERENCE_POLICY = {
    "reference_scope": "same library, physical GEM group, and half-octave informative depth bin for each measured donor assay",
    "source_classes": {
        "observed_diploid_proxy": "assay-supported observed singlets with concordant original and current donor, no expected homotet or multiplet flag, and either an explicitly sequenced diploid in the capture or a donor population satisfying the same-GEM minimum after leave-one-out for every member; include all QC-passing NN probability values",
        "observed_fusion_proxy": "original and current agree on an expected heterotypic pair, both parents callable, one parent unobserved, no multiplet flag",
        "observed_unmade_pair_proxy": "original and current agree on an undocumented heterotypic pair, both local parents observed and neither expected as a homotet",
    },
    "nominal_two_sided_rank_cutoff": _ALPHA,
    "separation_rule": "cutoff divided by number of reference-matched channels; each eligible proxy genotype must have 2/(n+1) at most this cutoff",
    "partner_rule": "at least two distinct reference compositions with disjoint nonshared partners in each competing class",
    "occupancy_channels": "direct RNA/ATAC donor support without informative opposition, NN against fusion and two-parent co-capture references, and matched direct parental MT or independent upstream doublet estimates",
    "co_capture_ploidy": "Both actual parents must have observed same-capture populations and each eligible matched reference stratum requires an independent separating measurement. A low NN score has no occupancy vote",
    "documented_fusion_rule": "Evaluate exact library-documented donor pairs with positive donor support, ploidy compared with observed same-GEM, assay-depth-matched diploid and fusion cohorts, and measured mitochondrial, species and technical evidence. If both local parental diploid populations are present, require a fusion versus co-capture comparison.",
    "native_parental_mt": "Compare parent haplotypes on their native signed log-evidence scale with the recorded uncertainty bounds. This comparison does not estimate parental mixture fractions.",
    "mixed_panel_mt_channel": "For cross-species parents, compare the direction of decisive direct MT preference conditional on species pair, threshold and matched site-count/coverage bands in replicated fusion and co-capture references. No normalization by non-distinguishing molecules.",
    "interpretation": "Compatibility with empirical proxy populations. Per-cell physical occupancy probabilities have not been calibrated.",
}


def pair_endpoints(row):
    current = canonical_genotype(row.get("current_refined_assignment")) or canonical_genotype(row.get("original_demux_assignment"))
    proposed = canonical_genotype(row.get("proposed_donor_genotype")) or current
    if len(donor_components(current)) == 2:
        yield "current_", current, row.get("current_occupancy_status")
    if proposed != current and len(donor_components(proposed)) == 2:
        yield "", proposed, row.get("occupancy_resolution_status")


COVERAGE_FIELDS = ("ledger_rows", "pair_barcodes", "barcodes_with_nn_reference_ranks",
                   "barcodes_with_tested_occupancy_controls", "barcodes_with_eligible_occupancy_strata",
                   "empirically_resolved_barcodes", "resolved_barcodes_with_only_one_eligible_stratum")


def count_reference_coverage(counts, row, reasons):
    """Count unique barcodes from the decision's saved ranks and tests, across distinct endpoints."""
    counts["ledger_rows"] += 1
    flags = set()
    for prefix, _, status in pair_endpoints(row):
        reasons[(status or "NOT_RECORDED", clean(row.get(prefix + "empirical_occupancy_basis")) or "NOT_RECORDED")] += 1
        flags.add("pair_barcodes")
        ranks = json.loads(clean(row.get(prefix + "empirical_nn_reference_ranks")) or "{}")
        if any(rank.get("n", 0) for rank in ranks.values()):
            flags.add("barcodes_with_nn_reference_ranks")
        proof = json.loads(clean(row.get(prefix + "empirical_occupancy_control_tests")) or "{}")
        strata = proof.get("reference_strata", {})
        if strata:
            flags.add("barcodes_with_tested_occupancy_controls")
        eligible = sum(test["eligible"] for test in strata.values())
        if eligible:
            flags.add("barcodes_with_eligible_occupancy_strata")
        if status in (EMPIRICAL_DOUBLET, EMPIRICAL_FUSION):
            flags.add("empirically_resolved_barcodes")
            if eligible == 1:
                flags.add("resolved_barcodes_with_only_one_eligible_stratum")
    counts.update(flags)


def reference_coverage_text(counts, reasons):
    summary = (f"Among {counts['pair_barcodes']} barcodes with a current or proposed donor pair, "
            f"{counts['barcodes_with_nn_reference_ranks']} have at least one matched NN reference cell, "
            f"{counts['barcodes_with_tested_occupancy_controls']} had matched-reference comparisons attempted, "
            f"{counts['barcodes_with_eligible_occupancy_strata']} have eligible occupancy reference strata, and "
            f"{counts['empirically_resolved_barcodes']} have an empirical physical decision. "
            f"{counts['resolved_barcodes_with_only_one_eligible_stratum']} of those decisions rely on a single eligible stratum. "
            "Each barcode counts once. References match the library, GEM group and assay depth bins. "
            "Ranks describe compatibility with observed proxy populations.")
    if not reasons:
        return summary
    table = ["| Recorded pair status | Recorded comparison basis | Distinct endpoints |", "|---|---|---:|"]
    table.extend(f"| {status} | {basis} | {n} |" for (status, basis), n in sorted(reasons.items()))
    return summary + "\n\n" + "\n".join(table)

