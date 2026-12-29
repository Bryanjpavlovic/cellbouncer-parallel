"""Capture-local diploid populations for occupancy adjudication."""
from collections import Counter

from identity_reconciliation_common import capture_barcode_key, canonical_genotype, clean, donor_components, ffloat, format_value
from identity_assay_evidence import nn_pass, pair_state

POPULATION_RULE = "capture_source_concordant_single_donor_leave_one_out_gem_endpoints_v5"
CONTROL_SOURCE_FIELDS = ("occupancy_doublet_method", "occupancy_doublet_score")
HOMOTET_CONFOUND = "HOMOTET_VS_SAME_DONOR_DOUBLET_UNRESOLVED"
PAIR_CONFOUND = "DONOR_PAIR_CELLULAR_ORIGIN_UNRESOLVED"
UNMEASURED = "LOCAL_DIPLOID_POPULATION_EVIDENCE_UNRESOLVED"
PAIR_CLEAR = "NO_OBSERVED_DIPLOID_PAIR_POPULATIONS"
BELOW_MINIMUM = "OBSERVED_PARENT_POPULATION_BELOW_MINIMUM"
FUSION_UNRESOLVED = "DOCUMENTED_FUSION_OCCUPANCY_UNRESOLVED"
HELD_STATUSES = frozenset((PAIR_CONFOUND, HOMOTET_CONFOUND, UNMEASURED, BELOW_MINIMUM, "PAIR_DONOR_EVIDENCE_INSUFFICIENT",
                           FUSION_UNRESOLVED, "SINGLE_DONOR_PLOIDY_UNRESOLVED"))
POPULATION_FIELDS = (
    "local_population_donor_a_count", "local_population_donor_b_count",
    "local_population_evaluable_other_barcodes", "local_population_min_cells",
    "local_population_donor_a_callable", "local_population_donor_b_callable",
)


def frozen_evidence(cell):
    """Use the same source columns and precision as the published decision ledger."""
    return {
        "barcode": cell["barcode"],
        "library": cell["library"],
        "current_quad_pattern_score": clean(cell["ref"].get("quad_pattern_score")),
        "nuclear_informative_depth": format_value(cell["nuclear_depth"]),
        "atac_informative_depth": format_value(cell["atacrow"].get("atac_informative_depth", cell["atacrow"].get("informative_depth"))),
        **{key: clean(cell["nnrow"].get(key)) for key in CONTROL_SOURCE_FIELDS},
        "empirical_mt": cell.get("empirical_mt", ""),
        "empirical_mt_pair_evidence": cell.get("empirical_mt_pair_evidence", ""),
        "donor_challenger_status": cell.get("donor_challenger_status", ""),
        "species_current_status": cell.get("species_cur", ""),
        "species_alternative_status": cell.get("species_alt", ""),
        "empirical_parent_species": cell.get("empirical_parent_species", ""),
        "callable_diploid_donors": cell["callable_diploid_donors"],
        "original_demux_type": cell["orig"].get("type", ""),
        "original_demux_assignment": cell["original_demux"],
        "current_refined_assignment": cell["current_donor"],
        "current_droplet_flag": cell["ref"].get("droplet_flag"),
        "current_ploidy": cell["ref"].get("ploidy"),
        "explicit_multiplet_evidence": cell.get("explicit_multiplet_evidence"),
        "assay_nomination_conflict": cell["assay_nomination_conflict"],
        "assay_candidate_ambiguity": cell["assay_candidate_ambiguity"],
        "nn_prob_tetraploid": format_value(cell.get("nn_prob")),
        "nn_qc_pass": cell.get("nn_qc"),
        "nn_ploidy_call": cell["nnrow"].get("ploidy_call", cell["nnrow"].get("predicted_ploidy", "")),
        "proposed_donor_genotype": cell.get("best_alt") or cell["current_donor"],
        **{assay + suffix: cell[assay + suffix] for assay in ("rna", "atac")
           for suffix in ("_identity_evidence_state", "_best_identity")},
    }


def _observation(row, assays, eligible_donors, tetraploid_min):
    donor = canonical_genotype(row.get("original_demux_assignment", ""))
    if (donor not in eligible_donors or clean(row.get("original_demux_type")).upper() != "S"
            or any(nn_pass(row.get(key)) for key in
                   ("explicit_multiplet_evidence", "assay_nomination_conflict", "assay_candidate_ambiguity"))
            or clean(row.get("current_droplet_flag")).upper() not in {"", "SINGLE", "SINGLE_CELL", "0", "NO"}
            or clean(row.get("current_ploidy")).upper() in {"T", "TET", "TETRAPLOID", "HOMOTYPIC"}
            or query_tetraploid_supported(row.get("nn_qc_pass"), row.get("nn_prob_tetraploid"),
                                          row.get("nn_ploidy_call"), tetraploid_min)):
        return False, ""
    current = canonical_genotype(row.get("current_refined_assignment", "")) or donor
    proposal = canonical_genotype(row.get("proposed_donor_genotype", ""))
    for assay in assays:
        state = clean(row.get(assay + "_identity_evidence_state")).upper()
        endpoint = {"STRONG_CURRENT": current, "STRONG_PROPOSAL": proposal}.get(state, "")
        winner = canonical_genotype(row.get(assay + "_best_identity", ""))
        if set(donor_components(endpoint)) != {donor} or set(donor_components(winner)) != {donor}:
            return False, ""
    return True, donor


def _tested_parent(current, alternative):
    """A direct contrast isolates one other donor on a singlet or shared-parent pair."""
    parts = donor_components(alternative)
    if len(parts) == 1 and parts[0] != current:
        return parts[0]
    if len(parts) == 2 and len(set(parts)) == 2 and current in parts:
        return next(donor for donor in parts if donor != current)
    return ""


def callable_diploid_donors(candidates, current, scores, folds, policy):
    """Register a donor-specific negative control only on a directly resolved contrast."""
    by_genotype = {canonical_genotype(c.get("donor_genotype")): clean(c.get("hypothesis_id"))
                   for c in candidates}
    if current not in by_genotype:
        return ""
    h0 = by_genotype[current]
    resolved = {current}
    for genotype, h1 in by_genotype.items():
        donor = _tested_parent(current, genotype)
        if donor and donor not in resolved and all(
                pair_state(assay, table.get(h0, {}), table.get(h1, {}), folds.get(h1, {}), policy)
                == "STRONG_CURRENT" for assay, table in scores.items()):
            resolved.add(donor)
    return "|".join(sorted(resolved))


def query_tetraploid_supported(qc, score, call, threshold):
    return (nn_pass(qc) and threshold <= ffloat(score) <= 1
            and clean(call).lower() in {"t", "tet", "tetraploid"})


def nn_call_agrees(call, score):
    label = clean(call).lower()
    if not 0 <= score <= 1:
        return False
    if label == "unknown":
        return score <= .5
    if label in {"t", "tet", "tetraploid"}:
        return score >= .5
    return label in {"d", "dip", "diploid"} and score < .5


class CapturePopulations:
    """Index evidence once per physical capture. The tested barcode is always left out."""

    def __init__(self, rows, mode, min_cells, tetraploid_min, expected_genotypes):
        if mode not in {"rna", "rna-atac"} or not 0.5 < tetraploid_min <= 1 or min_cells < 1:
            raise ValueError("Invalid capture population settings")
        assays = ("rna", "atac") if mode == "rna-atac" else ("rna",)
        expected = {canonical_genotype(g) for g in expected_genotypes}
        eligible_donors = {d for g in expected for d in donor_components(g) if d + "+" + d not in expected}
        self.min_cells = max(2, min_cells)
        self.tetraploid_min = tetraploid_min
        self.observations = {}
        self.counts = Counter()
        self.callable = Counter()
        self.evaluable_count = Counter()
        seen_keys = set()
        for row in rows:
            barcode = clean(row.get("barcode"))
            if not barcode or barcode in self.observations:
                raise ValueError(f"Missing or duplicate capture barcode: {barcode!r}")
            library = clean(row.get("library"))
            stem, group = capture_barcode_key(barcode, library)
            capture = (library, group)
            if (capture, stem) in seen_keys:
                raise ValueError(f"Ambiguous within-capture barcode alias: {barcode}")
            seen_keys.add((capture, stem))
            # An unrecognized namespace cannot establish co-occupancy with any other barcode.
            evaluable, donor = _observation(row, assays, eligible_donors, tetraploid_min) if group is not None else (False, "")
            tested = set()
            if donor:
                tested = {donor} | set(clean(row.get("callable_diploid_donors")).split("|"))
                # Older diagnostic ledgers record the adjudicated contrast only.
                if "callable_diploid_donors" not in row and all(
                        clean(row.get(assay + "_identity_evidence_state")) == "STRONG_CURRENT" for assay in assays):
                    tested.add(_tested_parent(donor, row.get("proposed_donor_genotype")))
                tested.discard("")
            self.observations[barcode] = capture, evaluable, donor, tested
            self.callable.update((capture, d) for d in tested)
            self.evaluable_count[capture] += evaluable
            if donor:
                self.counts[capture, donor] += 1

    def assess(self, barcode, parents):
        capture, evaluated, own, tested = self.observations[barcode]
        first, second = sorted(parents)
        donors = sorted({first, second})
        counts = [self.counts[capture, d] - (own == d) for d in donors]
        others = self.evaluable_count[capture] - evaluated
        callable_counts = [self.callable[capture, d] - (d in tested) for d in donors]
        if min(counts) >= self.min_cells:
            status = HOMOTET_CONFOUND if len(donors) == 1 else PAIR_CONFOUND
        elif min(callable_counts) < self.min_cells:
            status = UNMEASURED
        elif min(counts) > 0:
            status = BELOW_MINIMUM
        else:
            status = "NO_OBSERVED_SAME_DONOR_DIPLOID_POPULATION" if len(donors) == 1 else PAIR_CLEAR
        second_count = counts[1] if len(donors) == 2 else ""
        return status, dict(zip(POPULATION_FIELDS, (counts[0], second_count, others, self.min_cells, callable_counts[0],
                                                   callable_counts[1] if len(donors) == 2 else "")))


def endpoint_physical_state(genotype, occupancy, *, explicit_multiplet, global_lines, query_tetraploid, current_demux_type=None):
    components = donor_components(genotype)
    if explicit_multiplet or canonical_genotype(genotype).startswith("M{") or len(components) > 2:
        return "TECHNICAL_MULTIPLET"
    if len(components) == 2 and genotype not in global_lines:
        return "TECHNICAL_MULTIPLET" if current_demux_type in {None, "D"} else "CELLULAR_ORIGIN_UNRESOLVED"
    if occupancy in HELD_STATUSES or (len(components) == 2 and not query_tetraploid):
        return "CELLULAR_ORIGIN_UNRESOLVED"
    return "SINGLE_CELL" if components else "UNKNOWN"


def adjudicate_endpoints(populations, empirical, row, *, global_lines, tetraploid_min):
    """Use the same physical endpoint on decision, validation and downstream release."""
    from occupancy_empirical import EMPIRICAL_DOUBLET, EMPIRICAL_FUSION, assay_support
    current = canonical_genotype(row.get("current_refined_assignment")) or canonical_genotype(row.get("original_demux_assignment"))
    proposed = canonical_genotype(row.get("proposed_donor_genotype")) or current
    explicit = nn_pass(row.get("explicit_multiplet_evidence"))
    query_tet = query_tetraploid_supported(row.get("nn_qc_pass"), row.get("nn_prob_tetraploid"),
                                           row.get("nn_ploidy_call"), tetraploid_min)
    endpoints = {}
    for genotype in dict.fromkeys((current, proposed)):
        parts = donor_components(genotype)
        status, counts = populations.assess(row["barcode"], parts) if len(parts) == 2 else ("NOT_APPLICABLE", {})
        endpoint_tet = query_tet
        if len(parts) in (1, 2):
            status, evidence = empirical.assess(row, genotype, status)
            counts.update(evidence)
            if status == PAIR_CLEAR and len(set(parts)) == 2 and genotype in global_lines:
                supported = assay_support(row, genotype, empirical.mode)
                all_strong = assay_support(row, genotype, empirical.mode, all_requested=True)
                if not supported or (not all_strong and evidence["empirical_ploidy_compatibility"] != "FUSION_PROXY_LIKE"):
                    status = "PAIR_DONOR_EVIDENCE_INSUFFICIENT"
                    counts["empirical_occupancy_basis"] = ("NO_CONCORDANT_DIRECT_DONOR_EVIDENCE" if not supported
                        else "PARTIAL_DONOR_SUPPORT_WITHOUT_MATCHED_FUSION_PLOIDY_SUPPORT")
            compatibility = evidence.get("empirical_ploidy_compatibility")
            if compatibility == "FUSION_PROXY_LIKE":
                endpoint_tet = True
                if len(parts) == 1 and canonical_genotype(genotype + "+" + genotype) in (current, proposed):
                    status = "SINGLE_DONOR_PLOIDY_UNRESOLVED"
        physical = endpoint_physical_state(genotype, status,
            explicit_multiplet=explicit or status == EMPIRICAL_DOUBLET, global_lines=global_lines,
            current_demux_type=clean(row.get("original_demux_type")).upper() if genotype == current else None,
            query_tetraploid=(endpoint_tet or status == EMPIRICAL_FUSION))
        endpoints[genotype] = (status, counts, physical)
    # A+A and A have identical donor genotypes. Reinterpreting this barcode as A
    # cannot resolve whether one or two co-captured A diploids contributed.
    if len(donor_components(current)) == 2 and donor_components(current) == [proposed, proposed]:
        status, counts, physical = endpoints[current]
        if (status in HELD_STATUSES or status == EMPIRICAL_DOUBLET) and physical != "SINGLE_CELL":
            endpoints[proposed] = status, counts, physical
    return endpoints
