"""Source of observed diploids in a particular physical capture."""
from collections import Counter
from functools import lru_cache

from identity_reconciliation_common import DEFAULT_IDENTITY_POLICY, canonical_genotype, clean, format_value
from occupancy_origin_cohort import assess_cell, confirm_parent_populations, diploid_sources, supported_fusion_genotype
from occupancy_culture_composition import culture_composition
from occupancy_origin_evidence import MARKER_FIELDS, read_marker_evidence
from occupancy_cassette_support import CASSETTE_SUPPORT_FIELDS, score_cassette_origins

ORIGIN_FIELDS = [
    "diploid_origin", "diploid_origin_donor", "origin_basis", "culture_metadata_status",
    "culture_origin_context", "explicit_diploid_input_uids", "compatible_fusion_uids",
    "compatible_fusion_culture_count", "unresolved_capture_inputs",
]

def classify_origin(context, *, diploid_supported, marker_pattern=None):
    """Interpret capture design after independent genotype and ploidy evidence.

    The origin here describes capture provenance. Shared-cassette RNA evidence
    is evaluated against other diploids in the same capture afterwards.
    """
    explicit = context["explicit_diploid_input_recorded"]
    fusion = context["fusion_parent_input_recorded"]
    if not diploid_supported:
        origin, basis = "PLOIDY_UNRESOLVED", "INSUFFICIENT_EVIDENCE_FOR_A_DIPLOID_SINGLET"
    elif explicit and fusion:
        origin, basis = "EXPLICIT_OR_USEL", "BOTH_SOURCES_DOCUMENTED_IN_THIS_CAPTURE"
    elif context["culture_metadata_status"] != "AVAILABLE":
        origin, basis = "ORIGIN_UNRESOLVED", "INCOMPLETE_CAPTURE_SOURCE_INFORMATION"
    elif explicit:
        origin, basis = "EXPLICIT_DIPLOID_INPUT", "ONLY_DOCUMENTED_ROUTE_IN_CAPTURE"
    elif fusion:
        origin, basis = "USEL-Dip", "INFERRED_FROM_FUSION_CULTURE_ONLY_ROUTE_IN_CAPTURE"
    else:
        origin, basis = "ORIGIN_UNRESOLVED", "NO_MATCHING_DOCUMENTED_SOURCE_IN_CAPTURE"
    return {"diploid_origin": origin, "origin_basis": basis}


def origin_lookup(context, library):
    """Memoize common capture/donor context for all observed cells in this capture."""
    @lru_cache(None)
    def lookup(donor, diploid_supported):
        info = context.lookup(library, donor)
        source = classify_origin(info, diploid_supported=diploid_supported)
        fusion_genotypes = set()
        if info["culture_metadata_status"] == "AVAILABLE" and info["culture_origin_context"] == "FUSION_PARENT_INPUT":
            fusion_genotypes = {canonical_genotype(record["genotype"]) for record in context.records(library, donor)
                                if record["input_type"] == "FUSION_CULTURE"}
        return {**{k: info[k] for k in ORIGIN_FIELDS if k in info},
                **source, "diploid_origin_donor": donor,
                "residual_origin_fusion_genotypes": "|".join(sorted(fusion_genotypes)) or "NA"}
    return lookup


SOURCE_FIELDS = [*ORIGIN_FIELDS, "diploid_support_basis", "diploid_donor_evidence",
                 *MARKER_FIELDS, *CASSETTE_SUPPORT_FIELDS]


def rebind_final_donor_origin(row, final, lookup):
    """Look up the final singleton's culture routes and retire old donor-specific inferences.

    Raw cassette UMIs and depth belong to the barcode. Source preferences and
    calibrated marker references belong to the donor on which they were scored.
    """
    from identity_reconciliation_common import donor_components

    donors = set(donor_components(final))
    if len(donors) != 1:
        return {}
    donor = next(iter(donors))
    if canonical_genotype(row.get("diploid_origin_donor")) == donor:
        return {}
    return {
        **{field: format_value(value) for field, value in lookup(donor, False).items()},
        "diploid_donor_evidence": "NA",
        "diploid_support_basis": "NA",
        **dict.fromkeys(CASSETTE_SUPPORT_FIELDS, "NA"),
    }


def add_cassette_evidence(rows, mapping_root, library, markers=None):
    """Measure once per barcode and compare to references independent of its marker count."""
    if markers is None:
        markers = read_marker_evidence(mapping_root, library, (r["barcode"] for r in rows))
    else:
        needed = [r["barcode"] for r in rows if r["barcode"] not in markers]
        if needed:
            print(f"{library}: reading shared cassette counts for {len(needed)} newly eligible cells", flush=True)
            markers.update(read_marker_evidence(mapping_root, library, needed))
    for row in rows:
        row.update(markers[row["barcode"]])
    score_cassette_origins(rows)
    for row in rows:
        if (row["diploid_origin_favored_by_marker"] == "USEL-Dip"
                and not row.get("local_diploid_population_supported")):
            row["diploid_origin_favored_by_marker"] = "NO_PREFERENCE"
            row["marker_origin_preference_basis"] = "PARENT_POPULATION_INSUFFICIENT_IN_CAPTURE"


def annotate_decisions(rows, library, context, mapping_root, confidence, evidence_mode, markers=None, population_min_cells=None):
    lookup = origin_lookup(context, library)
    sources = diploid_sources(context, library)
    candidate_rows = {}
    origin_rows, fusion_counts = [], Counter()
    for row in rows:
        genotype = supported_fusion_genotype(row, nn_confidence=confidence, evidence_mode=evidence_mode)
        if genotype:
            fusion_counts[genotype] += 1
            continue
        cell = assess_cell(row, sources=sources, nn_confidence=confidence, evidence_mode=evidence_mode)
        if cell is None:
            continue
        candidate_rows[row["barcode"]] = row
        origin_rows.append(dict(cell, library=library, barcode=row["barcode"], diploid_donor_evidence=cell["donor_evidence"]))
    min_cells = DEFAULT_IDENTITY_POLICY["event_min_cells"] if population_min_cells is None else population_min_cells
    confirm_parent_populations(origin_rows, int(min_cells))
    for evidence in origin_rows:
        evidence.update(lookup(evidence["donor"], evidence["diploid_supported"]))
    add_cassette_evidence(origin_rows, mapping_root, library, markers)
    for evidence in origin_rows:
        candidate_rows[evidence["barcode"]].update({field: evidence[field] for field in SOURCE_FIELDS})
    composition = culture_composition(library, context, origin_rows, fusion_counts)
    summary = summarize_origins(library, context, origin_rows)
    return summary, composition


def replay_capture_origins(rows, library, context, confidence, evidence_mode, min_cells):
    """Recalculate provenance using the recorded per-barcode measurements of one capture."""
    markers = {}
    for row in rows:
        barcode = row["barcode"]
        if row["library"] != library or not barcode or barcode in markers:
            raise ValueError(f"Invalid saved diploid origin key {row['library']}/{barcode} for {library}")
        measured = {field: row[field] for field in MARKER_FIELDS}
        if not clean(measured["marker_assay_status"]):
            measured.update(marker_assay_status="NOT_MEASURED_IN_SOURCE_DECISIONS",
                            marker_shared_cassette_status="NOT_MEASURED_IN_SOURCE_DECISIONS")
        markers[barcode] = measured
        for field in SOURCE_FIELDS:
            row[field] = "NA"
    annotate_decisions(rows, library, context, None, confidence, evidence_mode,
                       markers=markers, population_min_cells=min_cells)
    # Reproduce the field representation in the native per-library decision TSV.
    for row in rows:
        for field in SOURCE_FIELDS:
            row[field] = format_value(row[field])


def origin_downgraded(row, *, donor, source_ploidy_unresolved):
    """An established diploid origin applies only to a released diploid of the same donor."""
    if not donor:
        return False
    if (canonical_genotype(row.get("final_assignment")) != donor
            or row.get("reconciled_droplet_state") == "TECHNICAL_MULTIPLET"
            or row.get("downstream_release_status") != "READY"):
        return True
    if source_ploidy_unresolved:
        return False
    if row.get("capture_ploidy_context"):
        return row.get("reconciled_biological_ploidy") != "DIPLOID"
    return row.get("reconciled_droplet_state") != "SINGLE_CELL"


def align_final_origin(row):
    """A source call is valid only for its corresponding released single donor."""
    donor = canonical_genotype(row.get("diploid_origin_donor"))
    if not donor:
        return
    # A donor-only release cannot establish the provenance of a diploid cell.
    # Preserve measured marker evidence if the source already left ploidy open.
    if row.get("diploid_support_basis") == "QC_PASS_HIGH_DIPLOID_NN":
        row.update(diploid_origin="PLOIDY_UNRESOLVED", diploid_support_basis="NN_LOW_IS_UNINFORMATIVE",
                   origin_basis="INSUFFICIENT_EVIDENCE_FOR_A_DIPLOID_SINGLET")
        if "diploid_origin_favored_by_marker" in row:
            row.update(diploid_origin_favored_by_marker="NO_PREFERENCE",
                       diploid_origin_marker_evidence="PLOIDY_UNRESOLVED", marker_origin_preference_basis="PLOIDY_UNRESOLVED")
    if origin_downgraded(row, donor=donor, source_ploidy_unresolved=row.get("diploid_origin") == "PLOIDY_UNRESOLVED"):
        row["diploid_origin"] = "PLOIDY_UNRESOLVED"
        row["origin_basis"] = "FINAL_SINGLE_DONOR_ASSIGNMENT_NOT_RELEASED"
        if "diploid_origin_favored_by_marker" in row:
            row["diploid_origin_favored_by_marker"] = "NO_PREFERENCE"
            row["diploid_origin_marker_evidence"] = "FINAL_SINGLE_DONOR_ASSIGNMENT_NOT_RELEASED"
            row["marker_origin_preference_basis"] = "FINAL_SINGLE_DONOR_ASSIGNMENT_NOT_RELEASED"


def summarize_origins(library, context, rows):
    """Summarize once per capture and donor, including planned donors with zero observations."""
    labels = ("EXPLICIT_DIPLOID_INPUT", "USEL-Dip", "EXPLICIT_OR_USEL",
              "ORIGIN_UNRESOLVED", "PLOIDY_UNRESOLVED")
    counts, other, marker_counts = Counter(), Counter(), Counter()
    for row in rows:
        counts[row["donor"], row["diploid_origin"]] += 1
        if row["diploid_supported"]:
            donor = row["donor"]
            other[donor] += 1
            measured = row.get("marker_shared_cassette_status")
            if measured in {"DETECTED", "MEASURED_ZERO"}:
                marker_counts[donor, "assayed"] += 1
                marker_counts[donor, "detected"] += measured == "DETECTED"
            if row.get("diploid_origin_favored_by_marker") == "USEL-Dip":
                marker_counts[donor, "usel_preference"] += 1
    donors = set(context.donors(library)) | {donor for donor, _ in counts}
    return [{"library": library, "donor": donor, **context.lookup(library, donor),
             **{label: counts[donor, label] for label in labels},
             "supported_diploids_with_fluoro_assay": marker_counts[donor, "assayed"],
             "supported_diploids_with_detected_fluoro": marker_counts[donor, "detected"],
             "source_ambiguous_diploids_with_marker_support_for_usel": marker_counts[donor, "usel_preference"],
             "observed_diploid_barcodes": other[donor]}
            for donor in sorted(donors)]
