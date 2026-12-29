"""Observed diploids and tetraploids per capture allocation of a fusion culture."""
from collections import Counter, defaultdict


_SOURCE_FIELDS = (
    "uid", "genotype", "line", "denotion_r1", "diff_batch", "seed_batch",
    "fusion_batch", "cid_order", "patterning", "sample_instance_id", "contribution_id",
    "source_workbook", "source_sheet", "source_row",
)
_DIPLOID_COUNTS = (
    "n_usel_diploids_attributed",
    "n_compatible_usel_diploids_shared_or_incomplete",
    "n_compatible_explicit_or_usel",
    "n_compatible_diploid_origin_unresolved",
    "n_compatible_ploidy_unresolved",
)
_TETRAPLOID_COUNTS = ("n_tetraploids_attributed", "n_compatible_tetraploids_shared_or_incomplete")
COMPOSITION_FIELDS = (
    "library", *_SOURCE_FIELDS, "culture_metadata_status",
    *_TETRAPLOID_COUNTS, *_DIPLOID_COUNTS,
    "supported_denominator_n", "supported_tetraploid_fraction", "composition_status",
    "composition_denominator_basis", "compatible_count_scope", "zero_count_interpretation",
)


def culture_composition(library, ctx, origin_rows, fusion_counts):
    """Summarize single-cell evidence; counts in *_compatible_* may overlap cultures.

    origin_rows contains at most one origin result per single-donor candidate
    in this capture. fusion_counts is a capture-local Counter keyed by the
    canonical genotype of each independently supported tetraploid singlet.
    Pass None for an unavailable input, and an empty collection for measured zero.
    """
    records = {}
    by_donor, by_genotype = defaultdict(set), defaultdict(set)
    for donor in ctx.donors(library):
        for record in ctx.records(library, donor):
            if record["input_type"] != "FUSION_CULTURE":
                continue
            key = (record["source_workbook"], record["source_sheet"], record["source_row"])
            if key in records and records[key] != record:
                raise ValueError(f"Inconsistent allocation at {key}")
            records[key] = record
            by_donor[donor].add(key)
            by_genotype[record["genotype"]].add(key)
    if not records:
        return []

    # Capture metadata completeness is common across donors in CultureContext.
    first_donor = next(iter(by_donor))
    metadata = ctx.lookup(library, first_donor)["culture_metadata_status"]
    complete = metadata == "AVAILABLE"
    observed = defaultdict(Counter)
    for genotype, n in (fusion_counts or {}).items():
        if not isinstance(n, int) or n < 0:
            raise ValueError(f"Invalid supported tetraploid count for {library}/{genotype}: {n}")
        candidates = by_genotype[genotype]
        field = ("n_tetraploids_attributed" if len(candidates) == 1 and complete else
                 "n_compatible_tetraploids_shared_or_incomplete")
        for key in candidates:
            observed[key][field] += n

    seen = set()
    for row in origin_rows if origin_rows is not None else ():
        if row.get("library", library) != library:
            raise ValueError(f"Origin result is from a different capture: {row.get('library')}")
        bc = row.get("barcode")
        if bc:
            if bc in seen:
                raise ValueError(f"Repeated origin result for {library}/{bc}")
            seen.add(bc)
        candidates = by_donor.get(row["donor"], ())
        cls = row["diploid_origin"]
        if not candidates or cls == "EXPLICIT_DIPLOID_INPUT":
            continue
        if cls == "USEL-Dip":
            field = ("n_usel_diploids_attributed" if len(candidates) == 1 and complete else
                     "n_compatible_usel_diploids_shared_or_incomplete")
        elif cls == "EXPLICIT_OR_USEL":
            field = "n_compatible_explicit_or_usel"
        elif cls == "ORIGIN_UNRESOLVED":
            field = "n_compatible_diploid_origin_unresolved"
        elif cls == "PLOIDY_UNRESOLVED":
            field = "n_compatible_ploidy_unresolved"
        else:
            raise ValueError(f"Unrecognized origin category for {library}/{row['donor']}: {cls}")
        for key in candidates:
            observed[key][field] += 1

    rows = []
    for key, record in sorted(records.items()):
        counts = observed[key]
        result = {field: record.get(field, "") for field in _SOURCE_FIELDS}
        result.update(
            library=library, culture_metadata_status=metadata,
            composition_denominator_basis="Fusion-compatible heterotypic barcodes with supported ploidy and supported USEL-Dip barcodes each attributable to one documented capture allocation; fraction among classifiable observed barcodes",
            compatible_count_scope="Compatible counts are per source row and may overlap across pooled source rows; only attributed counts are additive",
            zero_count_interpretation="Zero supported cells detected does not establish biological absence",
            supported_denominator_n="NA", supported_tetraploid_fraction="NA",
        )
        result.update({f: counts[f] if fusion_counts is not None else "NA" for f in _TETRAPLOID_COUNTS})
        result.update({f: counts[f] if origin_rows is not None else "NA" for f in _DIPLOID_COUNTS})
        # The paired-donor occupancy estimator cannot recognize A+A as a
        # supported fusion. A measured diploid here cannot supply a zero tet
        # numerator for a per-culture fraction.
        homotypic = len(set(record["genotype"].split("+"))) < 2
        if homotypic:
            for field in _TETRAPLOID_COUNTS:
                result[field] = "NA"
            status = "HOMOTYPIC_FUSION_NOT_ASSESSABLE"
        elif not complete:
            status = "CAPTURE_METADATA_INCOMPLETE"
        elif origin_rows is None or fusion_counts is None:
            status = "EVIDENCE_UNAVAILABLE"
        elif any(n for f, n in counts.items() if f.startswith("n_compatible_")):
            status = "AMBIGUOUS_SOURCE_OR_PLOIDY"
        else:
            denominator = counts["n_usel_diploids_attributed"] + counts["n_tetraploids_attributed"]
            result["supported_denominator_n"] = denominator
            status = "NO_SUPPORTED_CELLS_DETECTED"
            if denominator:
                result["supported_tetraploid_fraction"] = counts["n_tetraploids_attributed"] / denominator
                status = "MEASURED_AMONG_SUPPORTED_SINGLET_CALLS"
        result["composition_status"] = status
        rows.append(result)
    return rows
