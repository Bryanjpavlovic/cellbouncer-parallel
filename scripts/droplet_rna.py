"""Describe exact candidate comparisons already scored at common nuclear RNA sites.

The pair's parental ratio and the candidate-specific ambient fractions are fitted.
The in-sample ordering does not account for that additional freedom and is not
an occupancy probability, a held-out test, or a stand-alone doublet call. A lower
pair score compares just those three hypotheses. A fitted parental fraction of 0 or
1 collapses the proposed pair to a one-parent endogenous mixture.
"""
import csv
import gzip
import json
import math
import re
from collections import Counter
from identity_reconciliation_common import physical_capture_barcode
from pathlib import Path


MODELS = {"CALLED_CELL_AMBIENT_CANDIDATE_REFIT": "rna_site", "HARD_GT_REFERENCE": "rna_reference"}
SCOPE = "INTERSECTION_CALLABLE_ALL_ELIGIBLE_PANEL_CANDIDATES_PLUS_SCOREABLE_FINAL"
RANKING = "RAW_BRIER_ASCENDING_ALL_LEGAL_CANDIDATE_COMMON_SITES_V1"
FIELDS = ("schema_version library barcode assay donor_genotype expectation_model candidate_status "
          "candidate_observed_brier_mean_common common_sites final_donor_genotype ranking_contract "
          "common_observation_policy ambient_extension_status expectation_profile_id "
          "expectation_model_version expectation_fit_status expectation_contamination_fraction "
          "expectation_parental_fraction").split()


def canonical(label):
    return "+".join(sorted(label.split("+")))


def bounded(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) and 0 <= number <= 1 else None


def _barcode(label, library, namespaces=None):
    """Join a native bare stem or verify an explicit GEM group against the capture whitelist."""
    # CellBouncer can write a bare barcode, Cell Ranger suffix, or an explicit library label.
    match = re.fullmatch(
        rf"(?:lib{library}_)?([ACGT]{{16}}(?:-[1-9][0-9]*)?)(?:[-_]lib{library})?", label)
    if match is None:
        raise ValueError(f"Unexpected barcode {label!r} for lib{library}")
    tag = match[1]
    stem = tag[:16]
    physical = physical_capture_barcode(tag)
    if namespaces is None:
        return physical
    for key in (stem, physical, stem+'-1'):
        if key in namespaces and physical_capture_barcode(namespaces[key]) == physical:
            return key
    return None


def _stamp(path):
    stat = path.stat()
    return [stat.st_ino, stat.st_size, stat.st_mtime_ns]


def describe(prefix, pair, data, missing_file=False):
    a, b = pair.split("+")
    value = dict(status="missing_file" if missing_file else "incomplete_triplet", order="unavailable",
                 endpoints_present=len(data), pair_brier=None, a_brier=None, b_brier=None,
                 delta_best_single_minus_pair=None, common_sites=None)
    if prefix == "rna_site":
        value.update(profile_id=None, pair_c=None, a_c=None, b_c=None, pair_parental_fraction=None)
    if len(data) == 3:
        rows = [data[label] for label in (pair, a, b)]
        if any(r is None for r in rows):
            value["status"] = "conflicting_duplicate_endpoint"
        else:
            status = common_scores(prefix, value, rows)
            value["status"] = status
    return {f"{prefix}_{k}": v for k, v in value.items()}


def common_scores(prefix, value, rows):
    count = rows[0]["common_sites"]
    invariant = ("schema_version", "final_donor_genotype", "common_sites", "common_observation_policy",
                 "ranking_contract", "expectation_model_version")
    if any(len({r[k] for r in rows}) != 1 for k in invariant):
        return "inconsistent_comparison_basis"
    if (rows[0]["schema_version"] != "final_call_candidate_axis_v1"
            or rows[0]["common_observation_policy"] != SCOPE or rows[0]["ranking_contract"] != RANKING):
        return "unsupported_site_policy"
    if any(r["candidate_status"] != "AVAILABLE" for r in rows):
        return "|".join(sorted({r["candidate_status"] for r in rows if r["candidate_status"] != "AVAILABLE"}))
    if not count.isdigit() or int(count) < 1:
        return "no_comparable_sites"
    scores = [bounded(r["candidate_observed_brier_mean_common"]) for r in rows]
    if any(x is None for x in scores):
        return "invalid_brier"
    if prefix == "rna_site":
        if any(r["ambient_extension_status"] != "AVAILABLE" or r["expectation_fit_status"] != "PASS" for r in rows):
            return "ambient_fit_unavailable"
        profiles = {r["expectation_profile_id"] for r in rows}
        if len(profiles) != 1 or profiles.intersection({"", "NA", "unavailable", "."}):
            return "incompatible_ambient_profiles"
        c = [bounded(r["expectation_contamination_fraction"]) for r in rows]
        ratio = bounded(rows[0]["expectation_parental_fraction"])
        if any(x is None for x in c) or ratio is None:
            return "unidentified_ambient_endpoint"
        value.update(profile_id=profiles.pop(), pair_c=c[0], a_c=c[1], b_c=c[2], pair_parental_fraction=ratio)
    delta = min(scores[1:]) - scores[0]
    value.update(pair_brier=scores[0], a_brier=scores[1], b_brier=scores[2],
                 delta_best_single_minus_pair=delta, common_sites=int(count),
                 order="pair_lower_loss" if delta > 1e-12 else "singlet_lower_loss" if delta < -1e-12 else "tie")
    return "available"


def read_rna_axis(path, library, pairs, namespaces=None):
    """Return per-barcode descriptive fits for nominated pairs. A and B follow sorted donor order.

    Provide one generation of the native axis TSV (.gz supported). A None path indicates
    no supplied RNA site table. Missing or inadmissible endpoints stay unavailable.
    """
    wanted = {}
    seen = {}
    for raw, raw_pair in pairs.items():
        cb = _barcode(raw, library, namespaces)
        pair = canonical(raw_pair)
        parts = pair.split("+")
        if len(parts) != 2 or not all(parts) or parts[0] == parts[1] or cb in wanted:
            raise ValueError(f"Invalid or duplicate RNA pair nomination for {raw}: {raw_pair}")
        wanted[cb] = (pair, *parts)
        seen[cb] = {prefix: {} for prefix in MODELS.values()}
    if path is not None:
        path = Path(path)
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt", newline="") as stream:
            records = csv.DictReader(stream, delimiter="\t")
            missing = set(FIELDS) - set(records.fieldnames or ())
            if missing:
                raise ValueError(f"RNA axis table {path} lacks {sorted(missing)}")
            for row in records:
                if row["library"].removeprefix("lib") != str(library).removeprefix("lib") or row["assay"] != "RNA":
                    raise ValueError(f"RNA axis file has wrong assay or library: {path}")
                cb = _barcode(row["barcode"], library, namespaces)
                if cb not in wanted:
                    continue
                g = canonical(row["donor_genotype"])
                model = MODELS.get(row["expectation_model"])
                if model is None or cb not in wanted or g not in wanted[cb]:
                    continue
                data = seen[cb][model]
                score = {k: row[k] for k in FIELDS if k not in ("barcode", "library", "assay", "donor_genotype")}
                if g not in data:
                    data[g] = score
                elif data[g] != score:
                    data[g] = None
    result = {}
    for cb, menus in seen.items():
        row = {}
        for model, endpoints in menus.items():
            row.update(describe(model, wanted[cb][0], endpoints, missing_file=path is None))
        result[cb] = row
    return result


def _selected_rates(rna_prefix, library, records, namespaces):
    prefix = Path(rna_prefix)
    condition = "IND_CK_RF_SX0_GATED_RFREE_PFIT"
    state = prefix.parent / "contamination" / condition / f"lib{library}_demuxed.ambient_selected_state.tsv"
    info = dict(condition=condition, path=str(state), field="selected_c",
                source="current primary called-cell nuclear RNA ambient fit with demux receiver assignments")
    if not state.is_file():
        info["status"] = "missing_primary_state"
        return info
    stamp = _stamp(state)
    ambiguous = {stem for stem, count in Counter(k[:16] for k in namespaces.values()).items() if count > 1}
    matched = 0
    seen = set()
    with state.open(newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        required = {"barcode", "assay", "selected_c", "selected_rate_status", "profile_id", "identity"}
        if not required.issubset(rows.fieldnames or ()):
            raise ValueError(f"RNA ambient state {state} lacks {sorted(required - set(rows.fieldnames or ()))}")
        for row in rows:
            if row["assay"].lower() != "rna":
                raise ValueError(f"Wrong assay in primary RNA state: {state}")
            source = row.get("capture_barcode") or row["barcode"]
            # The historical primary RNA fit encodes a bare/default key from integer counts.
            # A shared sequence cannot establish the receiver's lane without physical ownership.
            key = _barcode(source, library)
            if not row.get("capture_barcode") and key in ambiguous:
                continue
            barcode = _barcode(source, library, namespaces)
            if barcode is None:
                continue
            if barcode in seen:
                raise ValueError(f"Duplicate primary RNA ambient estimate for lib{library}/{barcode}")
            seen.add(barcode)
            rate = bounded(row["selected_c"]) if row["selected_rate_status"] == "finite" else None
            if row["selected_rate_status"] == "finite" and rate is None:
                raise ValueError(f"Invalid finite RNA ambient fraction for lib{library}/{barcode}")
            if barcode in records:
                records[barcode].update(
                    rna_ambient_fraction=rate,
                    rna_ambient_fraction_status="available" if rate is not None else "primary_fit_unavailable",
                    rna_ambient_receiver=row["identity"], rna_ambient_profile_id=row["profile_id"])
                matched += 1
    if _stamp(state) != stamp:
        raise RuntimeError(f"RNA ambient state changed during scoring: {state}")
    return dict(info, status="read", stamp=stamp, producer_rows=len(seen), matched=matched,
                available=sum(r["rna_ambient_fraction"] is not None for r in records.values()))


def _axis_sources(identity_root, library):
    root = Path(identity_root)
    receipt = root / "audit_provenance" / f"lib{library}.axis.json"
    # The producer stores these dictionary keys with a literal library template.
    keys = {"rna_axis": "all_cell_axis/rna/{lib}.final_call_axis_scores.tsv.gz",
            "final_calls": "all_cell_axis/manifests/{lib}.final_call_candidates.tsv.gz"}
    binding = None
    if receipt.is_file():
        with receipt.open() as handle:
            binding = json.load(handle)
        if (binding.get("version") != 1 or binding.get("library") != library
                or binding.get("stage") != "axis" or not isinstance(binding.get("outputs"), dict)
                or keys["rna_axis"] not in binding["outputs"]):
            raise ValueError(f"Invalid RNA axis producer receipt for lib{library}: {receipt}")
    products = {}
    for label, key in keys.items():
        path = root / key.format(lib=f"lib{library}")
        info = dict(path=str(path), receipt=str(receipt))
        if binding is None:
            products[label] = None, dict(info, status="missing_axis_receipt")
            continue
        if key not in binding["outputs"]:
            products[label] = None, dict(info, status="unverified_by_producer")
            continue
        expected = binding["outputs"][key]
        if expected is None and not path.is_file():
            products[label] = None, dict(info, status="producer_reported_unavailable")
            continue
        if not path.is_file() or _stamp(path) != expected:
            raise ValueError(f"Assessment input has changed since its producer verified it: {path}")
        products[label] = path, dict(info, status="available", stamp=expected)
    return products


def _attach_final_calls(path, info, library, records, namespaces):
    """Copy the producer's finalized genotype for review. This field is independent of all screen fits."""
    for record in records.values():
        record.update(reconciled_line_genotype=None,
                      reconciled_line_genotype_status="barcode_absent" if path else info["status"])
    if path is None:
        return
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"library", "barcode", "final_donor_genotype"} <= set(reader.fieldnames or ()):
            raise ValueError(f"Missing finalized line genotype fields: {path}")
        seen = {}
        for row in reader:
            if row["library"] != f"lib{library}":
                raise ValueError(f"Wrong library in final-call manifest: {path}")
            barcode = _barcode(row["barcode"], library, namespaces)
            if barcode is None:
                continue
            genotype = row["final_donor_genotype"]
            if barcode in seen and seen[barcode] != genotype:
                raise ValueError(f"Conflicting reconciled genotypes for lib{library}/{barcode}: {path}")
            if barcode in records and barcode not in seen:
                usable = genotype not in ("", "NA", ".")
                records[barcode].update(reconciled_line_genotype=genotype if usable else None,
                                        reconciled_line_genotype_status="available" if usable else "unassigned")
            seen[barcode] = genotype
    if _stamp(path) != info["stamp"]:
        raise RuntimeError(f"Final-call manifest changed during droplet analysis: {path}")
    info.update(source_field="final_donor_genotype", matched_barcodes=len(set(records) & seen.keys()))


def rna_context(identity_root, library, nominations, barcode_universe, *, rna_prefix, barcode_namespaces=None):
    """Attach optional RNA measurements to report rows. Only linked DNA determines DNA support."""
    library = int(library)
    if barcode_namespaces is None:
        keys = [_barcode(k, library) for k in barcode_universe]
        namespaces = {key: key for key in keys}
        pairs = {_barcode(k, library): p for k, p in nominations.items()}
    else:
        namespaces = barcode_namespaces
        keys = list(barcode_universe)
        pairs = dict(nominations)
        if set(keys) != set(namespaces) or any(_barcode(tag, library)[:16] != key[:16] for key, tag in namespaces.items()):
            raise ValueError(f"Inconsistent RNA barcode namespaces for lib{library}")
    if len(set(keys)) != len(keys):
        raise ValueError(f"Repeated RNA barcode in lib{library} universe")
    if len(pairs) != len(nominations) or pairs.keys() - set(keys):
        raise ValueError(f"Repeated or out-of-universe RNA nomination for lib{library}")
    rows = {b: dict(rna_ambient_fraction=None, rna_ambient_fraction_status="barcode_absent",
                    rna_ambient_receiver=None, rna_ambient_profile_id=None,
                    rna_ambient_fit_interpretation="not_nominated") for b in keys}
    rates = _selected_rates(rna_prefix, library, rows, namespaces)
    if rates["status"] == "missing_primary_state":
        for item in rows.values():
            item["rna_ambient_fraction_status"] = rates["status"]
    sources = _axis_sources(identity_root, library)
    final_path, final_info = sources["final_calls"]
    _attach_final_calls(final_path, final_info, library, rows, namespaces)
    path, axis = sources["rna_axis"]
    axis["endpoint_scope"] = "exact nominated pair and each named component"
    physical_pairs = {namespaces[key]: pair for key, pair in pairs.items()}
    scored = read_rna_axis(path, library, physical_pairs, namespaces) if pairs else {}
    if path is not None and axis["stamp"] != _stamp(path):
        raise RuntimeError(f"RNA axis changed during droplet analysis: {path}")
    for barcode, evidence in scored.items():
        if path is None:
            evidence.update(rna_site_status=axis["status"], rna_reference_status=axis["status"])
        interpretation = "unavailable"
        best = None
        if evidence["rna_site_status"] == "available":
            order = evidence["rna_site_order"]
            if order == "pair_lower_loss":
                ratio = evidence["rna_site_pair_parental_fraction"]
                interpretation = ("pair_fit_collapses_to_one_parent" if ratio in (0., 1.)
                                  else "pair_lower_loss_both_parents")
            else:
                interpretation = order
            a, b = canonical(pairs[barcode]).split("+")
            diff = evidence["rna_site_a_brier"] - evidence["rna_site_b_brier"]
            if abs(diff) > 1e-12:
                best = a if diff < 0 else b
        rows[barcode].update(evidence, rna_ambient_fit_interpretation=interpretation,
                             rna_site_best_component=best)
    axis["nominated_pair_status_counts"] = dict(Counter(x["rna_site_status"] for x in scored.values()))
    return rows, dict(primary_ambient=rates, rna_axis=axis, published_line_context=final_info)
