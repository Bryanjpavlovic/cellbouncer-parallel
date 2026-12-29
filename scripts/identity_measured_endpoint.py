"""Bind a measured donor winner to its own biological, species and MT evidence."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from evidence_files import persistent_stamp
from identity_replay_context import active as replay_active, policy as replay_policy
from identity_reconciliation_common import _donor_identity, _release_comparison, canonical_genotype, clean, donor_components
import mt_pairwise_contract as mt


MEASURED_ENDPOINT_FIELDS = (
    "measured_endpoint_genotype", "measured_endpoint_admissibility",
    "measured_endpoint_species_status", "measured_endpoint_mt_status",
    "measured_endpoint_mt_donors", "measured_endpoint_mt_opposing_donors",
    "measured_endpoint_source_key",
)

def _subject(row):
    if row.get("direct_comparison_status") != "SUPPORTED" or str(row.get("direct_comparison_complete")).upper() != "TRUE":
        return ""
    winner = _donor_identity(row.get("direct_comparison_winner", ""))
    return winner if winner and winner not in map(_donor_identity, _release_comparison(row)) else ""


@lru_cache(maxsize=8)
def _manifest_sources(manifest_stamp, trusted_replay=False):
    path = Path(manifest_stamp[0])
    data = json.loads(path.read_text())
    if not trusted_replay and tuple(persistent_stamp(path)) != manifest_stamp:
        raise ValueError(f"Decision manifest changed during lookup: {path}")
    files = defaultdict(list)
    for name, stamp in data.get("input_generations", {}).get("measurements", {}).items():
        if trusted_replay:
            # The manifest is a path index here, not an admission receipt.
            files[Path(name).name].append((name, None))
        elif stamp and len(stamp) == 5 and stamp[1] is not None:
            files[Path(name).name].append((name, tuple(stamp)))
    return files, data


def _verify(source):
    if replay_active():
        if source:
            # Reading an input is still required; historical metadata is not.
            with Path(source[0]).open("rb"):
                pass
        return
    if source and tuple(persistent_stamp(source[0])) != source[1]:
        raise ValueError(f"Input generation differs from the validated decision manifest: {source[0]}")


def _source(files, basename, *, required=False):
    values = files.get(basename, ())
    if len(values) > 1:
        raise ValueError(f"Ambiguous saved input {basename}")
    if values:
        if replay_active() and not required and not Path(values[0][0]).is_file():
            return None
        _verify(values[0])
        return values[0]
    if replay_active() and required:
        raise FileNotFoundError(f"Required saved replay data are not listed in the decision inputs: {basename}")
    return None


def _table(source, columns):
    path = Path(source[0])
    with (gzip.open(path, "rt", newline="") if path.suffix == ".gz" else path.open(newline="")) as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if not set(columns) <= set(rows.fieldnames or ()):
            raise ValueError(f"Required columns missing in {path}: {sorted(set(columns) - set(rows.fieldnames or ()))}")
        yield from rows
    _verify(source)


@lru_cache(maxsize=8)
def _metadata(lines_source, donors_source, panel_source):
    from identity_reconciliation import panel_species
    lines = {canonical_genotype(r["canonical_genotype"]) for r in _table(lines_source, ("canonical_genotype",))} if lines_source else set()
    donors = {clean(r["donor_id"]) for r in _table(donors_source, ("donor_id",))} if donors_source else set()
    panel = panel_species(panel_source[0]) if panel_source else {}
    _verify(panel_source)
    return lines, donors, panel


def _mt_result(native, donor, threshold):
    """Use the same signed reciprocal edge, depth eligibility and threshold as the native scorer."""
    menu = "|".join(sorted(native)) or "NA"
    if donor not in native or len(native) < 2:
        return "UNMEASURED", menu, "NA"
    if any(row.get("schema_version") != mt.SCHEMA or row.get("mt_uncertainty_policy") != mt.POLICY
           for row in native.values()):
        return "UNMEASURED", menu, "NA"   # Legacy scalar scores do not name reciprocal contrasts.
    edges = mt.validated_pairs(native)[donor]
    return _mt_edge_result(edges, threshold, menu)


def _mt_edge_result(edges, threshold, menu):
    if not edges:
        return "UNMEASURED", menu, "NA"
    opposition = []
    supported = True
    for rival, p in edges.items():
        cutoff = max(threshold, p["min_log_bf"])
        positive = p["eligible"] and p["delta"] > 0 and p["delta"] >= cutoff
        negative = p["eligible"] and p["delta"] < 0 and -p["delta"] >= cutoff
        if negative:
            opposition.append(rival)
        supported &= bool(positive)
    status = "CONTRADICTS" if opposition else "SUPPORTS" if supported else "NO_DECISIVE_COMPARISON"
    return status, menu, "|".join(sorted(opposition)) or "NA"


def _native_rows(source, library, targets):
    """Decompress once, decoding the large MT evidence columns only for requested barcode keys."""
    bare_or_gem_one = re.compile(r"([ACGT]{16})(?:-1)?").fullmatch
    aliases = {}
    for barcode in targets:
        match = bare_or_gem_one(barcode)
        key = match[1] if match else barcode
        if key in aliases:
            raise ValueError(f"Ambiguous MT barcode aliases in {library}: {barcode}")
        aliases[key] = barcode
    keys = {spelling.encode(): value for key, value in aliases.items()
            for spelling in ((key, key+"-1") if bare_or_gem_one(key) else (key,))}
    donor_rows = defaultdict(dict)
    seen_spelling = {}
    with gzip.open(source[0], "rb") as stream:
        header = stream.readline().decode().rstrip("\r\n").split("\t")
        if header[:2] == ["library", "barcode"] and "mt_pairwise_evidence" not in header:
            # Optional legacy products can contain scalar fits or a header-only placeholder.
            # Neither establishes winner-specific MT opposition.
            _verify(source)
            return {}
        if header[:2] != ["library", "barcode"] or not mt.HEADER <= set(header):
            raise ValueError(f"Unexpected native MT score header: {source[0]}")
        for line in stream:
            lib, barcode, rest = line.split(b"\t", 2)
            if lib not in (library.encode(), library.removeprefix("lib").encode()):
                raise ValueError(f"Cross-library MT input: {source[0]}")
            bc = keys.get(barcode)
            if bc is None:
                continue
            if seen_spelling.setdefault(bc, barcode) != barcode:
                raise ValueError(f"Duplicate native MT barcode aliases: {library}/{bc}")
            values = next(csv.reader([rest.decode()], delimiter="\t"))
            if len(values) != len(header) - 2:
                raise ValueError(f"Incomplete MT row: {library}/{bc}")
            row = dict(zip(header[2:], values))
            donor = row["donor_genotype"]
            if len(donor_components(donor)) != 1:
                continue
            prev = donor_rows[bc].setdefault(donor, row)
            for col in ("mt_pairwise_evidence", "schema_version", "mt_uncertainty_policy", "mt_interval_method", "mt_barcode_key_policy"):
                if prev.get(col) != row.get(col):
                    raise ValueError(f"Inconsistent MT probes: {library}/{bc}/{donor}")
    _verify(source)
    return donor_rows


@lru_cache(maxsize=96)
def _saved_mt_results(source, library, targets, threshold):
    native = _native_rows(source, library, dict(targets))
    return {b: _mt_result(native.get(b, {}), donor, threshold) for b, donor in targets}


def measure_endpoints(decisions_root, library, rows, *, reuse=False):
    """Return source-bound evidence keyed by the exact barcode, scanning only if this capture needs it.

    Reuse is restricted to rows from an authenticated previous release with an identical
    winner and measurement generation. A validator can independently request recomputation.
    """
    from identity_reconciliation import candidate_biological_status, species_status
    from math import isfinite
    selected = {}
    for row in rows:
        donor = _subject(row)
        if donor:
            bc = row["barcode"]
            if row["library"] != library or bc in selected:
                raise ValueError(f"Wrong capture or duplicate measured donor in {library}: {bc}")
            selected[bc] = donor, row
    if not selected:
        return {}
    manifest = Path(decisions_root) / "reconciliation_manifest.json"
    replay = replay_active()
    files, data = _manifest_sources((str(manifest),) if replay else tuple(persistent_stamp(manifest)), replay)
    sizes = {len(donor_components(donor)) for donor, _ in selected.values()}
    lines_source = _source(files, "global_biological_lines.tsv", required=replay and 2 in sizes)
    donors_source = _source(files, "global_donors.tsv", required=replay and 1 in sizes)
    panel_source = _source(files, Path(data.get("panel_metadata") or "panel_metadata.tsv").name)
    qc_source = _source(files, f"{library}.call_qc.tsv.gz")
    mt_source = _source(files, f"{library}.mt_identity_scores.tsv.gz",
                        required=replay and 1 in sizes and bool(data.get("required_native_mt")))
    threshold = (replay_policy().get("mt_support_delta_ll") if replay else
                 data.get("decision_thresholds", {}).get("mt_support_delta_ll"))
    required = data.get("required_native_mt")
    if threshold is not None and (not isfinite(float(threshold)) or float(threshold) < 0):
        raise ValueError("Invalid recorded MT support threshold")
    # The validated manifest pins the source paths. Source keys identify the methods
    # and the measurements; editing a comment in a producer cannot invalidate them.
    key = "replay-unverified-saved-evidence" if replay else hashlib.sha256(json.dumps(("measured_donor_endpoint_v1", library, lines_source, donors_source,
                                     panel_source, qc_source, mt_source, required, threshold),
                                    separators=(",", ":")).encode()).hexdigest()
    result = {}
    todo = {}
    for bc, (donor, row) in selected.items():
        if (reuse and not replay and row.get("measured_endpoint_source_key") == key
                and row.get("measured_endpoint_genotype") == donor
                and all(field in row for field in MEASURED_ENDPOINT_FIELDS)):
            result[bc] = {f: row[f] for f in MEASURED_ENDPOINT_FIELDS}
        else:
            todo[bc] = donor
    if not todo:
        return result

    print(f"{library}: checking saved species and mitochondrial evidence for {len(todo):,} measured donor winners", flush=True)
    lines, donors, panel = _metadata(lines_source, donors_source, panel_source)
    observed = {}
    if qc_source:
        for r in _table(qc_source, ("barcode", "species_best_identity")):
            bc = r["barcode"]
            if bc not in todo:
                continue
            if bc in observed:
                raise ValueError(f"Duplicate species evidence for {library}/{bc}")
            observed[bc] = {"species_best_identity": r["species_best_identity"]}
    targets = tuple(sorted((b, d) for b, d in todo.items() if len(donor_components(d)) == 1))
    mt_by_cell = _saved_mt_results(mt_source, library, targets, float(threshold)) if mt_source and targets and threshold is not None else {}
    for bc, donor in todo.items():
        parts = donor_components(donor)
        _, admissible = candidate_biological_status(donor, {}, lines, donors)
        if len(parts) > 1:
            mt_default = "NOT_APPLICABLE"
        elif not mt_source and required is False:
            mt_default = "NOT_REQUESTED"
        else:
            mt_default = "UNMEASURED"
        status, menu, rivals = mt_by_cell.get(bc, (mt_default, "NA", "NA"))
        species = (species_status(donor, observed[bc], panel) if bc in observed and all(part in panel for part in parts)
                   else "UNAVAILABLE")
        result[bc] = dict(zip(MEASURED_ENDPOINT_FIELDS, (donor, admissible, species, status, menu, rivals, key)))
    return result


def bind_rows(rows, evidence):
    """Replace cached winner annotations, clearing them if this barcode no longer has a third winner."""
    for row in rows:
        measured = evidence.get(row["barcode"])
        if measured:
            row.update(measured)
        else:
            for name in MEASURED_ENDPOINT_FIELDS:
                row[name] = "NA"
