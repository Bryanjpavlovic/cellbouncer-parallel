"""Read saved parental and discordant donor comparisons inside a library worker.

The public key is (capture_barcode, left, assay, right). PAIR means left, PARENT
means right. Native files are anchored stars. Only the actual two endpoints
are comparable. Measurement permissions and publication live outside this module.
"""
from __future__ import annotations

from collections import defaultdict
from copy import deepcopy
import csv
import gzip
from itertools import groupby
import json
import math
from pathlib import Path
import zlib

import final_identity_assessment as assessment
import identity_direct_comparison as direct
from identity_assay_evidence import _genotype_expectation_key as expectation
from identity_reconciliation_common import canonical_genotype as genotype, capture_barcode_key
from identity_replay_context import context
from identity_saved_sources import resolve_score_sources, GATHER, RECEIPT

RULE_VERSION = 'numeric-nn-r25'
_ASSAYS = ("rna", "atac")
_RAW, _ADJ = assessment.REFERENCE_MODEL, assessment.AMBIENT_MODEL
_PAIRED = assessment.PAIRED_AMBIENT_MODEL
_FIELDS = {"library", "assay", "barcode", "candidate_a", "candidate_b", "donor_genotype",
           "final_donor_genotype", "expectation_model", "evidence_status", "axis_status"}
_NO_RESULT = {"", ".", "NA", "N/A", "MISSING", "NOT_REQUESTED", "NOT_ATTEMPTED",
              "NOT_MEASURED", "UNAVAILABLE", "CAPTURE_KEY_UNRESOLVED"}
_EMPTY = (0, False, False, "NOT_MEASURED", False)
_ERRORS = (OSError, RuntimeError, EOFError, zlib.error, csv.Error, KeyError,
           AttributeError, IndexError, OverflowError, ValueError, TypeError)


def _paths(config, field, n, assay):
    records = config.get(field) or {}
    entry = records.get(f"lib{n}", records.get(str(n), {})).get(assay) or []
    return [Path(x).resolve() for x in ([entry] if isinstance(entry, (str, Path)) else entry)]


def _layer_files(root, seal, lib, assay):
    """Locate only recorded target layers, without scanning the other assay.

    The legacy saved_requests helper counts requests across both assays. A
    broken RNA request or result can otherwise suppress valid ATAC evidence.
    Keep explicitly declared paths even when missing so _sources reports them.
    """
    source = seal.get("source", {})
    layers = source.get("donor_repair_layers") or []
    if not layers and source.get("donor_repair_source"):
        layers = [(source["donor_repair_source"], "nominated_assay_contrasts_v1")]
    bases = []
    for pin, version in layers:
        if len(str(pin)) != 64 or any(c not in "0123456789abcdef" for c in str(pin)):
            continue
        base = root / "targeted_donor_comparisons" / str(pin) / "nominations"
        if version != "nominated_assay_contrasts_v1":
            if not version or str(version) in {".", ".."} or Path(str(version)).name != str(version):
                raise ValueError(f"Invalid saved comparison layer path: {version}")
            base /= str(version)
        bases.append(base)
    declared = set()
    for name in source.get("donor_repair_files", ()):
        path = root / name
        if "targeted_donor_comparisons" not in path.parts:
            continue
        if path.name == "plan.json":
            bases.append(path.parent)
        elif (path.parent.parent.parent.name == "results" and path.parent.parent.name == lib
              and path.parent.name in _ASSAYS
              and path.name in {"targeted_scores.json", path.parent.name + ".tsv.gz"}):
            bases.append(path.parents[3])
            if path.parent.name == assay:
                declared.add(path.with_name(assay + ".tsv.gz"))
    for base in dict.fromkeys(bases):
        path = base / "results" / lib / assay / (assay + ".tsv.gz")
        if path in declared or path.is_file():
            yield path.resolve()


def _metadata(config, n, assay):
    """Use the ledger's resolved generation, without preparing upstream analyses."""
    supplied = config.get("replay_source_metadata") or {}
    ledger = config.get("ledger")
    identity = config.get("identity_root") or config.get("source_root")
    if ledger:
        aggregate = Path(ledger).resolve(strict=True).parent
    elif supplied or config.get("source_generation"):
        aggregate = Path(supplied.get("generation") or config["source_generation"]).resolve() / "aggregate"
    elif identity:
        folder = Path(identity).resolve()
        current = folder / "aggregate/.identity_releases/current"
        aggregate = (current.resolve() / "aggregate" if current.is_dir() else
                     folder if folder.name == "aggregate" else folder / "aggregate")
    elif config.get("native_score_paths"):
        # A file-only configuration permits grading. The native backend will
        # independently require the real worker inputs before any computation.
        paths = _paths(config, "native_score_paths", n, assay)
        if not paths:
            raise ValueError(f"No declared native sources for lib{n}")
        aggregate = paths[0].parent / "aggregate"
    else:
        raise ValueError("No saved source generation or native score paths")
    generation = aggregate.parent
    if supplied and ledger and Path(supplied["generation"]).resolve() != generation:
        raise ValueError("Saved replay source differs from selected ledger generation")
    record = aggregate / "replay_source_manifest.json"
    manifest = json.loads(record.read_text()) if record.is_file() else {}
    seal = deepcopy(supplied.get("seal") or manifest.get("seal") or {})
    if not seal and (aggregate / RECEIPT).is_file():
        try:
            data = json.loads((aggregate / RECEIPT).read_text())
            if isinstance(data, dict) and isinstance(data.get("source"), dict):
                seal = data
        except (UnicodeError, ValueError):
            # Historical receipt digests are optional. Score indexes stand alone.
            pass
    root = generation.parent.parent.parent if generation.parent.name == ".identity_releases" else generation
    root = Path(supplied.get("root") or manifest.get("identity_root") or root).resolve()
    prior = supplied.get("prior_requests", manifest.get("prior_requests", []))
    measurement = Path(supplied.get("measurement_generation") or generation).resolve()
    pinned = deepcopy(supplied.get("measurement_seal") or seal)
    lib = f"lib{n}"
    index = measurement / "aggregate" / GATHER
    if index.is_file() or "replay_native_sources" in pinned:
        locations = resolve_score_sources(index.with_name(RECEIPT), pinned, [lib], check_paths=False)
    else:
        locations = {lib: {"locations": {}}}
    entry = locations[lib]["locations"]
    paths = _paths(config, "native_score_paths", n, assay)
    if entry.get(assay):
        paths.append(Path(entry[assay]))
    if len(set(paths)) > 1:
        raise ValueError(f"Conflicting native score locations for {lib}/{assay}")
    if paths:
        entry[assay] = str(paths[0])
    pinned["replay_native_sources"] = locations
    files = {assay: list(_layer_files(root, seal, lib, assay))}
    for t in prior:
        if t["assay"] == assay and int(str(t["library"]).removeprefix("lib")) == n:
            files[assay].append((Path(t["directory"]) / f"{assay}.tsv.gz").resolve())
    files[assay].extend(_paths(config, "targeted_score_paths", n, assay))
    return str(measurement), pinned, files


def _sources(metadata, n, assay):
    generation, seal, targeted = metadata
    if assay not in _ASSAYS:
        raise ValueError(f"Unknown assay {assay!r}")
    locations = seal["replay_native_sources"][f"lib{n}"]["locations"]
    if not locations.get(assay):
        raise FileNotFoundError(f"No saved native score source for lib{n}/{assay}")
    native = Path(locations[assay])
    if native in targeted[assay]:
        raise ValueError(f"Conflicting native and targeted roles for {native}")
    paths = [native, *dict.fromkeys(targeted[assay])]
    for p in paths:
        if not p.is_file():
            raise FileNotFoundError(f"Missing declared {assay} score source {p}")
    return generation, seal, paths


def sources(config, n, assay):
    """Return generation, pinned seal, and the native followed by targeted tables."""
    with context(config):
        return _sources(_metadata(config, n, assay), n, assay)


def _request(key, n):
    barcode, left, assay, right = key
    cell = capture_barcode_key(barcode, n)
    if (cell[1] is None or barcode != f"{cell[0]}-{cell[1]}" or assay not in _ASSAYS
            or genotype(left) != left or genotype(right) != right):
        raise ValueError(f"Invalid comparison key for lib{n}: {key}")
    return cell, direct.dosage_pair(left, right)


def _rows(path, n, assay):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as h:
        rows = csv.DictReader(h, delimiter="\t")
        columns = rows.fieldnames or []
        if len(columns) != len(set(columns)) or not _FIELDS.issubset(columns):
            raise ValueError(f"Invalid score columns in {path}")
        for r in rows:
            if (None in r or None in r.values() or r["library"] != f"lib{n}"
                    or r["assay"].lower() != assay):
                raise ValueError(f"Wrong library, assay or field count in {path} row {rows.line_num}")
            yield r


def _check_row(r, a, b):
    if (not a or not b or genotype(r["donor_genotype"]) != a
            or genotype(r["final_donor_genotype"]) != b):
        raise ValueError("INVALID_SCORE_ENDPOINTS")


def _orient(vote, endpoint, edge):
    return direct._oriented_vote(vote, 1 if expectation(endpoint) == edge[0] else -1)


def _attempted(row, adjusted):
    """Use the same attempt contract for both native and targeted rows."""
    return (all(row[field].strip().upper() not in _NO_RESULT for field in ("evidence_status", "axis_status"))
            and direct._axis_attempted(row, ambient=adjusted))


def _direction_row(row, adjusted):
    """Repair a missing direction only on an available, verifiable measured axis.

    Native axis_numeric tests the signed Brier margin 2*N-D against the
    recorded tolerance. Older exports without that field use the existing
    comparison reader's tolerance of 1e-12 on the 0–100 axis. All repairs
    are in memory. The original files and the stability checks are unchanged.
    """
    if (not _attempted(row, adjusted) or row["evidence_status"] != "INFORMATIVE"
            or row["axis_status"] != "AVAILABLE"):
        return row
    if adjusted and (not direct._usable_fit(row) or assessment.ambient_axis_status(row) != "AVAILABLE"):
        return row
    n, d, axis = (assessment.number(row.get(k)) for k in ("axis_N", "axis_D", "axis_position_raw"))
    if not (math.isfinite(n) and math.isfinite(d) and d > 0 and math.isfinite(axis)
            and math.isclose(axis, 100 * n / d, rel_tol=1e-10, abs_tol=1e-10)):
        raise ValueError("Invalid native donor comparison statistics")
    margin = 2 * n - d
    if "brier_margin_b_minus_a" in row:
        recorded = assessment.number(row["brier_margin_b_minus_a"])
        if not math.isfinite(recorded) or not math.isclose(
                recorded, margin, rel_tol=1e-10, abs_tol=2e-14 * max(abs(n), d)):
            raise ValueError("Inconsistent saved Brier margin")
        margin = recorded
    if "axis_margin_tolerance" in row:
        tolerance = assessment.number(row["axis_margin_tolerance"])
        if not math.isfinite(tolerance) or tolerance < 0:
            raise ValueError("Invalid saved Brier margin tolerance")
        tied = abs(margin) <= tolerance
    else:
        tied = math.isclose(axis, 50, rel_tol=0, abs_tol=1e-12)
    expected = "TIE" if tied else "FINAL_SIDE" if margin > 0 else "COMPETITOR_SIDE"
    supplied = (row.get("direction") or "").strip().upper()
    if supplied not in _NO_RESULT and supplied != expected:
        # Legacy writers sometimes stored a side even at exact numeric zero.
        if not (tied and "axis_margin_tolerance" not in row and
                supplied in {"FINAL_SIDE", "COMPETITOR_SIDE"}):
            raise ValueError("Saved donor direction conflicts with its measured margin")
    return row if row.get("direction") == expected else dict(row, direction=expected)


def _native_tie_check(vote, offered, adjusted):
    """The generic reader rounds to a tie within 1e-12 of 50. A recorded
    native tolerance may resolve that interval. Such a side is always weak."""
    if vote[0] or not vote[2] or vote[3] != "TIED":
        return vote
    sides = {r["direction"] for r in offered
             if "axis_margin_tolerance" in r and r["evidence_status"] == "INFORMATIVE"
             and r["axis_status"] == "AVAILABLE" and r.get("direction") in {"FINAL_SIDE", "COMPETITOR_SIDE"}
             and (not adjusted or (direct._usable_fit(r) and assessment.ambient_axis_status(r) == "AVAILABLE"))}
    if len(sides) > 1:
        raise ValueError("DOSAGE_EQUIVALENT_SCORES_CONFLICT")
    if sides:
        return (1 if "FINAL_SIDE" in sides else -1, False, True, "NATIVE_MARGIN_SIDE", False)
    return vote


def _targeted(rows, edge):
    models = {}
    for r in rows:
        a, b = genotype(r["candidate_a"]), genotype(r["candidate_b"])
        _check_row(r, a, b)
        model = r["expectation_model"]
        if model not in {_RAW, _ADJ} or model in models:
            raise ValueError("UNKNOWN_OR_DUPLICATE_TARGETED_MODEL")
        adjusted = model == _ADJ
        if not _attempted(r, adjusted):
            models[model] = (_EMPTY, False)
            continue
        r = _direction_row(r, adjusted)
        vote = _native_tie_check(direct._axis_evidence(assessment, r, ambient=adjusted), [r], adjusted)
        models[model] = (_orient(vote, b, edge), True)
    return tuple(models.get(m, (_EMPTY, False)) for m in (_RAW, _ADJ))


def _native(rows, edge, left, right):
    models = defaultdict(dict)
    anchor = None
    for r in rows:
        model = r["expectation_model"]
        if model not in {_RAW, _ADJ, _PAIRED}:
            continue
        a, b = genotype(r["candidate_a"]), genotype(r["candidate_b"])
        _check_row(r, a, b)
        if anchor is not None and anchor != b:
            raise ValueError("MULTIPLE_NATIVE_ANCHORS")
        anchor = b
        if a in models[model]:
            raise ValueError("DUPLICATE_NATIVE_CANDIDATE_MODEL")
        # Unattempted adjusted placeholders cannot supply a direction or
        # prevent using a genuinely completed paired-model fallback.
        adjusted = model != _RAW
        models[model][a] = _direction_row(r, adjusted) if _attempted(r, adjusted) else None
    if anchor is None:
        raise ValueError("UNSUPPORTED_NATIVE_MODEL")
    for records in models.values():
        for name in [k for k, v in records.items() if v is None]:
            del records[name]
    rival = right if expectation(left) == expectation(anchor) else left
    grades = []
    for adjusted in (False, True):
        vote, conflict = direct._star_evidence(assessment, models, rival, ambient=adjusted)
        if conflict or vote[3] == "DOSAGE_EQUIVALENT_SCORES_CONFLICT":
            raise ValueError("DOSAGE_EQUIVALENT_SCORES_CONFLICT")
        # A partial publication can contain an adjusted model but no raw
        # model. Even a weak adjusted attempt must survive that situation.
        offered = list(models[_ADJ if adjusted else _RAW].values())
        if adjusted and (not offered or all(assessment.number(r.get("common_sites")) == 0 for r in offered)):
            offered.extend(models[_PAIRED].values())
        vote = _native_tie_check(vote, offered, adjusted)
        grades.append((_orient(vote, anchor, edge), bool(offered)))
    return tuple(grades)


def _scan(path, n, assay, targets, native=False, strict=False):
    """Commit only a complete file scan. A source error is never a request."""
    found, visited, count = {}, set(), 0
    for barcode, iterator in groupby(_rows(path, n, assay), lambda r: r["barcode"]):
        cell = capture_barcode_key(barcode, n)
        if cell[1] is None or cell in visited:
            raise ValueError(f"Noncontiguous or invalid physical capture {barcode!r} in {path}")
        visited.add(cell)
        requested = targets.get(cell)
        group, anchors = defaultdict(list), set()
        missing_endpoint = False
        for r in iterator:
            count += 1
            if not requested:
                if strict:
                    raise ValueError(f"Unexpected score cell {barcode} in {path}")
                continue
            a, b = genotype(r["candidate_a"]), genotype(r["candidate_b"])
            if not a or not b:
                if strict:
                    raise ValueError(f"Missing donor endpoint in {path}")
                # The missing endpoint could belong to any requested edge of
                # this physical cell. Never declare those edges absent.
                missing_endpoint = True
                continue
            if native and r["expectation_model"] in {_RAW, _ADJ, _PAIRED}:
                anchors.add(b)
            if expectation(a) == expectation(b):
                if strict:
                    raise ValueError("Unexpected equivalent score endpoints")
                continue
            edge = direct.dosage_pair(a, b)
            if edge in requested:
                if strict and (r["candidate_b"], r["candidate_a"]) != (requested[edge][1], requested[edge][3]):
                    raise ValueError(f"Unexpected targeted endpoint spelling or orientation for {barcode} in {path}")
                group[edge].append(r)
            elif strict:
                raise ValueError(f"Unexpected score endpoint for {barcode} in {path}")
        if not requested:
            continue
        for edge, key in requested.items():
            try:
                if missing_endpoint:
                    raise ValueError("MISSING_CELL_SCORE_ENDPOINT")
                if len(anchors) > 1:
                    raise ValueError("MULTIPLE_NATIVE_ANCHORS")
                if edge in group:
                    records = group[edge]
                    found[cell, edge] = (_native(records, edge, key[1], key[3])
                                         if native else _targeted(records, edge))
                elif native and anchors and expectation(next(iter(anchors))) not in edge:
                    found[cell, edge] = "OFF_ANCHOR"
            except _ERRORS as exc:
                if strict:
                    raise
                found[cell, edge] = f"INVALID_SAVED_COMPARISON {exc}"
    if count == 0:
        raise ValueError(f"Empty saved score table {path}")
    return found, count


def _label(vote, attempted, sign):
    direction, stable, measured, _, qualified = vote
    if not measured:
        return "UNINFORMATIVE" if attempted else "NO_AXIS"
    if direction not in {-1, 0, 1} or qualified and (not stable or not direction):
        raise ValueError("Invalid saved comparison grade")
    if direction == 0:
        return "TIE"
    return ("" if qualified else "WEAK_") + ("PAIR" if sign * direction == 1 else "PARENT")


def _result(key, edge, parts, paths):
    votes = [_EMPTY, _EMPTY]
    attempted = [False, False]
    complete = set()
    off_anchor = False
    previous = None
    for i, part in enumerate(parts):
        if part is None:
            continue
        if part == "OFF_ANCHOR":
            off_anchor = True
            continue
        if isinstance(part, str):
            raise ValueError(part)
        if all(attempt for vote, attempt in part):
            complete.add("TARGETED" if i else "NATIVE")
            if i:
                if previous is not None and previous != part:
                    raise ValueError("CONFLICTING_IMMUTABLE_TARGETED_VOTES")
                previous = part
        elif not any(attempt for vote, attempt in part):
            raise ValueError("EXISTING_SCORE_WITHOUT_CONFIRMED_ATTEMPT")
        for j, (vote, attempt) in enumerate(part):
            merged, conflict = direct._combine_axis(votes[j], vote)
            if conflict or merged[3] == "SAVED_AND_TARGETED_COMPARISONS_DISAGREE":
                raise ValueError("SAVED_COMPARISON_DIRECTIONS_DISAGREE")
            votes[j], attempted[j] = merged, attempted[j] or attempt
    sign = 1 if expectation(key[1]) == edge[0] else -1
    raw, adjusted = (_label(v, a, sign) for v, a in zip(votes, attempted))
    if complete:
        status = "REUSED_PRODUCTION_" + "_AND_".join(sorted(complete))
    elif any(attempted):
        status = "SAVED_PARTIAL_COMPARISON"
    else:
        status = "MISSING_SAVED_COMPARISON" + ("_OFF_ANCHOR" if off_anchor else "")
    return dict(raw=raw, adjusted=adjusted, source_issue="", lookup=status,
                source="|".join(str(p) for p, part in zip(paths, parts) if part and part != "OFF_ANCHOR"))


def _error(exc):
    return dict(raw="NO_AXIS", adjusted="NO_AXIS", source_issue=str(exc)[:512] or type(exc).__name__,
                lookup="UNAVAILABLE", source="")


def lookup(config, n, wanted, *, logs=None):
    """Return a per-physical-contrast grade or a source diagnostic, never compute."""
    if not wanted:
        return {}
    outputs, requests = {}, defaultdict(dict)
    for key in wanted:
        try:
            requests[key[2]][key] = _request(key, n)
        except _ERRORS as exc:
            outputs[key] = _error(exc)
    if not requests:
        return outputs
    if logs is None:
        logs = []
    with context(config):
        for assay, selected in requests.items():
            targets = defaultdict(dict)
            for k, (cell, edge) in selected.items():
                targets[cell][edge] = k
            try:
                metadata = _metadata(config, n, assay)
                _, _, paths = _sources(metadata, n, assay)
                scans = []
                for i, path in enumerate(paths):
                    matches, count = _scan(path, n, assay, targets, native=i == 0)
                    scans.append(matches)
                    logs.append(dict(library=f"lib{n}", assay=assay, status="READ", path=str(path),
                                     role="targeted" if i else "native", rows=count, requested=len(selected),
                                     matched=sum(isinstance(value, tuple) for value in matches.values())))
            except _ERRORS as exc:
                logs.append(dict(library=f"lib{n}", assay=assay, status="SOURCE_UNAVAILABLE",
                                 detail=str(exc)[:512]))
                outputs.update({k: _error(exc) for k in selected})
                continue
            for k, identity in selected.items():
                try:
                    outputs[k] = _result(k, identity[1], [s.get(identity) for s in scans], paths)
                except _ERRORS as exc:
                    outputs[k] = _error(exc)
    return outputs


def grade(path, n, assay, wanted):
    """Require exactly the supplied targeted assay keys and both native models."""
    targets = defaultdict(dict)
    for k in wanted:
        cell, edge = _request(k, n)
        if assay != k[2] or edge in targets[cell]:
            raise ValueError("Wrong assay or duplicate equivalent request")
        targets[cell][edge] = k
    found, count = _scan(Path(path), n, assay, targets, strict=True)
    if len(found) != len(wanted) or count != 2 * len(wanted):
        raise ValueError(f"Targeted scores do not cover exactly two models per request in {path}")
    result = {}
    for (cell, edge), pair in found.items():
        key = targets[cell][edge]
        sign = 1 if expectation(key[1]) == edge[0] else -1
        grades = tuple(_label(vote, attempted, sign) for vote, attempted in pair)
        if "NO_AXIS" in grades:
            raise ValueError(f"Incomplete targeted score results for {key}")
        result[key] = grades
    return result
