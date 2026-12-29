"""Initial no-swap decisions from saved evidence, with explicit compute-only parent recovery."""
from __future__ import annotations

import csv
import os
import gzip
import json
import math
import re
import zlib
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path

import identity_initial_rules as rules

RULE_VERSION = 'numeric-nn-r25'

NOMINATION_CONTRACT = 'INITIAL_DEMUX_NUMERIC_NN_V7'

SOURCE_FILES = ("identity_initial_rules.py", "identity_initial_mt.py", "identity_parent_scores.py",
                "identity_parent_measurements.py", "identity_parent_import.py")

SCHEMA = "identity_session_inventory_v1"
STAGES = {
    "prepare": {"scope": "cohort", "session": "shared", "deps": [], "cpus": 1, "mem": "4G", "modules": ["miniforge/3", "genomics-base/latest"]},
    "brier": {"scope": "library", "session": "session01", "deps": ["prepare"], "cpus": 1, "mem": "4G", "modules": ["miniforge/3", "genomics-base/latest"]},
    "reconciliation": {"scope": "library", "session": "session02", "deps": ["prepare"], "cpus": 1, "mem": "32G", "modules": ["miniforge/3", "genomics-base/latest"]},
    "doublets": {"scope": "library", "session": "session03", "deps": ["prepare"], "cpus": 1, "mem": "4G", "modules": ["miniforge/3", "genomics-base/latest"]},
}
_CAPTURE = re.compile(r"([ACGT]{16})(?:-([1-9][0-9]*))?(?:[-_](?:lib|Tet_2025_Multiome-RNA_)([1-9][0-9]*))?", re.I)
_MISSING = {"", ".", "na", "nan", "none", "null", "unavailable"}
PRIMARY_PRODUCTS = {
    "brier": ("brier_cells.tsv.gz", "coverage.tsv", "axis_distributions.tsv"),
    "reconciliation": ("branch_cells.tsv.gz", "rule_assignments.tsv.gz", "parent_targets.tsv.gz", "disagreement_targets.tsv.gz", "initial_routes.tsv", "branch_totals.tsv", "branch_counts.tsv", "nn_scores.tsv.gz", "nn_distributions.tsv"),
    "doublets": ("doublet_ambient_inventory.tsv.gz", "ambient_summary.tsv", "source_inventory.tsv"),
}
BRANCHES = rules.BRANCHES


def clean(value):
    value = "" if value is None else str(value).strip()
    return "" if value.lower() in _MISSING else value


def number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def libnum(value):
    text = str(value).strip()
    if text.startswith("lib"):
        text = text[3:]
    if not text.isdigit() or int(text) < 1:
        raise ValueError(f"Invalid library label: {value!r}")
    return int(text)


def capture_key(value, library):
    match = _CAPTURE.fullmatch(str(value).strip())
    if not match or (match[3] and int(match[3]) != libnum(library)):
        raise ValueError(f"Invalid or cross-library physical barcode: {value!r}")
    return match[1].upper(), int(match[2] or 1)


def genotype(value):
    value = clean(value)
    if not value or value.startswith("M{") or any(x in value for x in "|;,{}"):
        return value
    return "+".join(sorted(x.strip() for x in value.split("+") if x.strip()))


def components(value):
    value = genotype(value)
    if not value or value.startswith("M{") or any(x in value for x in "|;,{}"):
        return ()
    return tuple(value.split("+"))


def _open(path, mode="rt"):
    return gzip.open(path, mode, newline="", compresslevel=1) if str(path).endswith(".gz") else open(path, mode, newline="")


def _header(path):
    with _open(path) as handle:
        fields = next(csv.reader(handle, delimiter="\t"), [])
    if not fields or len(set(fields)) != len(fields) or any(not x for x in fields):
        raise ValueError(f"Missing, blank, or duplicate TSV header: {path}")
    return fields


def _rows(path):
    with _open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if not fields or len(fields) != len(set(fields)) or any(not f for f in fields):
            raise ValueError(f"Invalid TSV header: {path}")
        for line, row in enumerate(reader, 2):
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"Malformed shared TSV row {line}: {path}")
            yield row


def _field(row, key):
    if key not in row:
        return "FIELD_ABSENT"
    return clean(row[key]) or "VALUE_MISSING"


def _first(row, *fields):
    return next((clean(row.get(f)) for f in fields if clean(row.get(f))), "")


def _write(root, name, fields, rows):
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with _open(path, "wt") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="raise")
        writer.writeheader()
        for row in rows:
            writer.writerow({f: "NA" if row.get(f) is None else row.get(f, "") for f in fields})
            n += 1
    return {"path": name, "fields": fields, "rows": n}


def _finish(root, summary, products):
    for product in products:
        product["size_bytes"]=(root/product["path"]).stat().st_size
    summary.update(schema=SCHEMA, products=products, scientific_scope=("NO_SWAP_DECISION_REVIEW" if summary.get("stage")=="reconciliation" else "READ_ONLY_FIRST_ROUND_INVENTORY"), production_modified=False)
    (root / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")
    return summary


def _physical_key(record, library):
    key = capture_key(record['barcode'],library)
    explicit = clean(record.get('capture_barcode'))
    if explicit and explicit != f'{key[0]}-{key[1]}':
        raise ValueError('Conflicting capture barcode')
    return key


def _originals_for_projection(path, libraries):
    """Join the full demux field once on the preparation worker for a narrow ledger."""
    full = path.with_name('identity_reconciliation_final_cells.tsv.gz')
    if path == full or not full.is_file() or 'demux_original_assignment' not in _header(full):
        return {}, ''
    lookup = {}
    for row in _rows(full):
        n = libnum(row['library'])
        if n not in libraries:
            continue
        key = n, _physical_key(row, n)
        if key in lookup:
            raise ValueError(f'Duplicate full ledger key {key}')
        lookup[key] = row['demux_original_assignment']
    return lookup, str(full)


def _prepare(config, root):
    path = Path(config["ledger"])
    if not path.is_absolute():
        raise ValueError("ledger must be an absolute path")
    path = path.resolve(strict=True)
    libraries = sorted({libnum(x) for x in config["libraries"]})
    if not libraries:
        raise ValueError("No selected libraries")
    fields = _header(path)
    if not {"library", "barcode"}.issubset(fields):
        raise ValueError("Shared ledger requires library and barcode columns")
    originals, provenance = {}, ''
    if 'original_assignment' in fields and 'demux_original_assignment' not in fields:
        originals, provenance = _originals_for_projection(path, set(libraries))
        fields = [*fields, 'demux_original_assignment']
    stamp = path.stat() if config.get('run_mode')!='replay_only' else None
    counts = {str(n): 0 for n in libraries}
    seen = {n: set() for n in libraries}
    rejected = defaultdict(list)
    names, writers = {}, {}
    with ExitStack() as stack:
        for n in libraries:
            name = f"libraries/lib{n}.cells.tsv.gz"
            target = root / name
            target.parent.mkdir(parents=True, exist_ok=True)
            handle = stack.enter_context(_open(target, "wt"))
            writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            names[n], writers[n] = name, writer
        for row in _rows(path):
            n = libnum(row["library"])
            if n not in seen:
                continue
            counts[str(n)] += 1
            if str(n) in rejected:
                continue
            try:
                key = _physical_key(row, n)
                if key in seen[n]:
                    raise ValueError("DUPLICATE_PHYSICAL_CAPTURE_KEY: " + row["barcode"])
            except ValueError as exc:
                rejected[str(n)].append(str(exc))
                continue
            seen[n].add(key)
            if 'demux_original_assignment' in fields and 'demux_original_assignment' not in row:
                row['demux_original_assignment'] = originals.pop((n, key), '')
            row["library"] = f"lib{n}"
            writers[n].writerow(row)
    now = path.stat()
    if stamp and (stamp.st_size, stamp.st_mtime_ns, stamp.st_ino) != (now.st_size, now.st_mtime_ns, now.st_ino):
        raise ValueError("Shared ledger changed while being read")
    products, valid = [], []
    for n in libraries:
        if counts[str(n)] == 0:
            rejected[str(n)].append("NO_ROWS_FOR_REQUESTED_LIBRARY")
        if str(n) in rejected:
            (root / names[n]).unlink(missing_ok=True)
        else:
            valid.append(n)
            products.append({"path": names[n], "fields": fields, "rows": counts[str(n)]})
    return _finish(root, {"stage": "prepare", "unit": 0, "status": "PARTIAL" if rejected else "COMPLETE",
        "selected_libraries": libraries, "valid_libraries": valid,
        "rejected_libraries": dict(rejected), "source_rows_by_library": counts,
        "published_rows_by_library": {str(n): counts[str(n)] for n in valid},
        "source_path": str(path), "source_size_bytes": now.st_size, "source_mtime_ns": now.st_mtime_ns,
        "source_columns": _header(path), "demux_originals_from_full_ledger": provenance,
        "denominator": "SELECTED_ROWS_IN_PROVIDED_LEDGER",
        "coverage_limitation": "Ledger scope is not independent proof of the complete called-cell universe."}, products)


def _prepared(library, config):
    root = Path(config["prepare_dir"])
    if not root.is_absolute():
        raise ValueError("prepare_dir must be an absolute path")
    summary = json.loads((root / "summary.json").read_text())
    if summary.get("schema") != SCHEMA or summary.get("stage") != "prepare":
        raise ValueError("Unrecognized prepared input")
    if Path(summary["source_path"]) != Path(config["ledger"]).resolve():
        raise ValueError("Prepared ledger differs from the configured ledger")
    if library not in summary.get("valid_libraries", []):
        reason = summary.get("rejected_libraries", {}).get(str(library), ["NOT_PREPARED"])
        raise ValueError(f"lib{library} input unavailable: {'; '.join(reason)}")
    path = root / f"libraries/lib{library}.cells.tsv.gz"
    rows = list(_rows(path))
    if len(rows) != summary["published_rows_by_library"][str(library)]:
        raise ValueError(f"lib{library} prepared row count differs from summary")
    keys = [_physical_key(row, library) for row in rows]
    if len(keys) != len(set(keys)) or any(libnum(row["library"]) != library for row in rows):
        raise ValueError(f"lib{library} invalid prepared cell keys")
    return rows, str(path), _header(path)


def _axis_bin(value):
    if value is None:
        return "MISSING_OR_NONFINITE"
    if value < 0:
        return "<0"
    if value > 100:
        return ">100"
    if value == 100:
        return "100"
    return f"[{int(value // 10) * 10},{int(value // 10) * 10 + 10})"


def _algebra(row, prefix, axis):
    names = [prefix + "_axis_" + c for c in "NDW"]
    if any(x not in row for x in names):
        return "UNAVAILABLE_FIELDS_ABSENT"
    values = [number(row.get(x)) for x in names]
    if axis is None or any(x is None for x in values):
        return "UNAVAILABLE_MISSING_OR_NONFINITE"
    n, d, w = values
    if d <= 0 or w <= 0:
        return "NONPOSITIVE_DESIGN_OR_WEIGHT"
    return "CONSISTENT" if math.isclose(axis, 100*n/d, rel_tol=1e-10, abs_tol=1e-10) else "ALGEBRA_MISMATCH"


def _original_comparison(row, original, final, rival):
    if not original or not rival:
        return "ORIGINAL_OR_COMPETITOR_UNAVAILABLE"
    if original == rival:
        return "ORIGINAL_EQUALS_REPORTED_COMPETITOR"
    endpoint = genotype(row.get("assessment_final_assignment"))
    if original == final == endpoint and any(row.get(a+"_assessment_status") == "AVAILABLE" for a in ("rna", "atac")):
        return "FINAL_COMPARISON_HAS_ORIGINAL_ENDPOINT"
    a = genotype(row.get("axis_candidate_a_assignment"))
    b = genotype(row.get("axis_candidate_b_assignment"))
    status = _first(row, "candidate_axis_status", "candidate_axis_scope_status")
    if {a, b} == {original, rival} and a != b and status == "AVAILABLE" and number(row.get("candidate_axis_position_raw")) is not None:
        return "LEGACY_COMPARISON_HAS_EXACT_REQUESTED_ENDPOINTS"
    return "REQUESTED_ORIGINAL_COMPARISON_NOT_DEMONSTRATED"


def _brier(library, config, root):
    rows, source, fields = _prepared(library, config)
    output, counts, bins = [], Counter(), Counter()
    models = [(a, model, f"{a}{'_ambient' if model == 'ambient' else ''}") for a in ("rna", "atac", "joint") for model in ("raw", "ambient")]
    for row in rows:
        original = genotype(_first(row, "original_assignment", "demux_original_assignment", "original_demux_assignment"))
        final, rival = genotype(row.get("final_assignment")), genotype(row.get("strongest_competitor"))
        endpoint = genotype(row.get("assessment_final_assignment"))
        endpoint_status = "MATCH" if endpoint and endpoint == final else "MISMATCH" if endpoint and final else "UNAVAILABLE"
        original_status = _original_comparison(row, original, final, rival)
        item = {"library": f"lib{library}", "barcode": row["barcode"], "original_assignment": original,
            "current_assignment": row.get("current_assignment", ""), "final_assignment": final,
            "strongest_competitor": rival, "fit_ranked_competitor": _field(row, "fit_ranked_competitor"),
            "assessment_final_assignment": endpoint, "final_endpoint_check": endpoint_status,
            "original_comparison_status": original_status, "assessment_status": _field(row, "assessment_status"),
            "assessment_reason": _field(row, "assessment_reason"), "candidate_scope_complete": _field(row, "candidate_scope_complete"),
            "candidate_ranking_contract": _field(row, "candidate_ranking_contract"),
            "assessment_expectation_model": _field(row, "assessment_expectation_model"),
            "identity_limitations": _field(row, "identity_limitations")}
        counts[("endpoint", endpoint_status)] += 1
        counts[("original_comparison", original_status)] += 1
        for assay, model, prefix in models:
            axis = number(row.get(prefix + "_candidate_axis"))
            if assay == "joint" and model == "raw":
                status = "NO_DEDICATED_JOINT_STATUS"  # Overall assessment_status is not an assay status.
            else:
                status = _field(row, prefix + "_assessment_status")
            item[prefix + "_status"] = status
            item[prefix + "_axis"] = axis
            item[prefix + "_algebra"] = _algebra(row, prefix, axis)
            counts[(prefix + "_status", status)] += 1
            counts[(prefix + "_algebra", item[prefix + "_algebra"])] += 1
            bins[(assay, model, _axis_bin(axis))] += 1
        output.append(item)
    cell_fields = list(output[0]) if output else ["library", "barcode"]
    products = [_write(root, "brier_cells.tsv.gz", cell_fields, output),
        _write(root, "coverage.tsv", ["library", "metric", "state", "n_cells", "denominator"],
            ({"library": f"lib{library}", "metric": k[0], "state": k[1], "n_cells": v, "denominator": len(rows)} for k,v in sorted(counts.items()))),
        _write(root, "axis_distributions.tsv", ["library", "assay", "model", "bin", "n_cells"],
            ({"library": f"lib{library}", "assay": k[0], "model": k[1], "bin": k[2], "n_cells": v} for k,v in sorted(bins.items())))]
    return _finish(root, {"stage": "brier", "unit": library, "status": "COMPLETE", "n_cells": len(rows), "source_path": source,
        "missing_source_fields": sorted(set(["assessment_final_assignment", "rna_assessment_status", "atac_assessment_status", "candidate_scope_complete", "candidate_ranking_contract", "strongest_competitor"])-set(fields)),
        "limitations": ["Coverage is relative to the supplied ledger, not an independent complete cell universe.",
            "Finite axes without assay statuses do not establish usable assessment coverage.",
            "Exact original-call comparisons are reported only when their endpoints are demonstrated; no scores were recomputed.",
            "Distribution bins mix distinct candidate pairs and describe recorded coordinates, not common-scale biological confidence."]}, products)


def _initial_atac_root(config):
    """Only use the saved demux callset for this analysis."""
    if config.get("initial_atac_root"):
        return Path(config["initial_atac_root"]).expanduser()
    if config.get("analysis_root"):
        return Path(config["analysis_root"]).expanduser() / "atac_refresh"
    for parent in Path(config["ledger"]).parents:
        if parent.name == "aggregate_library_analysis":
            return parent.parent / "atac_refresh"
    return None


def _initial_atac_path(config, library):
    root = _initial_atac_root(config)
    if root is None:
        return None
    if not root.is_absolute():
        raise ValueError("Initial ATAC root must be an absolute path")
    return root / f"lib{library}" / "demux" / f"lib{library}_atac_demuxed.assignments"


def _original_rna(row):
    value = clean(row.get("original_assignment"))
    if not rules.label(value):
        return "", "NO_INITIAL_CALL" if "original_assignment" in row else "FIELD_ABSENT"
    # A legacy ledger writer could substitute current_assignment if demux was absent.
    if not rules.label(row.get("demux_original_assignment")):
        return "", "DEMUX_ORIGINAL_MISSING"
    if "demux_original_assignment" in row and rules.label(value) != rules.label(row["demux_original_assignment"]):
        return "", "DEMUX_ORIGINAL_CONFLICT"
    return value, "PRESENT"


def _nn_measurements(library, config, ledger):
    """Keep all observed NN rows; do not substitute the thresholded probability."""
    targets = {capture_key(r["barcode"], library): r for r in ledger}
    by_stem = defaultdict(set)
    for key in targets:
        by_stem[key[0]].add(key)
    nnroot = config.get("nn_root")
    if not nnroot:
        return [{"row": row, "key": capture_key(row["barcode"],library), "score": row.get("nn_prob_tetraploid"),
                 "qc": row.get("nn_qc_pass"), "source": "PREPARED_LEDGER", "linkage": "MATCHED"} for row in ledger], "PREPARED_LEDGER", []
    path = Path(nnroot) / f"lib{library}.ploidy_calls_nn.tsv"
    if not path.is_file():
        return [], str(path), ["CONFIGURED_NN_FILE_MISSING"]
    headers = _header(path)
    if not {"barcode", "prob_tetraploid"}.issubset(headers):
        return [], str(path), ["NN_REQUIRED_COLUMNS_MISSING"]
    measured, seen = [], defaultdict(list)
    for row in _rows(path):
        if clean(row.get("library")) and libnum(row["library"]) != library:
            raise ValueError(f"Cross-library NN row: {path}")
        key = capture_key(row["barcode"], library)
        physical = clean(row.get("capture_barcode"))
        if physical and capture_key(physical,library) != key:
            raise ValueError(f"Incompatible NN capture_barcode: {path}/{row['barcode']}")
        legacy_bare = not physical and row["barcode"] == key[0]
        measured.append({"row": row, "key": key, "score": row.get("prob_tetraploid"), "qc": row.get("qc_pass"),
                         "source": str(path), "linkage": "MATCHED" if key in targets else "NO_LEDGER_ROW", "legacy_bare": legacy_bare})
        seen[key].append(measured[-1])
    for key, group in seen.items():
        ambiguous = (len(group)>1 and any(x["legacy_bare"] for x in group)) or (any(x["legacy_bare"] for x in group) and len(by_stem[key[0]])>1)
        if ambiguous:
            for item in group:
                item["linkage"] = "AMBIGUOUS_LEGACY_CAPTURE_KEY"
        elif len(group)>1:
            raise ValueError(f"Duplicate physical NN key: {path}/{key}")
    return measured, str(path), []


def _threshold(score, row):
    cutoff = number(row.get("release_nn_tetraploid_min"))
    if score is None or not 0 <= score <= 1:
        return cutoff, "SCORE_UNAVAILABLE_OR_INVALID"
    if cutoff is None or not 0.5 < cutoff <= 1:
        return cutoff, "RECORDED_CUTOFF_UNAVAILABLE_OR_INVALID"
    return cutoff, "AT_RECORDED_CUTOFF" if score == cutoff else "BELOW_RECORDED_CUTOFF" if score < cutoff else "ABOVE_RECORDED_CUTOFF"


DIAGNOSTIC_ERRORS = (csv.Error, EOFError, OSError, zlib.error, ValueError, KeyError, IndexError)


def _source_detail(error):
    """Preserve an actionable, single-line source diagnostic in the audit."""
    text = ' '.join(str(error).split())[:320]
    return f'{type(error).__name__} {text}' if isinstance(error, BaseException) else text


def optional_evidence(path, n, required, qualifiers, issues, allowed=None, audit=None):
    """Read optional evidence without arbitrary tie breaks, fallbacks or cross-library joins."""
    result = {}
    omitted = set()
    try:
        if not {'library', 'capture_barcode', *required, *qualifiers} <= set(_header(path)):
            raise ValueError('Missing optional columns')
        for obs in _rows(path):
            k = obs['capture_barcode']
            if allowed is not None and k not in allowed:
                continue
            if libnum(obs['library']) != n:
                raise ValueError('Cross-library diagnostic row')
            seq, gem = rules.barcode_key(k, n)
            if k != f'{seq}-{gem}':
                raise ValueError('Noncanonical diagnostic key')
            key = (k, *(obs[col] for col in qualifiers))
            if key in result or key in omitted:
                omitted.add(key)
                result.pop(key, None)
                continue
            result[key] = {col: obs.get(col, '') for col in required}
        if audit is not None:
            audit.update(read=True, duplicates=omitted)
        if omitted:
            issues.append(f'{path.name} omitted {len(omitted)} duplicate diagnostic keys')
    except DIAGNOSTIC_ERRORS as exc:
        if audit is not None and isinstance(exc, FileNotFoundError):
            audit['file_absent']=True
        issues.append(f'{path} unavailable ({_source_detail(exc)})')
        return {}
    return result


def _attach_annotations(cell_rows, ledger_rows, config, library):
    """Only attach observations keyed to the exact nuclear target. Never copy an old verdict."""
    from identity_initial_mt import lookup, corrected_observations
    notes = []
    targets={(cell['capture_barcode'],name) for cell in cell_rows for name in rules.requests(cell)[1]}
    corrected_targets = ({(r['capture_barcode'],r['candidate']) for r in cell_rows
                          if rules.is_single_agreement(r)} if config.get("corrected_mt_root") else set())
    mt=lookup(config,library,targets-corrected_targets) if targets-corrected_targets else {}
    if corrected_targets:
        mt.update(corrected_observations(config['corrected_mt_root'],library,corrected_targets))
    if mt.keys()!=targets:
        raise ValueError("MT reader changed exact target scope")
    # Retain the original display-only legacy annotation. It cannot satisfy
    # an evidence requirement, set a release flag or change adjudication.
    displayed = {}
    if config.get("initial_mt_root") and any(x["mt_status"]=="UNAVAILABLE" for x in mt.values()):
        path = Path(config["initial_mt_root"])/f"lib{library}"/"mt_checks.tsv.gz"
        if path.is_file():
            displayed=optional_evidence(path,library,("mt_status","mt_member","mt_outside","mt_reason","source"),
                                        ("target",),notes)
    for cell, record in zip(cell_rows, ledger_rows):
        target = cell["pair"] or cell["candidate"]
        key = (cell["capture_barcode"],target)
        obs = mt.get(key,{})
        if obs.get("mt_status")=="UNAVAILABLE" and displayed.get(key,{}).get('source')=='SAVED':
            obs = dict(displayed[key],source='LEGACY_DISPLAY_ONLY')
        annotation = rules.annotate_mt(target, obs)
        if obs.get("source") == "VALIDATED_CORRECTED_MT":
            annotation['mt_ambient_correction'] = 'VALIDATED_INPUT'
        fraction = number(record.get("ambient_production_c"))
        annotation.update(rna_ambient_fraction=fraction if fraction is not None and 0 <= fraction <= 1 else "",
                          rna_ambient_status=_field(record, "ambient_evaluation_status"),
                          rna_ambient_arm=clean(record.get("ambient_production_arm")),
                          rna_ambient_assignment=clean(record.get("production_assignment")))
        if set(annotation).intersection(cell):
            raise ValueError("Annotation collides with primary data")
        cell.update(annotation)
    return notes, mt


def _reconciliation(library, config, root):
    rows, source, fields = _prepared(library, config)
    targets = {capture_key(r["barcode"],library):r for r in rows}
    measurements, nn_source, nn_issues = _nn_measurements(library,config,rows)
    matched = {m["key"]:m for m in measurements if m["linkage"]=="MATCHED"}
    atac_path = _initial_atac_path(config, library)
    if atac_path is None:
        atac_status, atac = "ROOT_UNAVAILABLE", {}
    elif not atac_path.is_file():
        atac_status, atac = "FILE_MISSING", {}
    else:
        atac = rules.initial_atac(_initial_atac_root(config), library)
        atac_status = "PRESENT" if atac else "NO_RECORDS"
    cell_rows, nn_rows, counts, bins = [], [], Counter(), Counter()
    routes, rna_states, atac_states = Counter(), Counter(), Counter()
    for row in rows:
        key = capture_key(row["barcode"],library)
        measurement = matched.get(key)
        score = number(measurement["score"]) if measurement else None
        qc = clean(measurement["qc"]) if measurement else ""
        cutoff, band = _threshold(score,row)
        rna, rna_state = _original_rna(row)
        dna = clean(atac.get(key))
        dna_state = (atac_status if atac_status != "PRESENT" else "BARCODE_ABSENT"
                     if key not in atac else "NO_INITIAL_CALL" if not rules.label(dna) else "PRESENT")
        rna_states[rna_state] += 1
        atac_states[dna_state] += 1
        route = rules.route(rna, dna, clean(row.get("capture_expected_genotypes")),
                            score, None, clean(row.get("capture_ploidy_context")), library)
        branch = route["branch"]
        if branch not in rules.BRANCHES:
            raise ValueError(f"Undeclared initial branch {branch!r}")
        routes[(branch, route["role"], route["nn_band"], route["ploidy_route"])] += 1
        item = {"library":f"lib{library}", "barcode":row["barcode"],
            "capture_barcode":f"{key[0]}-{key[1]}", "initial_rna":rna, "initial_atac":dna,
            "initial_rna_status":rna_state, "initial_atac_status":dna_state, **route,
            "challenge_rna_best_identity":_field(row,"rna_best_identity"),
            "challenge_atac_best_identity":_field(row,"atac_best_identity"),
            "challenge_rna_evidence_state":_field(row,"rna_identity_evidence_state"),
            "challenge_atac_evidence_state":_field(row,"atac_identity_evidence_state"),
            "challenge_assay_candidate_ambiguity":_field(row,"assay_candidate_ambiguity"),
            "nn_raw_score":score, "nn_qc_pass":qc,
            "recorded_cutoff":cutoff, "cutoff_relation":band,
            "capture_ploidy_context":_field(row,"capture_ploidy_context"),"capture_expected_genotypes":_field(row,"capture_expected_genotypes"),
            "published_mitochondrial_evidence_status":_field(row,"mitochondrial_evidence_status"),
            "published_mitochondrial_resolution_status":_field(row,"mitochondrial_resolution_status"),
            "published_assignment_status":_field(row,"assignment_status")}
        cell_rows.append(item)
        counts[(branch,band,item["capture_ploidy_context"])] += 1
    for measurement in measurements:
        score = number(measurement["score"])
        state = "AVAILABLE" if score is not None and 0<=score<=1 else "MISSING_OR_INVALID"
        base = targets.get(measurement["key"],{}) if measurement["linkage"]=="MATCHED" else {}
        cutoff, relation = _threshold(score,base)
        qc = clean(measurement["qc"]) or "MISSING"
        value_bin = "MISSING_OR_INVALID" if state!="AVAILABLE" else "1.0" if score==1 else f"[{int(score*20)/20:.2f},{(int(score*20)+1)/20:.2f})"
        bins[(qc,value_bin)] += 1
        nn_rows.append({"library":f"lib{library}","barcode":measurement["row"]["barcode"],"raw_score":score,"score_status":state,
            "qc_pass":qc,"capture_linkage":measurement["linkage"],"recorded_cutoff":cutoff,"cutoff_relation":relation,
            "capture_ploidy_context":_field(base,"capture_ploidy_context"),"source":measurement["source"]})
    nuclear = _write(root, "rule_assignments.tsv.gz", list(rules.EXPORT_FIELDS),
                     (rules.export_call(row) for row in cell_rows))
    diagnostic_issues, local_mt = _attach_annotations(cell_rows, rows, config, library)
    saved = Path(config['initial_parent_root']) / f'lib{library}' if config.get('initial_parent_root') else None
    edges, tables, evidence_products = comparison_review(saved, library, root, cell_rows, diagnostic_issues, config)
    parent_stats = tables['recovery']
    extra, inputs = _other_evidence(root,cell_rows,local_mt,edges,library)
    evidence_products.extend(extra)
    for r in cell_rows:
        if r['ploidy_route'] in rules.PARENT_ROUTES:
            pair = r['pair']
            scoped = {(a,d):edges[r['capture_barcode'],pair,a,d] for a in rules.ASSAYS for d in pair.split('+')}
            r.update(rules.parent_summary(pair, scoped))
        else:
            r.update(dict.fromkeys(REVIEW_FIELDS, 'NA'))
    published = {(cell['capture_barcode'],):row for cell,row in zip(cell_rows,rows)}
    final = write_adjudication(root,library,cell_rows,local_mt,{},published,True)
    # Keep decision counts separate from input completeness. No published file
    # is selected as a destination or replaced here.
    reasons = Counter()
    final_count = 0
    for row in _rows(root / FINAL_PRODUCTS[2]):
        reasons[row["ploidy_route"],row["rule_status"],row["rule_ploidy"],row["decision_reason"]] += 1
        final_count += int(_is_final(row))
    products = [nuclear, *evidence_products, *final,
        _write(root,'decision_counts.tsv',['ploidy_route','status','ploidy','reason','cells'],
            (dict(ploidy_route=k[0],status=k[1],ploidy=k[2],reason=k[3],cells=v) for k,v in sorted(reasons.items()))),
        _write(root,'disagreement_targets.tsv.gz',list(rules.DIRECT_FIELDS),rules.disagreement_targets(cell_rows)), _write(root,"branch_cells.tsv.gz",list(cell_rows[0]) if cell_rows else ["library","barcode"],cell_rows),
        _write(root,"parent_targets.tsv.gz", list(rules.TARGET_FIELDS), rules.parent_targets(cell_rows)),
        _write(root,"initial_routes.tsv",["library","branch","role","nn_band","ploidy_route","n_cells"],
            ({"library":f"lib{library}", "branch":k[0], "role":k[1], "nn_band":k[2], "ploidy_route":k[3],
              "n_cells":v} for k,v in sorted(routes.items()))),
        _write(root,"branch_totals.tsv",["library","branch","n_cells","denominator","interpretation"],
            ({"library":f"lib{library}","branch":branch,"n_cells":sum(v for k,v in counts.items() if k[0]==branch),
              "denominator":len(rows),"interpretation":"INITIAL_DEMUX_ONLY_MISSINGNESS_SEPARATE"} for branch in BRANCHES)),
        _write(root,"branch_counts.tsv",["library","branch","cutoff_relation","capture_ploidy_context","n_cells"],
            ({"library":f"lib{library}","branch":k[0],"cutoff_relation":k[1],"capture_ploidy_context":k[2],"n_cells":v} for k,v in sorted(counts.items()))),
        _write(root,"nn_scores.tsv.gz",["library","barcode","raw_score","score_status","qc_pass","capture_linkage","recorded_cutoff","cutoff_relation","capture_ploidy_context","source"],nn_rows),
        _write(root,"nn_distributions.tsv",["library","qc_pass","bin","n_observations"],
            ({"library":f"lib{library}","qc_pass":k[0],"bin":k[1],"n_observations":v} for k,v in sorted(bins.items())))]
    numbered=Counter(rules.rule_number(row) for row in cell_rows)
    ready = bool(not parent_stats['remaining_contrasts'] and not inputs['input_gaps']
                 and atac_states["PRESENT"] and rna_states["PRESENT"] and not nn_issues
                 and matched and {"capture_expected_genotypes","capture_ploidy_context"}<=set(fields))
    return _finish(root,{"stage":"reconciliation","unit":library,"n_cells":len(rows),"source_path":source,
        "workflow":"INITIAL_NO_SWAP","rule_version":RULE_VERSION,"evidence_ready":ready,
        "release_ready":ready and len(rows) == final_count and bool(rows),
        "n_final_calls":final_count, "n_unresolved_calls":len(rows) - final_count,
        "rule_counts":{rule: numbered[rule] for rule in rules.RULE_NUMBERS},
        "parent_recovery":parent_stats, "input_coverage":inputs,
        "parent_evidence":"INCOMPLETE" if parent_stats["remaining_contrasts"] else "ACCOUNTED_FOR",
        "measurement_mode":"TARGETED_ONLY" if config.get('measure_required') else "SAVED_ONLY",
        "status":"COMPLETE" if ready else "PARTIAL",
        "decision_file":FINAL_PRODUCTS[2], "diagnostic_issues":diagnostic_issues, "nomination_source":"INITIAL_RNA_AND_ATAC_DEMUX", "initial_rna_status":dict(rna_states),
        "initial_atac_status":dict(atac_states), "initial_atac_file_status":atac_status,
        "initial_atac_path":str(atac_path) if atac_path else None,
        "n_atac_rows":len(atac), "n_atac_only":len(atac.keys()-targets.keys()),
        "n_ledger_without_atac_record":len(targets.keys()-atac.keys()),
        "nn_source":nn_source,"nn_input_issues":nn_issues,"n_nn_observations":len(measurements),"n_ledger_cells_with_linked_nn":len(matched),
        "library_designation":"RECORDED_CONTEXT_NOT_INDEPENDENTLY_VERIFIED","initial_diploid_library_candidate":library in {7,8},
        "missing_source_fields":sorted({"original_assignment","capture_expected_genotypes","capture_ploidy_context","release_nn_tetraploid_min"}-set(fields)),
        "limitations":["Initial routes are a read-only inventory. No identity, occupancy or ploidy change is applied.",
            "Later assay leaders and evidence states are recorded only for challenges. They cannot replace missing initial calls.",
            "The stored cutoff relation is descriptive. NN bands and ploidy routes use the shared initial rules.",
            "RNA cell selection flags are metadata only. Every valid raw NN score enters its numerical band."]},products)


def _configured_prefix(config,library):
    prefixes=config.get("rna_ambient_prefixes") or {}
    return prefixes.get(str(library)) or prefixes.get(f"lib{library}") or prefixes.get(library)


def _rate_rows(path,library,assay):
    records={}
    if assay=="rna":
        with _open(path) as handle:
            for line,raw in enumerate(csv.reader(handle,delimiter="\t"),1):
                if not raw or raw[0].startswith("#"):
                    continue
                if len(raw)!=3:
                    raise ValueError(f"RNA headerless rate requires 3 columns: {path}:{line}")
                key=capture_key(raw[0],library)
                if key in records:
                    raise ValueError(f"Duplicate RNA rate key: {path}:{line}")
                records[key]={"rate":raw[1],"status":"RATE_TABLE_VALUE","identity":"","denominator":"RNA_SELECTED_CONTAMINATION_FRACTION"}
    else:
        headers=_header(path)
        if not {"barcode","ambient_fraction"}.issubset(headers):
            raise ValueError(f"ATAC rate columns missing: {path}")
        for row in _rows(path):
            key=capture_key(row["barcode"],library)
            if key in records:
                raise ValueError(f"Duplicate ATAC rate key: {path}")
            records[key]={"rate":row.get("ambient_fraction"),"status":_field(row,"status"),"identity":row.get("current_identity"),"denominator":_field(row,"denominator")}
    return records


def _inventory(path,role):
    if path is None:
        return {"role":role,"path":"","status":"UNCONFIGURED","n_rows":None,"columns":""}
    path=Path(path)
    if not path.is_file():
        return {"role":role,"path":str(path),"status":"FILE_MISSING","n_rows":None,"columns":""}
    fields=_header(path)
    count=sum(1 for _ in _rows(path))
    return {"role":role,"path":str(path),"status":"PRESENT","n_rows":count,"columns":"|".join(fields)}


def _doublets(library,config,root):
    rows,source,fields=_prepared(library,config)
    prefix=_configured_prefix(config,library)
    rna_path=Path(str(prefix)+".contam_rate") if prefix else None
    atac_root=config.get("atac_ambient_root")
    atac_path=Path(atac_root)/f"lib{library}"/"ambient_rates.tsv.gz" if atac_root else None
    rates={}
    input_states={}
    for assay,path in (("rna",rna_path),("atac",atac_path)):
        if path is not None and path.is_file():
            rates[assay]=_rate_rows(path,library,assay)
            input_states[assay]="CONFIGURED_RATE_TABLE"
        else:
            rates[assay]={}
            input_states[assay]="CONFIGURED_FILE_MISSING" if path else "UNCONFIGURED"
    profile=_inventory(str(prefix)+".cell_source_profile.tsv" if prefix else None,"RNA_MODEL_SOURCE_PROFILE_NOT_OBSERVED_ATTRIBUTION")
    state=_inventory(str(prefix)+".ambient_selected_state.tsv" if prefix else None,"RNA_SELECTED_AMBIENT_STATE")
    output,counts=[],Counter()
    keys={capture_key(row["barcode"],library) for row in rows}
    for row in rows:
        key=capture_key(row["barcode"],library)
        item={"library":f"lib{library}","barcode":row["barcode"],"final_assignment":row.get("final_assignment",""),
            "reconciled_droplet_state":_field(row,"reconciled_droplet_state"),"explicit_multiplet_evidence":_field(row,"explicit_multiplet_evidence"),
            "current_occupancy_status":_field(row,"current_occupancy_status"),"final_occupancy_status":_field(row,"final_occupancy_status"),
            "capture_ploidy_context":_field(row,"capture_ploidy_context"),"capture_expected_genotypes":_field(row,"capture_expected_genotypes")}
        roster=clean(row.get("capture_expected_genotypes"))
        donors=set(d for g in roster.split("|") for d in components(g)) if roster else None
        item["roster_distinct_donors"]=len(donors) if donors is not None else None
        item["possible_distinct_donor_pairs"]=len(donors)*(len(donors)-1)//2 if donors is not None else None
        for assay in ("rna","atac"):
            record=rates[assay].get(key)
            origin=input_states[assay]
            if record is None and assay=="rna" and not prefix and "ambient_production_c" in row:
                record={"rate":row.get("ambient_production_c"),"status":_field(row,"ambient_evaluation_status"),"identity":"",
                        "denominator":"LEDGER_RNA_PRODUCTION_ESTIMATE"}
                origin="PREPARED_LEDGER_AMBIENT_PRODUCTION_C"
            rate=number(record.get("rate")) if record else None
            available=rate is not None and 0<=rate<=1
            numeric_state="FINITE_IN_RANGE" if available else "MISSING_OR_NONFINITE" if rate is None else "OUT_OF_RANGE"
            identity=genotype(record.get("identity")) if record else ""
            item.update({assay+"_ambient_rate":rate,assay+"_numeric_status":numeric_state,
                assay+"_fit_status":record.get("status") if record else "NO_MATCHED_RATE",assay+"_source":origin,
                assay+"_estimand":record.get("denominator") if record else "UNAVAILABLE",
                assay+"_fitted_identity":identity,assay+"_identity_matches_final":str(identity==genotype(row.get("final_assignment"))).upper() if identity else "UNAVAILABLE",
                assay+"_above_0_5":"TRUE" if available and rate>0.5 else "FALSE" if available else "UNAVAILABLE"})
            counts[(assay,numeric_state,item[assay+"_fit_status"],item[assay+"_above_0_5"])] += 1
        output.append(item)
    products=[_write(root,"doublet_ambient_inventory.tsv.gz",list(output[0]) if output else ["library","barcode"],output),
        _write(root,"ambient_summary.tsv",["library","assay","numeric_status","fit_status","above_0_5","n_cells"],
            ({"library":f"lib{library}","assay":k[0],"numeric_status":k[1],"fit_status":k[2],"above_0_5":k[3],"n_cells":v} for k,v in sorted(counts.items()))),
        _write(root,"source_inventory.tsv",["role","path","status","n_rows","columns"],[profile,state])]
    return _finish(root,{"stage":"doublets","unit":library,"status":"COMPLETE","n_cells":len(rows),"source_path":source,
        "ambient_inputs":{a:{"status":input_states[a],"path":str(p) if p else None,"source_rows":len(rates[a]),"unmatched_source_rows":len(set(rates[a])-keys)} for a,p in (("rna",rna_path),("atac",atac_path))},
        "high_ambient_threshold":{"operator":">","value":0.5,"purpose":"DESCRIPTIVE_SCREEN_NOT_DOUBLET_CLASSIFICATION"},
        "observed_per_cell_donor_source_attribution":"NOT_ESTABLISHED_BY_AVAILABLE_MODEL_PROFILE",
        "missing_source_fields":sorted({"capture_expected_genotypes","explicit_multiplet_evidence","reconciled_droplet_state"}-set(fields)),
        "limitations":["RNA cell_source_profile contains model weights after source exclusion, not observed per-cell donor responsibilities.","High ambient fractions and existing occupancy flags do not establish true doublets.","RNA and ATAC estimands and fit states are retained separately; a finite fraction is not by itself an adequate fit.","No donor-contribution measurement, new detection roster, or source-concentration test was performed."]},products)


def _file_selection(path):
    """Record the input identity used by normal guarded reuse, without hashing."""
    if path is None:
        return None
    path=Path(path).resolve()
    result={"path":str(path),"exists":path.is_file()}
    if result["exists"]:
        info=path.stat()
        result.update(size_bytes=info.st_size,mtime_ns=info.st_mtime_ns)
        for field,attribute in (("ctime_ns","st_ctime_ns"),("inode","st_ino"),("device","st_dev")):
            value=getattr(info,attribute,None)
            if value is not None:
                result[field]=value
    return result


def _selection(stage,unit,config):
    if config.get('run_mode')=='replay_only':
        # No file version, timestamp, receipt or digest gates in saved replay.
        selection={'ledger':config['ledger'],'mode':'replay_only','stage':stage}
        if stage=='reconciliation':
            selection['nomination_contract']=NOMINATION_CONTRACT
        return selection
    result={"ledger":_file_selection(config["ledger"])}
    if stage=="prepare":
        return result
    library=libnum(unit)
    result["prepared_cells"]=_file_selection(Path(config["prepare_dir"])/f"libraries/lib{library}.cells.tsv.gz")
    if stage=="reconciliation":
        result["nomination_contract"]=NOMINATION_CONTRACT
        # The initial assignments are immutable. MT and parent evidence can affect provisional decisions.
        result["annotation_roots"] = [str(config.get(k) or "") for k in ("initial_mt_root", "initial_parent_root", "identity_root", "prior_parent_recovery", "parent_store", "mt_root", "measure_required", "corrected_mt_root")]
        result["decision_sources"] = [_file_selection(Path(config[k])/f"lib{library}"/filename)
                                      for k,filename in (("initial_parent_root","parent_comparisons.tsv.gz"),
                                                         ("initial_mt_root","mt_checks.tsv.gz")) if config.get(k)]
        result["initial_atac"]=_file_selection(_initial_atac_path(config, library))
        result["nn"]=_file_selection(Path(config["nn_root"])/f"lib{library}.ploidy_calls_nn.tsv") if config.get("nn_root") else "LEDGER_NN"
    if stage=="doublets":
        prefix=_configured_prefix(config,library)
        result["rna_ambient"]={suffix:_file_selection(str(prefix)+suffix) for suffix in (".contam_rate",".ambient_selected_state.tsv",".cell_source_profile.tsv")} if prefix else "LEDGER_OR_UNAVAILABLE"
        result["atac_ambient"]=_file_selection(Path(config["atac_ambient_root"])/f"lib{library}"/"ambient_rates.tsv.gz") if config.get("atac_ambient_root") else "UNCONFIGURED"
    return result


def replay_files(stage,unit,config,output_dir):
    """Return primary paths for an explicit existence-only replay.

    This is a pure path enumeration: it does not validate, inspect summaries,
    check schemas/statuses, read source metadata, or test existence itself.
    The runner owns the requested replay existence checks. Normal validate()
    remains guarded by recorded source metadata; a touched/replaced source is
    not normal reuse even if these primary output paths are still present.
    """
    root=Path(output_dir)
    if stage=="prepare":
        if int(unit)!=0:
            raise ValueError("prepare requires cohort unit 0")
        return [root/f"libraries/lib{library}.cells.tsv.gz"
                for library in sorted({libnum(value) for value in config["libraries"]})]
    if stage not in PRIMARY_PRODUCTS:
        raise ValueError(f"Unknown stage: {stage}")
    libnum(unit)
    return [root/name for name in _products(stage, config)]


def _products(stage,config):
    if stage=="reconciliation":
        return PRIMARY_PRODUCTS[stage] + FINAL_PRODUCTS + (
            "parent_results.tsv.gz","disagreement_results.tsv.gz","parent_plan.tsv.gz",
            "input_issues.tsv.gz","review_flags.tsv.gz","decision_counts.tsv")
    return PRIMARY_PRODUCTS[stage]


def run(stage,unit,config,output_dir):
    if stage not in STAGES:
        raise ValueError(f"Unknown stage: {stage}")
    root=Path(output_dir)
    root.mkdir(parents=True,exist_ok=True)
    csv.field_size_limit(max(csv.field_size_limit(),256*1024*1024))
    selected=_selection(stage,unit,config)
    if stage=="prepare":
        if int(unit)!=0:
            raise ValueError("prepare requires cohort unit 0")
        result=_prepare(config,root)
    else:
        library=libnum(unit)
        if library not in {libnum(x) for x in config["libraries"]}:
            raise ValueError("Library outside requested scope")
        result={"brier":_brier,"reconciliation":_reconciliation,"doublets":_doublets}[stage](library,config,root)
    if _selection(stage,unit,config)!=selected:
        raise ValueError("Selected input changed during the inventory")
    result["input_selection"]=selected
    (root/"summary.json").write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    return result


def reroute(record, library):
    """Rebuild the decision exclusively from the recorded primary inputs."""
    if libnum(record["library"]) != library:
        raise ValueError("Cross-library nuclear record")
    key = capture_key(record["capture_barcode"], library)
    if key != capture_key(record["barcode"], library):
        raise ValueError("Nuclear capture identity mismatch")
    fresh = rules.route(record["initial_rna"], record["initial_atac"],
                        clean(record["capture_expected_genotypes"]), record["nn_raw_score"],
                        None, clean(record["capture_ploidy_context"]), library)
    return dict(fresh, library=f"lib{library}", nn_raw_score=record["nn_raw_score"],
                nn_qc_pass=record.get("nn_qc_pass",""),capture_ploidy_context=clean(record["capture_ploidy_context"]),
                capture_expected_genotypes=clean(record["capture_expected_genotypes"]),
                capture_barcode=f"{key[0]}-{key[1]}",
                initial_rna=record["initial_rna"], initial_atac=record["initial_atac"])


def verify_calls(inventory, output, library):
    """Verify both sides through the final file, including every physical key."""
    from itertools import zip_longest
    seen = set()
    for raw, written in zip_longest(_rows(inventory), _rows(output)):
        if raw is None or written is None:
            raise ValueError("Nuclear row count mismatch")
        fresh = reroute(raw, library)
        key = fresh["capture_barcode"]
        if key in seen or rules.export_call(fresh) != written:
            raise ValueError("Duplicate or altered nuclear assignment")
        if any(raw[k] != fresh[k] for k in rules.CALL_FIELDS if k in raw):
            raise ValueError("Inventory nuclear label differs from rule")
        seen.add(key)
    return len(seen)


def _is_final(row):
    return (row['rule_status']=='ASSIGNED' and bool(rules.label(row['rule_assignment']))
            and row['rule_ploidy'] in {'DIPLOID','TETRAPLOID'}
            and row['mt_check'] not in {'UNAVAILABLE','INCONSISTENT','NO_TARGET'})


def validate(stage,unit,config,output_dir,full=False):
    """Normal guarded reuse: changed input metadata invalidates previous work.

    Size, mtime, ctime, and inode/device where available must match the recorded
    input selection. Even a touch invalidates normal reuse. Explicit replay
    bypasses this hook and uses replay_files(); full=True streams products too.
    """
    try:
        root=Path(output_dir)
        summary=json.loads((root/"summary.json").read_text())
        if summary.get("schema")!=SCHEMA or summary.get("stage")!=stage or summary.get("unit")!=int(unit):
            return False,"Summary stage/schema/unit mismatch"
        if summary.get("status") not in {"COMPLETE","PARTIAL"}:
            return False,"Summary is not complete or explicitly partial"
        if summary.get("input_selection")!=_selection(stage,unit,config):
            return False,"Selected input paths or file metadata changed; normal reuse is unavailable"
        if stage=="prepare":
            requested={libnum(x) for x in config["libraries"]}
            processed=set(summary.get("selected_libraries",[]))
            valid=set(summary.get("valid_libraries",[]))
            rejected={int(x) for x in summary.get("rejected_libraries",{})}
            if not requested<=processed or valid & rejected or valid|rejected!=processed:
                return False,"Prepared scope/accounting mismatch"
            if Path(config["ledger"]).resolve()!=Path(summary["source_path"]):
                return False,"Prepared source path differs"
            expected={f"libraries/lib{n}.cells.tsv.gz" for n in valid}
        else:
            expected=set(_products(stage,config))
        products=summary.get("products",[])
        if {p["path"] for p in products}!=expected or len(products)!=len(expected):
            return False,"Missing/duplicate primary product descriptions"
        if stage!="prepare":
            primary={"brier":"brier_cells.tsv.gz","reconciliation":"branch_cells.tsv.gz","doublets":"doublet_ambient_inventory.tsv.gz"}[stage]
            if next(p["rows"] for p in products if p["path"]==primary)!=summary.get("n_cells"):
                return False,"Primary cell count differs from summary"
            if stage=="reconciliation":
                counts=summary["parent_recovery"]
                inputs=summary["input_coverage"]
                if summary.get("rule_version") != RULE_VERSION or rules.RULE_VERSION != RULE_VERSION:
                    return False,"Inconsistent rule versions"
                if (summary["evidence_ready"] != (summary["status"]=="COMPLETE")
                        or summary["n_final_calls"] + summary["n_unresolved_calls"] != summary["n_cells"]
                        or not 0 <= summary["n_final_calls"] <= summary["n_cells"]
                        or summary["release_ready"] != bool(summary["evidence_ready"] and
                            summary["n_cells"] and summary["n_final_calls"] == summary["n_cells"])):
                    return False,"Release counts differ from evidence readiness or ledger size"
                numbered=summary["rule_counts"]
                if set(numbered)!=set(rules.RULE_NUMBERS) or sum(numbered.values())!=summary["n_cells"]:
                    return False,"Numbered routes do not cover the library"
                if numbered['2']+numbered['3']!=counts["required_cells"]:
                    return False,"Parent inventory differs from the two required decision groups"
                if inputs.get("NN",0)+inputs.get("numeric_nn_scores",0)!=summary["n_cells"]:
                    return False,"NN coverage differs from the library size"
                if summary["status"]=="COMPLETE" and (counts["remaining_contrasts"] or inputs["input_gaps"]):
                    return False,"Unresolved inputs marked complete"
                if counts["required_cells"]*4!=counts["required_contrasts"]:
                    return False,"Parent coverage count mismatch"
                if not config.get("measure_required") and counts.get("AUTHORIZED_RECOVERY"):
                    return False,"Unexpected native work during read-only replay"
                calls=next(p for p in products if p["path"]=="rule_assignments.tsv.gz")
                if calls["rows"] != summary["n_cells"] or calls["fields"] != list(rules.EXPORT_FIELDS):
                    return False,"Wrong nuclear assignment contract"
                if full:
                    verify_calls(root/"branch_cells.tsv.gz", root/"rule_assignments.tsv.gz", libnum(unit))
                    if sum(int(x['cells']) for x in _rows(root/'decision_counts.tsv'))!=calls['rows']:
                        return False,"Decision counts do not cover the cohort"
                    planned=Counter(x['action'] for x in _rows(root/'parent_plan.tsv.gz'))
                    for origin in ('AUTHORIZED_RECOVERY','SAVED_SUPPLEMENT','PRIOR_RECOVERY'):
                        if planned[origin]!=counts.get(origin,0):
                            return False,"Inconsistent supplement coverage"
                    if sum(planned[k] for k in ('BLOCKED_SOURCE','NEEDS_COMPARISON','COMPLETE_PARTIAL','PARTIAL_NATIVE_RECORD'))!=counts["remaining_contrasts"]:
                        return False,"Inconsistent recovery plan"
                    if verify_adjudication(root,libnum(unit),True)!=calls['rows']:
                        return False,"Decision row count mismatch"
                    if sum(_is_final(x) for x in _rows(root/FINAL_PRODUCTS[2]))!=summary['n_final_calls']:
                        return False,"Final assignment count differs from decision rows"
                    verify_targets(_rows(root/'branch_cells.tsv.gz'),root/'parent_targets.tsv.gz')
                    from itertools import zip_longest
                    if any(a!=b for a,b in zip_longest(rules.disagreement_targets(_rows(root/'branch_cells.tsv.gz')),
                                                     _rows(root/'disagreement_targets.tsv.gz'))):
                        return False,"Missing, extra or changed disagreement target"
            if stage=="reconciliation" and next(p["rows"] for p in products if p["path"]=="nn_scores.tsv.gz")!=summary.get("n_nn_observations"):
                return False,"NN observation count differs from summary"
        for product in products:
            relative=Path(product["path"])
            if relative.is_absolute() or ".." in relative.parts:
                return False,"Invalid primary product path"
            path=root/relative
            if path.stat().st_size!=product.get("size_bytes"):
                return False,"Primary product size differs from completed output"
            if _header(path)!=product["fields"] or not isinstance(product["rows"],int) or product["rows"]<0:
                return False,"Primary header/row-count description mismatch"
            if stage=="prepare":
                n=int(relative.name.split(".")[0].removeprefix("lib"))
                if product["rows"]!=summary["published_rows_by_library"].get(str(n)):
                    return False,"Prepared library count mismatch"
            if full:
                count=0
                seen=set()
                for row in _rows(path):
                    count+=1
                    if stage=="prepare":
                        key=capture_key(row["barcode"],n)
                        if libnum(row["library"])!=n or key in seen:
                            return False,"Prepared full key validation failed"
                        seen.add(key)
                if count!=product["rows"]:
                    return False,"Primary full row count mismatch"
        return True,"Primary outputs validated"+(" including full row counts" if full else " (headers and summary)")
    except (OSError,ValueError,KeyError,TypeError,csv.Error,EOFError) as exc:
        return False,str(exc)


MODELS = ('raw', 'adjusted')
GRADES = {'PAIR', 'PARENT', 'WEAK_PAIR', 'WEAK_PARENT', 'TIE', 'UNINFORMATIVE', 'NO_AXIS'}
RESULT_FIELDS = ('model','r14_source','r14_grade','grade','status','lookup','source_issue',
                 'measurement_authorized')
REVIEW_FIELDS = ('edge_state', 'measured_models', 'missing_models', 'uninformative_models',
                 'blocked_models', 'adjusted_opposition', 'raw_opposition', 'both_assays_parent',
                 'pair_over', 'parental_votes','edge_issues')


def _effective_edge(original, result, prior_issue=''):
    """Keep old grades visible, but never use conflicted votes or infer missingness from failure."""
    before = {m:original.get(m,'') for m in MODELS}
    issue = prior_issue or original.get('source_issue','')
    if not issue and original and any(g not in GRADES for g in before.values()):
        issue = 'INVALID_OR_BLOCKED_R14'
    attempt = not issue and (not original or 'NO_AXIS' in before.values())
    if attempt:
        issue = result.get('source_issue','') if result else 'LOOKUP_UNAVAILABLE'
        if not issue and (not result.get('lookup') or result['lookup']=='UNAVAILABLE'
                          or any(result.get(m) not in GRADES or
                                 (before[m] not in ('','NO_AXIS') and before[m]!=result[m]) for m in MODELS)):
            issue = 'SAVED_GRADE_CONFLICT'
    verified = []
    edge = dict(source_issue=issue, lookup=result.get('lookup',''), status={},
                r14_source=original.get('source','NO_ROW'), before=before)
    for m, old in before.items():
        # If a reread failed, a previously good model is still a recorded result.
        # Conflicts, duplicate keys and ambiguous sources cannot contribute a vote.
        preserve = (attempt and old in GRADES-{'NO_AXIS'} and issue in
                    {'R09_LOOKUP_INCONCLUSIVE','LOOKUP_UNAVAILABLE','INCOMPLETE_R09_SCAN','SOURCE_UNAVAILABLE'})
        if issue and not preserve:
            grade, state = 'BLOCKED','SOURCE_REVIEW'
        else:
            grade = result[m] if old in ('','NO_AXIS') else old
            if grade=='NO_AXIS':
                state = 'ABSENT_FROM_SCANNED_SOURCES'
            elif grade=='UNINFORMATIVE':
                state = 'ATTEMPTED_UNINFORMATIVE'
            elif old in ('','NO_AXIS'):
                state = 'RECOVERED_FROM_SAVED'
            else:
                state = 'MEASURED_R14'
            verified.append(m)
        edge[m] = grade
        edge['status'][m] = state
    edge['verified_models']=tuple(verified)
    return edge


def _result(target, edge, model):
    return dict(target, model=model, r14_source=edge['r14_source'], r14_grade=edge['before'][model],
                grade=edge[model], status=edge['status'][model], lookup=edge['lookup'],
                source_issue=edge['source_issue'], measurement_authorized='YES' if edge['lookup']=='AUTHORIZED_RECOVERY' else 'NO')


def _supplement(config, n, out, targets, edges):
    """Read all saved evidence first. Recover verified gaps and reconcile repeated models."""
    from identity_parent_measurements import reuse, recover
    from identity_parent_import import lookup as imported
    required = {k for k,t in targets.items() if t['ploidy_route'] in rules.REQUIRED}
    missing, partial, blocked = set(), set(), set()
    for k in required:
        e = edges[k]
        if e['source_issue'] or 'BLOCKED' in (e['raw'],e['adjusted']):
            blocked.add(k)
        elif e['raw']==e['adjusted']=='NO_AXIS':
            if not e['lookup'].startswith('MISSING_SAVED_COMPARISON'):
                raise ValueError('Unconfirmed comparison absence: '+str(k))
            missing.add(k)
        elif 'NO_AXIS' in (e['raw'],e['adjusted']):
            partial.add(k)
    root = Path(config.get('parent_store') or Path(config.get('output_root',out))/'parent_evidence')/f'lib{n}'
    allowed = config.get('measure_required') is True
    if allowed and (not os.environ.get('SLURM_JOB_ID') or config.get('run_mode')=='replay_only'):
        raise RuntimeError('Parent measurements require an authorized recovery worker')
    records = {}
    counts = Counter(required_contrasts=len(required), absent_before_supplements=len(missing),
                     blocked_contrasts=len(blocked), partial_contrasts=len(partial))
    def accept(batch, origin, scope):
        if not batch.keys() <= scope:
            raise ValueError('Supplement exceeds scope')
        for k, values in batch.items():
            if len(values)!=2 or not set(values) <= rules.MEASURED|{'UNINFORMATIVE'}:
                raise ValueError('Invalid parent supplement for '+str(k))
            if k in records:
                if records[k][0]!=tuple(values):
                    raise ValueError('Inconsistent parent supplements for '+str(k))
                continue
            for m,v in zip(MODELS,values):
                if edges[k][m] not in ('NO_AXIS',v):
                    raise ValueError('Supplement disagrees with a recorded model: '+str(k))
            records[k]=(tuple(values),origin)
            counts[origin]+=1
            edges[k]=_effective_edge({},dict(zip(MODELS,values),source_issue='',lookup=origin))
    # The native producer emits both models together. Any old model is an
    # invariant, checked again under lock, after scoring and on replay.
    eligible = missing | partial
    if eligible and config.get('prior_parent_recovery'):
        accept(imported(config,n,eligible),'PRIOR_RECOVERY',eligible)
    for assay in rules.ASSAYS:
        scope = {k for k in eligible if k[2]==assay}
        if scope:
            accept(reuse(config,n,assay,scope,root/assay),'SAVED_SUPPLEMENT',scope)
    verified_partial={k for k in partial if edges[k]['lookup']=='SAVED_PARTIAL_COMPARISON'}
    planned=(missing|verified_partial)-records.keys()
    counts['planned_partial_contrasts']=len(planned & partial)
    counts['planned_contrasts']=len(planned)
    def plan():
        for key in sorted(missing | partial | blocked):
            action = (records[key][1] if key in records else 'BLOCKED_SOURCE' if key in blocked
                      else 'COMPLETE_PARTIAL' if key in partial and key in planned
                      else 'PARTIAL_NATIVE_RECORD' if key in partial else 'NEEDS_COMPARISON')
            yield dict(targets[key],action=action,raw=edges[key]['raw'],adjusted=edges[key]['adjusted'],
                       detail=edges[key]['source_issue'])
    fields=list(rules.TARGET_FIELDS)+['action','raw','adjusted','detail']
    # Persist the exact discovery list before any call to the native producer.
    product=_write(out,'parent_plan.tsv.gz',fields,plan())
    print(f'lib{n}: {len(required)} required contrasts, {len(planned)} pending, '
          f'{len(partial)} partial, {len(blocked)} blocked, recovery={allowed}',flush=True)
    if allowed:
        for assay in rules.ASSAYS:
            scope = {k for k in planned if k[2]==assay}
            if scope:
                repeat={k:tuple(edges[k][m] for m in MODELS) for k in scope & partial}
                fresh=recover(config,n,assay,scope,root/assay,**({'partial':repeat} if repeat else {}))
                if fresh.keys()!=scope:
                    raise ValueError('Native result keys differ from requested scope')
                accept(fresh,'AUTHORIZED_RECOVERY',scope)
        if planned:
            product=_write(out,'parent_plan.tsv.gz',fields,plan())
    counts['remaining_contrasts']=len(eligible-records.keys())+len(blocked)
    counts['completed_low_information_contrasts']=sum(
        any(edges[k][m]=='UNINFORMATIVE' for m in MODELS) and
        all(edges[k][m] in rules.MEASURED|{'UNINFORMATIVE'} for m in MODELS) for k in required)
    cell_grades=defaultdict(list)
    for k in required:
        cell_grades[k[0]].extend(edges[k][m] for m in MODELS)
    if any(len(values)!=8 for values in cell_grades.values()):
        raise ValueError('Each required cell must have two parents, two assays and two model slots')
    counts['required_cells']=len(cell_grades)
    counts['complete_low_information_cells']=sum(
        'UNINFORMATIVE' in v and not {'BLOCKED','NO_AXIS'}.intersection(v) for v in cell_grades.values())
    counts['incomplete_cells']=sum(bool({'BLOCKED','NO_AXIS'}.intersection(v)) for v in cell_grades.values())
    counts['diagnostic_only_gaps']=sum(
        k not in required and 'NO_AXIS' in (e['raw'],e['adjusted']) for k,e in edges.items())
    return product,dict(counts)


def _other_evidence(root, cells, mt, edges, library):
    """Report missing inputs, ambiguous records and review flags separately."""
    issues, flags = [], []
    counts = Counter(elevated_single_flags=0,corrected_single_targets=0,corrected_nuclear_checks=0)
    for row in cells:
        k = row['capture_barcode']
        def add(kind, target, reason, detail=''):
            counts[kind]+=1
            issues.append(dict(library=row['library'],capture_barcode=k,kind=kind,
                               target=target,reason=reason,detail=detail))
        for a in rules.ASSAYS:
            reason=row['initial_'+a+'_status']
            if reason!='PRESENT':
                add('NOMINATION',a,reason)
        value=number(row['nn_raw_score'])
        if value is None or not 0<=value<=1:
            add('NN','score','ABSENT_OR_INVALID')
        else:
            counts['numeric_nn_scores']+=1
            expected=rules.HIGH if value>0.93 else rules.BAND if value>=0.90 else rules.LOW
            if row['nn_band']!=expected:
                raise ValueError(f'Numeric NN score did not enter its band for lib{library}/{k}')
        metadata_issue = rules.capture_error(row['capture_expected_genotypes'],row['capture_ploidy_context'])
        if metadata_issue:
            add('METADATA','capture',metadata_issue)
        if rules.elevated_single(row,library):
            flags.append(dict(library=row['library'],capture_barcode=k,target=row['candidate'],
                              flag='ELEVATED_NN_AGREED_SINGLE'))
            counts['elevated_single_flags']+=1
        for target in sorted(rules.requests(row)[1]):
            obs=mt.get((k,target),{})
            state=rules.mt_check(obs,target)
            counts['mt_targets']+=1
            if obs.get('source') == 'VALIDATED_CORRECTED_MT':
                counts['corrected_single_targets']+=1
                try:
                    possible = library not in (7,8) and row['capture_ploidy_context']=='TETRAPLOID_POSSIBLE'
                    _,_,used = rules.corrected_challenge(row,obs,possible)
                    counts['corrected_nuclear_checks']+=len(used)
                except rules.MissingChallenge as exc:
                    add('CORRECTED_MT_NUCLEAR',target,'ADJUSTED_COMPARISON_REQUIRED',str(exc))
            if state in {'INCONSISTENT','UNAVAILABLE'}:
                add('MT',target,obs.get('mt_reason') or state,obs.get('detail',''))
            elif state in {'MIXED','MISMATCH'} and target==(row['pair'] or row['candidate']):
                flags.append(dict(library=row['library'],capture_barcode=k,target=target,
                                  flag='MT_'+state))
    for t in rules.parent_targets(cells):
        key=tuple(t[f] for f in ('capture_barcode','pair','assay','parent'))
        e=edges[key]
        if t['ploidy_route'] in rules.REQUIRED and ('BLOCKED' in (e['raw'],e['adjusted']) or e['source_issue']):
            add_item = dict(library='lib'+str(library),capture_barcode=key[0],kind='PARENT_SOURCE',
                            target='|'.join(key[1:]),reason=e['source_issue'] or 'BLOCKED',detail='')
            counts['PARENT_SOURCE']+=1
            issues.append(add_item)
    counts['input_gaps']=len(issues)
    counts['mt_review_flags']=sum(f['flag'].startswith('MT_') for f in flags)
    counts['review_flags']=len(flags)
    return [_write(root,'input_issues.tsv.gz','library capture_barcode kind target reason detail'.split(),issues),
            _write(root,'review_flags.tsv.gz','library capture_barcode target flag'.split(),flags)],dict(counts)


def comparison_review(source, n, out, calls, issues, config):
    """Look up exact physical contrasts in one batch. Never infer a vote through a third donor."""
    rows = list(calls)
    open_rows = {r['capture_barcode']:r for r in rows if r['ploidy_route'] in rules.PARENT_ROUTES}
    audit = {} if source is not None else dict(read=True,duplicates=set())
    if source is not None and open_rows:
        stored = optional_evidence(source/'parent_comparisons.tsv.gz', n,
                         ('raw','adjusted','source_issue','source'), ('pair','assay','parent'),
                         issues, open_rows, audit)
    else:
        stored = {}
    blocked, pending, targets = {}, {}, {}
    for t in rules.parent_targets(open_rows.values()):
        key = tuple(t[col] for col in ('capture_barcode','pair','assay','parent'))
        if key in targets:
            raise ValueError('Repeated comparison target')
        targets[key]=t
        original=stored.get(key)
        if audit.get('file_absent'):
            pending[key]=dict(raw='NO_AXIS',adjusted='NO_AXIS')
        elif not audit.get('read'):
            blocked[key]='R14_UNAVAILABLE'
        elif key in audit['duplicates']:
            blocked[key]='DUPLICATE_R14'
        elif original is None:
            pending[key] = dict(raw='NO_AXIS',adjusted='NO_AXIS')
        elif not original['source_issue'] and all(original[m] in GRADES for m in MODELS):
            if any(original[m]=='NO_AXIS' for m in MODELS):
                pending[key]={m:original[m] for m in MODELS}
    direct = []
    for t in rules.disagreement_targets(rows):
        cell, a, b, assay = (t[f] for f in ('capture_barcode','rna_nominee','atac_nominee','assay'))
        key = cell,a,assay,b
        opposite = cell,b,assay,a
        if key in targets:
            direct.append((t,key,False,True))
        elif opposite in targets:
            direct.append((t,opposite,True,True))
        else:
            pending[key]=dict(raw='NO_AXIS',adjusted='NO_AXIS',kind='DIRECT')
            direct.append((t,key,False,False))
    from identity_parent_scores import lookup
    logs=[]
    found=lookup(config,n,set(pending),logs=logs) if pending else {}
    if found.keys()!=pending.keys():
        raise ValueError('Comparison reader changed the exact requested scope')
    (out/'comparison_sources.json').write_text(json.dumps(logs,indent=2)+'\n')
    tables = {name:Counter() for name in ('parent_coverage','parent_grades','parent_before',
                                         'disagreement_coverage','disagreement_grades','disagreement_roster')}
    tables['unique_comparisons'] = Counter()
    def track(t,edge,view):
        raw,adjusted = (edge['status'][m] for m in MODELS)
        tables['unique_comparisons'][f'lib{n}',view,t['ploidy_route'],t['assay'],raw,adjusted]+=1
    edges = {}
    for key,t in targets.items():
        edge=edges[key]=_effective_edge(stored.get(key,{}),found.get(key,{}),blocked.get(key,''))
        if audit.get('file_absent') and 'NO_AXIS' in (edge['raw'],edge['adjusted']):
            edges[key]=_effective_edge({}, {}, 'CONFIGURED_PARENT_TABLE_UNAVAILABLE')
    plan,tables['recovery']=_supplement(config,n,out,targets,edges)
    audit_counts = tables['recovery']
    audit_counts['parent_diagnostic_gaps'] = audit_counts['diagnostic_only_gaps']
    audit_counts['direct_only_gaps'] = audit_counts['direct_only_blocked'] = 0
    def parent_rows():
        for key,t in targets.items():
            edge=edges[key]
            track(t,edge,'PARENT')
            for m in MODELS:
                row=_result(t,edge,m)
                prefix=t['ploidy_route'],t['assay'],m
                tables['parent_coverage'][prefix+(row['status'],)]+=1
                tables['parent_grades'][prefix+(row['grade'],)]+=1
                tables['parent_before'][prefix+(row['r14_grade'] or 'NO_ROW',)]+=1
                yield row

    def direct_rows():
        for t,key,reverse,reuse in direct:
            edge=edges[key] if reuse else _effective_edge({},found.get(key,{}))
            if not reuse:
                track(t,edge,'DIRECT_ONLY')
                if 'NO_AXIS' in (edge['raw'],edge['adjusted']):
                    audit_counts['direct_only_gaps'] += 1
                    audit_counts['diagnostic_only_gaps'] += 1
                if 'BLOCKED' in (edge['raw'],edge['adjusted']):
                    audit_counts['direct_only_blocked'] += 1
            if t['assay']=='rna':
                tables['disagreement_roster'][t['branch'],t['contrast'],t['rna_roster'],t['atac_roster']]+=1
            for m in MODELS:
                row=_result(t,edge,m)
                row['shared_parent_result']='YES' if reuse else 'NO'
                for f in ('r14_grade','grade'):
                    row[f]=rules.direct_grade(row[f], reverse)
                prefix=t['branch'],t['assay'],m
                tables['disagreement_coverage'][prefix+(row['status'],)]+=1
                tables['disagreement_grades'][prefix+(row['grade'],)]+=1
                yield row
    products=[
        _write(out,'parent_results.tsv.gz',list(rules.TARGET_FIELDS+RESULT_FIELDS),parent_rows()),
        _write(out,'disagreement_results.tsv.gz',list(rules.DIRECT_FIELDS+RESULT_FIELDS+('shared_parent_result',)),direct_rows())]
    if products[0]['rows'] != len(open_rows)*8 or products[1]['rows'] != 4*sum(r['branch'] in rules.DISAGREEMENTS for r in rows):
        raise ValueError('Incomplete comparison inventory')
    for key in ('parent_coverage','disagreement_coverage'):
        if any(k[-1]=='SOURCE_REVIEW' for k in tables[key]):
            issues.append(key+' contains unresolved source records')
    return edges,tables,products+[plan]


def verify_targets(calls, path):
    """Ensure each expected physical contrast is represented exactly once and in order."""
    from itertools import zip_longest
    expected = rules.parent_targets(calls)
    for a,b in zip_longest(expected,_rows(path)):
        if a!=b:
            raise ValueError('Missing, extra or changed comparison target')


# R16. The same two-stage decision and checks are applied in replay and in the
# repository adapter. No published label is passed into the adjudicator.
DECISION_INPUTS = ('library','capture_barcode','nn_raw_score',
                   'capture_expected_genotypes','capture_ploidy_context','mt_by_target',
                   'published_assignment','published_ploidy','original_r14_identity')
DECISION_FIELDS = rules.EXPORT_FIELDS + (
    'nn_raw_score','decision_reason','required_models','measured_required','backfilled_models',
    'mt_target','mt_check','mt_ambient_correction','published_assignment','published_ploidy',
    'comparison_to_published','published_ploidy_comparison','original_r14_identity','r14_comparison')
GAP_FIELDS = rules.TARGET_FIELDS + ('model','raw_status','adjusted_status')
FINAL_PRODUCTS = ('decision_inputs.tsv.gz','missing_parent_models.tsv.gz','adjudicated_assignments.tsv.gz')
ABSENT_STATUS = 'ABSENT_FROM_SCANNED_SOURCES'


def _comparison(identity, published):
    actual = rules.donors(identity)
    old = rules.donors(published)
    if not actual:
        return 'NO_RULE_ASSIGNMENT'
    if not old:
        return 'PUBLISHED_UNAVAILABLE'
    return 'SAME_DONORS' if actual == old else 'DIFFERENT_DONORS'


def _updates(folder,n):
    path = folder/'backfill'
    if not (path/'summary.json').is_file():
        return {}
    info = json.loads((path/'summary.json').read_text())
    result = {}
    for row in _rows(path/'updates.tsv.gz'):
        k = tuple(row[c] for c in ('capture_barcode','pair','assay','parent'))
        if (k in result or row['library'] != f'lib{n}' or
                any(row[m] not in rules.MEASURED | {'UNINFORMATIVE'} for m in MODELS)):
            raise ValueError('Invalid or duplicate targeted update')
        result[k] = {m:row[m] for m in MODELS}
    if (info['library']!=n or info['attempted']!=len(result) or info['fits_calculated']!=0
            or info['measured']!=sum('UNINFORMATIVE' not in r.values() for r in result.values())):
        raise ValueError('Inconsistent supplemental score receipt')
    return result


def _decision_rows(folder, n, gaps, apply_updates, use_saved=True):
    from itertools import zip_longest
    updates = _updates(folder,n) if apply_updates else {}
    results = folder/'parent_results.tsv.gz'
    saved = _rows(results) if use_saved else None
    seen = set()
    for initial, x in zip_longest(_rows(folder/'rule_assignments.tsv.gz'),_rows(folder/FINAL_PRODUCTS[0])):
        if initial is None or x is None:
            raise ValueError('Decision input row count mismatch')
        k = x['capture_barcode']
        seq, gem = rules.barcode_key(k,n)
        if k in seen or x['library']!=f'lib{n}' or k!=f'{seq}-{gem}':
            raise ValueError('Repeated or cross-library decision input')
        seen.add(k)
        fresh = reroute(dict(x,barcode=k,initial_rna=initial['initial_rna'],initial_atac=initial['initial_atac']),n)
        if rules.export_call(fresh)!=initial:
            raise ValueError('Initial routing differs from decision input')
        mt = json.loads(x['mt_by_target'])
        edges = {}
        added = 0
        for t in rules.parent_targets((fresh,)):
            assay, parent = t['assay'], t['parent']
            key = k,t['pair'],assay,parent
            edge = {'verified_models':[]}
            states = {}
            for model in MODELS:
                rec = next(saved,None) if saved is not None else None
                if saved is None:
                    edge[model]='BLOCKED'
                    states[model]='SOURCE_REVIEW'
                    continue
                if (rec is None or any(rec[c]!=t[c] for c in rules.TARGET_FIELDS) or rec['model']!=model
                        or rec['measurement_authorized']!=('YES' if rec['lookup']=='AUTHORIZED_RECOVERY' else 'NO')
                        or (rec['measurement_authorized']=='YES' and t['ploidy_route'] not in rules.REQUIRED)):
                    raise ValueError('Incorrect parent model order, identity, or scope')
                v = rec['grade']
                st = rec['status']
                expected = {'NO_AXIS':ABSENT_STATUS,'BLOCKED':'SOURCE_REVIEW',
                            'UNINFORMATIVE':'ATTEMPTED_UNINFORMATIVE'}.get(v)
                if (st!=expected if expected else v not in rules.MEASURED or st not in
                        ('MEASURED_R14','RECOVERED_FROM_SAVED')):
                    raise ValueError('Unusable parent grade or status')
                if rec['source_issue'] and st==ABSENT_STATUS:
                    raise ValueError('Unconfirmed gap')
                edge[model], states[model] = v, st
                if v!='BLOCKED':
                    edge['verified_models'].append(model)
            if use_saved and rec['lookup'] in {'SAVED_SUPPLEMENT','PRIOR_RECOVERY','AUTHORIZED_RECOVERY'}:
                added+=2
            needed = rules.REQUIRED.get(t['ploidy_route'],())
            for model in needed:
                if states[model]==ABSENT_STATUS:
                    gaps.append(dict(t,model=model,raw_status=states['raw'],adjusted_status=states['adjusted']))
            if key in updates:
                if not needed or any(states[m]!=ABSENT_STATUS for m in MODELS):
                    raise ValueError('Update would replace saved evidence or exceed approved scope')
                edge.update(updates.pop(key))
                added+=2
            edges[assay,parent]=edge
        try:
            dec = rules.adjudicate(fresh, edges, mt, x['capture_ploidy_context'], n)
        except rules.RequiredMTError:
            missing_targets=[t for t in rules.requests(fresh)[1]
                             if rules.mt_check(mt.get(t),t) in ('INCONSISTENT','UNAVAILABLE')]
            if not missing_targets:
                raise
            need = rules.REQUIRED.get(fresh['ploidy_route'],())
            dec=dict(rule_assignment='',rule_ploidy='',rule_status='INPUT_ERROR',ploidy_candidate='',
                     decision_reason='MT_INPUT_REQUIRED',required_models=4*len(need),
                     measured_required=sum(e[m] in rules.MEASURED for e in edges.values() for m in need))
        if dec['rule_status']=='INPUT_ERROR':
            dec.update(rule_assignment='',rule_ploidy='')
        identity,ploidy = dec['rule_assignment'], dec['rule_ploidy']
        published, prev = x['published_assignment'], x['original_r14_identity']
        p = x['published_ploidy']
        comp = ('NOT_COMPARABLE' if not ploidy or p not in ('DIPLOID','TETRAPLOID') or not rules.label(published)
                else 'SAME_PLOIDY' if p==ploidy else 'DIFFERENT_PLOIDY')
        mt_target = rules.donors(identity) if identity else fresh['pair'] or fresh['candidate']
        # MT tested the original agreement. A successful nuclear challenge
        # does not convert this observation into an MT test of its winner.
        if rules.is_single_agreement(fresh):
            mt_target = fresh['candidate']
        corrected = (mt.get(mt_target) or {}).get('source')=='VALIDATED_CORRECTED_MT'
        rec = {**initial, **dec, 'nn_raw_score':x['nn_raw_score'], 'backfilled_models':added,
               'mt_target':mt_target,'mt_check':rules.mt_check(mt.get(mt_target),mt_target),
               'mt_ambient_correction':'VALIDATED_INPUT' if corrected else 'NOT_VALIDATED' if mt_target else 'NA',
               'published_assignment':published,'published_ploidy':p,
               'comparison_to_published':_comparison(identity,published),'published_ploidy_comparison':comp,
               'original_r14_identity':prev,'r14_comparison':_comparison(prev,published)}
        yield {field:str(rec[field]) for field in DECISION_FIELDS}
    if updates or (saved is not None and next(saved,None) is not None):
        raise ValueError('Unexpected unused parent results or updates')


def write_adjudication(folder, n, cells, mt, history, published=None, use_saved=True):
    """Keep first-pass decisions intact. Persist exactly the inputs needed for an independent replay."""
    def items():
        for r in cells:
            k = r['capture_barcode']
            old = history.get((k,), {})
            pub = (published or {}).get((k,),{})
            identity = clean(old.get('final_assignment')) or clean(pub.get('final_assignment'))
            ploidy = (clean(pub.get('reconciled_biological_ploidy')) if
                      rules.donors(identity) and rules.canonical(identity)==rules.canonical(pub.get('final_assignment')) else '')
            obs = {t:mt[k,t] for t in rules.requests(r)[1] if (k,t) in mt}
            yield dict(library=f'lib{n}',capture_barcode=k,nn_raw_score=r.get('nn_raw_score'),
                       capture_expected_genotypes=r['capture_expected_genotypes'],
                       capture_ploidy_context=r['capture_ploidy_context'],published_assignment=identity,
                       published_ploidy=ploidy,original_r14_identity=clean(old.get('compatible_identity')),
                       mt_by_target=json.dumps(obs,sort_keys=True,separators=(',',':')))
    inputs = _write(folder,FINAL_PRODUCTS[0],list(DECISION_INPUTS),items())
    gaps = []
    decisions = _write(folder,FINAL_PRODUCTS[2],list(DECISION_FIELDS),_decision_rows(folder,n,gaps,False,use_saved))
    manifest = _write(folder,FINAL_PRODUCTS[1],list(GAP_FIELDS),gaps)
    return [inputs,manifest,decisions]


def _check_manifest(folder,gaps):
    from itertools import zip_longest
    if any(a!=b for a,b in zip_longest(gaps,_rows(folder/FINAL_PRODUCTS[1]))):
        raise ValueError('Gap manifest differs from the required missing comparisons')


def apply_backfill(folder,n):
    """Consume only newly measured results whose two original models were both absent."""
    gaps = []
    temp = 'adjudicated.partial.tsv.gz'
    _write(folder,temp,list(DECISION_FIELDS),_decision_rows(folder,n,gaps,True))
    _check_manifest(folder,gaps)
    (folder/temp).replace(folder/FINAL_PRODUCTS[2])


def verify_adjudication(folder,n,use_saved=True):
    from itertools import zip_longest
    gaps = []
    expected = _decision_rows(folder,n,gaps,True,use_saved)
    count = 0
    for a,b in zip_longest(expected,_rows(folder/FINAL_PRODUCTS[2])):
        if a!=b:
            raise ValueError('Written decision differs from the reconstructed result')
        count+=1
    _check_manifest(folder,gaps)
    return count
