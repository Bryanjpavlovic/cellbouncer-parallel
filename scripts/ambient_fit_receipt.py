#!/usr/bin/env python3
"""Content receipts for one numerical ambient-profile or frozen-assignment fit."""
from evidence_files import atomic_text, file_stamp, json_digest as fingerprint, raw_digest
import argparse
import csv
import fcntl
from functools import lru_cache
import io
import identity_plan_inputs as plan_inputs
import json
import math
import os
import re
from pathlib import Path

SCHEMA = "ambient_numerical_fit_v1"


def digest(path):
    text = plan_inputs.proposed_text(path)
    if text is not None:
        if not text:
            raise ValueError(f"Empty derived input: {path}")
        return plan_inputs.proposed_digest(path)
    return raw_digest(path, nonempty=True)


@lru_cache(maxsize=128)
def _weight_digest(path, stamp):
    rows = _table(path, 4)
    values = []
    for bc, row in sorted(rows.items()):
        weight = float(row[2])
        if not math.isfinite(weight):
            raise ValueError(f"invalid original DEMUX LLR for {bc}: {path}")
        values.append((bc, weight.hex()))
    if file_stamp(path) != stamp:
        raise ValueError(f"original DEMUX weights changed during checksum: {path}")
    return fingerprint(values)


def numerical_inputs(spec):
    hashes = {}
    for name, path in spec["files"].items():
        if name in ("receivers", "donors"):
            # The native parser inserts whitespace-delimited names into an index set.
            # Sample-index order is independently retained in the samples digest.
            labels = sorted(set(plan_inputs.input_text(path).split()))
            if not labels:
                raise ValueError(f"empty estimator roster: {path}")
            hashes[name] = fingerprint(labels)
        else:
            hashes[name] = digest(path)
    if spec["scope"]["kind"] != "empty_profile":
        path = spec["demux_weight_source"]
        hashes["demux_barcode_llr"] = _weight_digest(path, file_stamp(path))
    payload = dict(schema=SCHEMA, scope=spec["scope"], inputs=hashes,
                   parameters=spec["parameters"])
    return dict(payload, key=fingerprint(payload))


def _outputs(spec):
    return {name: digest(path) for name, path in spec["outputs"].items()}


def _write(path, contents):
    atomic_text(path, contents, mode=0o644)


def _table(path, min_width):
    values = {}
    with plan_inputs.open_input(path) as rows:
        for line in rows:
            parts = line.split()
            if not parts or parts[0].startswith("#"):
                continue
            if len(parts) < min_width or parts[0] in values:
                raise ValueError(f"malformed or duplicate row in {path}: {parts[:1]}")
            values[parts[0]] = parts[1:]
    if not values:
        raise ValueError(f"empty table: {path}")
    return values


def _validate_profile(path, roster):
    donors = set(_table(roster, 1))
    profile = _table(path, 2)
    weights = [float(row[0]) for row in profile.values()]
    if (set(profile) != donors or any(not math.isfinite(x) or x < 0 for x in weights)
            or abs(math.fsum(weights) - 1) >= .001):
        raise ValueError(f"ambient profile differs from requested donor simplex: {path}")
    return donors


def validate_failed_rates(spec, failed, assignments, contract):
    """Accept only per-cell failures explicitly documented by the estimating endpoint."""
    if "selected_na_cells" in contract and int(contract["selected_na_cells"]) != len(failed):
        raise ValueError("selected NA count disagrees with the rate table")
    if not failed:
        return
    out = spec["outputs"]
    selected = out.get(".ambient_selected_state.tsv")
    if selected:
        if (contract.get("failed_rate_encoding") != "nan" or
                contract.get("per_cell_fit_failures_nonfatal") is not True):
            raise ValueError("missing producer contract for failed contamination rates")
        failed_reasons = {"base_and_fallback_fit_failed_na", "geometry_gate_triggered_fallback_fit_failed_na"}
        def diagnosed(row):
            if row["barcode"] not in failed:
                if row["selected_rate_status"] != "finite" or not math.isfinite(float(row["selected_c"])):
                    raise ValueError(f"selected geometry state contradicts finite rate for {row['barcode']}")
                return False
            return (row["selected_rate_status"] == "na" and row["fit_status"] == "selected_fit_unavailable"
                    and row["selection_reason"] in failed_reasons and row["selected_endpoint"] == "none"
                    and math.isnan(float(row["selected_c"])))
    else:
        # Native comparisons without a geometry gate expose the underlying per-cell
        # diagnostic rather than a selected-state ledger.
        from geometry_gated_contam_estimate import _diagnostic_has_explicit_fit_failure
        selected = out[".contam_diagnostics.tsv"]
        diagnosed = _diagnostic_has_explicit_fit_failure
    seen = set()
    with open(selected, encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            bc = row["barcode"]
            if bc in seen or bc not in assignments or row["identity"] != assignments[bc]:
                raise ValueError(f"failure diagnostic barcode or identity mismatch: {bc}")
            seen.add(bc)
            if (bc in failed) != diagnosed(row):
                raise ValueError(f"undocumented or contradictory contamination fit failure: {bc}")
    if seen != assignments.keys():
        raise ValueError("failure diagnostic barcode universe differs from assignments")


def _validate(spec):
    out, files = spec["outputs"], spec["files"]
    if spec["scope"]["kind"] == "empty_profile":
        donors = _validate_profile(out["profile"], files["donors"])
        metrics = {k: v[0] for k, v in _table(out["diagnostics"], 2).items()}
        p = spec["parameters"]
        if (metrics["selection_mode"] != "filtered_barcode_complement"
                or metrics["bulk_log_likelihood_valid"] != "true"
                or not math.isfinite(float(metrics["bulk_log_likelihood"]))
                or not re.fullmatch(r"fnv1a64:[0-9a-f]{16}", metrics["selected_empty_barcode_signature"])
                or int(metrics["profile_donors_fitted"]) != len(donors)
                or not 0 < int(metrics["n_empty_kept"]) <= int(p["max_empty"])
                or int(metrics["profile_starts_successful"]) < p["min_successful"]
                or int(metrics["profile_starts_requested"]) != p["starts"]
                or int(metrics["seed"]) != p["seed"]
                or int(metrics["max_empty_barcodes"]) != p["max_empty"]
                or int(metrics["n_bootstrap"]) != 0
                or float(metrics["cell_include_fraction"]) != 0):
            raise ValueError("uncertified fixed profile or selection/solver mismatch")
        return
    donors = _validate_profile(out[".contam_prof"], files["donors"])
    assignments = _table(files["assignments"], 4)
    if _table(out[".assignments"], 4) != assignments:
        raise ValueError("estimator input sidecar differs from pinned assignments")
    demux = _table(spec["demux_weight_source"], 4)
    if (set(assignments) != set(demux)
            or any(not math.isfinite(float(row[2])) or float(row[2]) != float(demux[bc][2])
                   for bc, row in assignments.items())):
        raise ValueError("original demux barcode universe or LLR weights changed")
    final = _table(out[".decontam.assignments"], 4)
    rates = _table(out[".contam_rate"], 2)
    if (set(final) != set(assignments) or set(rates) != set(assignments)
            or any(final[bc][:2] != row[:2] for bc, row in assignments.items())):
        raise ValueError("frozen identity or barcode universe differs from input")
    if spec["scope"]["kind"] == "four_arm":
        for bc, supplied in assignments.items():
            emitted = final[bc]
            if (len(supplied) != 3 or len(emitted) != 3
                    or supplied[1] != ("D" if "+" in supplied[0] else "S")
                    or float(supplied[2]) <= 0 or not math.isfinite(float(emitted[2]))):
                raise ValueError(f"Invalid frozen identity/type or LLR for {bc}")
    failed = set()
    for barcode, row in rates.items():
        rate = float(row[0])
        if math.isnan(rate):
            failed.add(barcode)
        elif not 0 <= rate <= 1:
            raise ValueError("invalid fitted contamination rate")
    contract = json.loads(Path(out[".run_contract.json"]).read_text())
    validate_failed_rates(spec, failed, {bc: row[0] for bc, row in assignments.items()}, contract)
    for name in ("assignments_basis", "expected_lines_basis", "ambient_candidates_basis"):
        if contract.get(name) != "library":
            raise ValueError(f"uncertified library basis: {name}")
    for name, path in (("assignments", out[".assignments"]), ("expected_lines", files["receivers"]),
                       ("ambient_candidates", files["donors"])):
        value = contract[name]
        recorded = value["path"] if isinstance(value, dict) else value
        # A verified adoption can legitimately refer to its pinned source path.
        # Freshly executed fits must match the actual executed paths.
        if os.path.abspath(recorded) != os.path.abspath(path) and not spec.get("adopted"):
            raise ValueError(f"run contract recorded a different {name}")
    if ("--symmetric-parent-axis" in spec["parameters"]["argv"]
            and (contract.get("geometry_gate_version") != "CK_GEOMETRY_GATE_SYMMETRIC_V2"
                 or contract.get("parent_axis_proximity_metric") != "max_alpha_one_minus_alpha")):
        raise ValueError("run contract fails to certify unordered-parent geometry")
    if (contract["freeze_assignments"] is not True
            or contract["production_contract_pass"] is not True
            or contract["assignment_update_mode"] != "iterative_frozen"):
        raise ValueError("run contract does not certify frozen assignments")
    if ".model_fit.tsv" in out:
        expected = "true" if "fixed_profile" in files else "false"
        if _table(out[".model_fit.tsv"], 2)["ambient_profile_fixed"] != [expected]:
            raise ValueError("wrong fitted/fixed profile mode")
    return assignments, {bc: float(row[0]) for bc, row in rates.items()}, donors


def _annotation(spec):
    row = dict(spec["annotation"])
    if "reference_fixed_profile" in row:
        row["reference_fixed_profile_sha256"] = digest(row["reference_fixed_profile"])
    return row


def _annotation_text(row):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, list(row), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerow(row)
    return buf.getvalue()


def ready(spec, refresh=False, locked=False):
    """Prove numerical equivalence; refresh only a compatible annotation under lock."""
    proposed = plan_inputs.active.get()
    if proposed is None:
        return _fit_ready(spec, refresh, locked, None)
    # The aggregate consumes the same fit specification already checked when
    # selecting workers. A refresh check includes the prospective annotation.
    key = fingerprint(spec)
    if key in proposed.checked_fits:
        return proposed.checked_fits[key]
    result = _fit_ready(spec, refresh, locked, proposed)
    if refresh:
        proposed.checked_fits[key] = result
    return result


def _fit_ready(spec, refresh, locked, proposed):
    try:
        saved = json.loads(plan_inputs.input_text(spec["receipt"]))
        current = numerical_inputs(spec)
        expected = dict(current, outputs=_outputs(spec))
        upgrade = saved != expected
        if upgrade:
            # An existing v1 model remains reusable if all previously signed bytes
            # match and its assignments and failure diagnostics pass today's checks.
            legacy = dict(current, inputs=dict(current["inputs"]))
            if legacy["inputs"].pop("demux_barcode_llr", None) is None:
                return False
            legacy.pop("key")
            if saved != dict(legacy, key=fingerprint(legacy), outputs=expected["outputs"]):
                return False
            _validate(dict(spec, adopted=True))
        updates = {}
        if upgrade and refresh:
            updates[spec["receipt"]] = json.dumps(expected, sort_keys=True, indent=2) + "\n"
        if "annotation" in spec:
            row = _annotation(spec)
            with plan_inputs.open_input(spec["annotation_path"]) as handle:
                old, = csv.DictReader(handle, delimiter="\t")
            if any(old.get(k) != row[k] for k in spec["invariant_fields"]):
                return False
            view = spec.get("annotation_view_path")
            if view:
                try:
                    with plan_inputs.open_input(view) as handle:
                        old, = csv.DictReader(handle, delimiter="\t")
                except (FileNotFoundError, ValueError):
                    old = {}
            if refresh and old != row:
                updates[view or spec["annotation_path"]] = _annotation_text(row)
        if updates and not locked and proposed is None:
            with open(spec["lock"], "a") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                return ready(spec, refresh=True, locked=True)
        for path, text in updates.items():
            if proposed is None:
                _write(path, text)
            else:
                proposed.fit_update(spec, path, text)
        return True
    except (OSError, KeyError, ValueError, TypeError, csv.Error):
        return False


def seal(spec, expected):
    current = numerical_inputs(spec)
    if current["key"] != expected:
        raise ValueError("numerical inputs changed while the producer was running")
    _validate(spec)
    if "annotation" in spec:
        row = _annotation(spec)
        _write(spec["annotation_path"], _annotation_text(row))
        if "annotation_view_path" in spec:
            _write(spec["annotation_view_path"], _annotation_text(row))
    _write(spec["receipt"], json.dumps(dict(current, outputs=_outputs(spec)),
                                      sort_keys=True, indent=2) + "\n")


_NUMERIC_OUTPUTS = (
    "reconciliation_planned_contrast_cells.tsv",
    "reconciliation_planned_contrasts.tsv",
    "reconciliation_exact_donor_burden.tsv",
    "reconciliation_diagnostics.tsv",
)
_NUMERIC_RECEIPT = "reconciliation_numeric_receipt.json"
# Bump when numerical semantics, hard gates or input selection rules change.
# Bump when changing four-arm definitions, validation or the published schema.
FOUR_ARM_NUMERIC_VERSION = "four_arm_donor_simplex_frozen_v4"


def verify_published_sources(data):
    """Check a pinned numerical publication without constructing a new plan."""
    try:
        data = Path(data).resolve(strict=True)
        receipt = json.loads((data / _NUMERIC_RECEIPT).read_text())
        sources = receipt["source_files"]
        return bool(receipt.get("method") == FOUR_ARM_NUMERIC_VERSION and sources
                    and fingerprint(sources) == receipt["source_manifest_sha256"]
                    and set(receipt["outputs"]) == set(_NUMERIC_OUTPUTS)
                    and all(digest(data / n) == sha for n, sha in receipt["outputs"].items())
                    and all((digest(p) == sha if sha else not Path(p).is_file())
                            for p, sha in sources.items()))
    except (OSError, ValueError, KeyError, TypeError):
        return False


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=("key", "verify", "reuse", "seal"))
    parser.add_argument("spec", type=json.loads)
    parser.add_argument("expected", nargs="?")
    args = parser.parse_args()
    spec = args.spec
    if args.action == "verify":
        return 0 if ready(spec) else 1
    if int(os.environ["SLURM_CPUS_PER_TASK"]) != int(spec["parameters"]["threads"]):
        raise ValueError("effective thread count differs from the numerical specification")
    if args.action == "reuse":
        return 0 if ready(spec, refresh=True, locked=True) else 1
    if args.action == "key":
        print(numerical_inputs(spec)["key"])
    else:
        seal(spec, args.expected)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
