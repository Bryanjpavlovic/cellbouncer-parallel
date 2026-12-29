#!/usr/bin/env python3
"""Required four-arm contamination comparisons and immutable publication.

The numerical worker is independent of figure rendering and report settings.
"""
import argparse
from contextlib import ExitStack
from functools import partial
import csv
import fcntl
import json
import math
import os
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from uuid import uuid4

import identity_plan_inputs as plan_inputs
import ambient_fit_receipt as fits
from ambient_fit_receipt import _NUMERIC_OUTPUTS, _NUMERIC_RECEIPT, FOUR_ARM_NUMERIC_VERSION
from evidence_files import atomic_json, json_digest, pin_directory, raw_digest, replace_link

COMPARISONS = (
    ("roster_effect_demux", "demux_original", "demux_augmented"),
    ("assignment_effect_augmented", "demux_augmented", "reconciled_augmented"),
    ("replacement_sensitivity", "reconciled_augmented", "reconciled_replacement"),
    ("combined_production_change", "demux_original", "reconciled_augmented"),
)
ARMS = {
    "demux_original": ("A", "demux", "original"),
    "demux_augmented": ("B", "demux", "augmented"),
    "reconciled_augmented": ("C", "reconciled", "augmented"),
    "reconciled_replacement": ("D", "reconciled", "replacement"),
}
STRATA = ("changed_target", "scrutinized_other", "background")


def _numeric_spec(spec):
    if isinstance(spec, dict):
        return spec
    with open(spec, encoding="utf-8") as handle:
        return json.load(handle)


def _numeric_inputs(spec, *, refresh=False):
    if spec.get("comparison_mode") != "reconciliation-four-arm":
        raise ValueError("Numerical identity evidence requires reconciliation four-arm inputs")
    libraries = spec["libraries"]
    series = spec["series"]
    if (not libraries or len(libraries) != len(set(libraries)) or not series
            or len(series) != len({i["key"] for i in series})
            or set(spec["conditions"]) != {i["condition"] for i in series}
            or any(i["arm_key"] not in ARMS or i["arm_key"] != i["assignment_source"]
                   or i["candidate_set"] != spec["identity_ambient_candidate_set"] for i in series)):
        raise ValueError("Incomplete or duplicate four-arm comparison scope")
    # A fit receipt binds both producer inputs and output content. SHA-256
    # reads are memoized by stable inode/ctime for the lifetime of this process.
    files = {}

    def record(path, *, required=True):
        path = Path(path)
        if str(path) in files:
            return
        if plan_inputs.proposed_text(path) is None and not path.is_file():
            if required:
                raise FileNotFoundError(path)
            files[str(path)] = None
        else:
            files[str(path)] = fits.digest(path)

    plan_fingerprints = {}
    for library in spec["libraries"]:
        applicability = spec["identity_arm_applicability"][str(library)]
        record(applicability["context_path"])
        plan_fingerprints[str(library)] = applicability["plan_fingerprint"]
        for item in spec["series"]:
            arm = item["assignment_source"]
            if arm == "reconciled_replacement" and not applicability["replacement_arm_eligible"]:
                continue
            fit = spec["identity_arm_fit_specs"][str(library)][item["key"]]
            if not fit:
                raise ValueError(f"missing fit specification for lib{library}/{arm}")
            prefix = fit["outputs"][".contam_rate"].removesuffix(".contam_rate")
            contract = Path(prefix + ".identity_ambient_arm.tsv")
            if (fit["scope"] != {"kind":"four_arm", "library":int(library),
                                 "condition":item["condition"], "arm_key":arm}
                    or fit["annotation_path"] != str(contract)
                    or not fits.ready(fit, refresh=refresh)):
                raise ValueError(f"unverified numerical inputs or outputs for {prefix}")
            for path in (*fit["files"].values(), *fit["outputs"].values()):
                record(path)
            record(fit["receipt"])
            record(fit["demux_weight_source"])
            record(contract)
            with plan_inputs.open_input(contract) as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            if len(rows) != 1:
                raise ValueError(f"Invalid numerical evidence contract {contract}")
            for field in ("assignment_path", "receiver_lines", "ambient_candidates", "scrutiny_cells", "context_path"):
                expected = fit["annotation"][field]
                if os.path.abspath(rows[0].get(field, "")) != os.path.abspath(expected):
                    raise ValueError(f"incorrect current contrast binding for {field}: {contract}")
            for field in ("ambient_candidates", "receiver_lines", "scrutiny_cells", "context_path"):
                record(rows[0][field])
            for suffix in (".profile_fit_diagnostics.tsv", ".model_fit.tsv"):
                record(prefix + suffix, required=False)

    selection = {key: spec[key] for key in (
        "libraries", "conditions", "series", "comparison_mode", "identity_ambient_candidate_set",
        "identity_arm_applicability",
    )}
    selection["series"] = [{k: item[k] for k in ("key", "condition", "arm_key", "assignment_source",
                                                   "arm", "assignment_basis", "roster_basis", "candidate_set")}
                           for item in spec["series"]]
    # A numerical definition change increments FOUR_ARM_NUMERIC_VERSION. A
    # change to publication or reporting does not alter a capture's result.
    signature = json_digest([FOUR_ARM_NUMERIC_VERSION, selection, files])
    return {
        "schema_version": 1,
        "method": FOUR_ARM_NUMERIC_VERSION,
        "source_files": files,
        "source_manifest_sha256": fits.fingerprint(files),
        "libraries": list(spec["libraries"]),
        "series_keys": [item["key"] for item in spec["series"]],
        "candidate_set": spec["identity_ambient_candidate_set"],
        "plan_fingerprints": plan_fingerprints,
        "input_signature": signature,
    }


def _valid_generation(data, inputs):
    try:
        data = data.resolve(strict=True)
        receipt = json.loads((data / _NUMERIC_RECEIPT).read_text())
        if (any(receipt.get(k) != v for k, v in inputs.items()) or
                set(receipt["outputs"]) != set(_NUMERIC_OUTPUTS)):
            return None
        if all(fits.digest(data / name) == receipt["outputs"][name]
               for name in _NUMERIC_OUTPUTS):
            return data
    except (OSError, ValueError, TypeError, KeyError):
        pass
    return None


def _write_receipt(data, inputs):
    products = {name: raw_digest(data / name) for name in _NUMERIC_OUTPUTS}
    atomic_json(data / _NUMERIC_RECEIPT, dict(inputs, outputs=products), create_mode=0o666)


def _evidence_root(spec):
    return Path(spec.get("numerical_plot_root") or spec["plot_root"]) / "identity_evidence"


def _current_generation(spec, inputs, view_root=None):
    if view_root is not None:
        return _valid_generation(Path(view_root) / "data", inputs)
    # A saved worker spec or old labeled run may already have these exact tables.
    for root in dict.fromkeys((_evidence_root(spec), Path(spec["plot_root"]) / "identity_evidence")):
        signature = inputs["input_signature"]
        paths = [root / "by_input" / signature, root / "data"]
        if len(inputs["libraries"]) == 1:
            # The per-capture tables are already the complete one-library cohort.
            library, = inputs["libraries"]
            paths.append(root / "captures" / str(library) / ("current-" + signature))
        for path in paths:
            generation = _valid_generation(path, inputs)
            if generation is not None:
                return generation
    return None


def _publish_labeled_view(spec, generation, inputs):
    root = Path(spec["plot_root"]) / "identity_evidence"
    if root == _evidence_root(spec):
        return
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".numeric-publication.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        replace_link(generation, root / "by_input" / inputs["input_signature"])
        replace_link(generation, root / "data")


def numeric_current_generation(spec, *, verify_hashes=False, view_root=None):
    """Locate an unchanged generation, including one superseded by another cohort."""
    try:
        spec = _numeric_spec(spec)
        return _current_generation(spec, _numeric_inputs(spec), view_root)
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, csv.Error):
        return None


def numeric_outputs_current(spec, *, verify_hashes=False):
    return numeric_current_generation(spec, verify_hashes=verify_hashes) is not None


def pin_numeric_generation(view_root, generation):
    pin_directory(generation, Path(view_root) / "data")


def ambient_run_numeric_worker(spec_path, *, view_root=None):
    """Publish one complete, validated, independently readable numerical generation."""
    spec = _numeric_spec(spec_path)
    inputs = _numeric_inputs(spec, refresh=True)
    root = _evidence_root(spec)
    current = _current_generation(spec, inputs)
    if view_root is not None and os.path.lexists(Path(view_root) / "data"):
        current = _current_generation(spec, inputs, view_root)
        if current is None:
            raise FileExistsError(f"Dispatch already pinned to different or stale inputs: {view_root}")
    if current is not None:
        root.mkdir(parents=True, exist_ok=True)
        with (root / ".numeric-publication.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if view_root is not None:
                pin_numeric_generation(view_root, current)
            replace_link(current, root / "by_input" / inputs["input_signature"])
            # Repair an interrupted or broken pointer while leaving a valid
            # newer cohort's latest-result link in place.
            if not (root / "data").exists():
                replace_link(current, root / "data")
        _publish_labeled_view(spec, current, inputs)
        return
    generations = root / "generations"
    generations.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root, prefix=".build-") as tmp:
        stage = Path(tmp)
        data = stage / "data"
        data.mkdir()
        _reduce_captures(spec, data, root)
        if _numeric_inputs(_numeric_spec(spec_path)) != inputs:
            raise RuntimeError("Four-arm inputs changed during numerical comparison")
        _write_receipt(data, inputs)
        # A pointer swap publishes all four tables and their receipt together.
        # Keep prior generations for readers which have resolved their data path.
        with (root / ".numeric-publication.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            index = root / "by_input" / inputs["input_signature"]
            generation = _valid_generation(index, inputs)
            if generation is None:
                generation = generations / stage.name.replace(".build-", "generation-", 1)
                data.rename(generation)
                replace_link(generation, index)
            if view_root is not None:
                pin_numeric_generation(view_root, generation)
            replace_link(generation, root / "data")
    _publish_labeled_view(spec, generation, inputs)
    print(f"Four-arm numerical evidence validated and published: {root / 'data'}")


def _reduce_captures(spec, data, root):
    """Reduce each capture once, then concatenate capture-local contrast tables."""
    for library in spec["libraries"]:
        name = str(library)
        local = dict(spec, libraries=[library], identity_arm_applicability={
            name: spec["identity_arm_applicability"][name]}, identity_arm_fit_specs={
            name: spec["identity_arm_fit_specs"][name]})
        inputs = _numeric_inputs(local)
        capture_root = root / "captures" / name
        capture_root.mkdir(parents=True, exist_ok=True)
        key = inputs["input_signature"]
        pointer = capture_root / ("current-" + key)
        lock = capture_root / (key + ".lock")
        with lock.open("a") as handle:
            fcntl.flock(handle, fcntl.LOCK_EX)
            captured = _valid_generation(pointer, inputs)
            if captured is None:
                with tempfile.TemporaryDirectory(dir=capture_root, prefix=".build-") as tmp:
                    folder = Path(tmp)
                    capture = folder / "data"
                    capture.mkdir()
                    reduce_capture(local, capture)
                    if _numeric_inputs(local) != inputs:
                        raise RuntimeError(f"lib{library} changed during four-arm reduction")
                    _write_receipt(capture, inputs)
                    captured = capture_root / ("generation-" + uuid4().hex)
                    capture.rename(captured)
                    replace_link(captured, pointer)
        for filename in _NUMERIC_OUTPUTS:
            dest = data / filename
            existed = dest.exists()
            with (captured / filename).open("rb") as rows, dest.open("ab") as out:
                header = rows.readline()
                if not existed:
                    out.write(header)
                else:
                    with dest.open("rb") as previous:
                        if previous.readline() != header:
                            raise ValueError(f"inconsistent capture table schema: {filename}")
                shutil.copyfileobj(rows, out)


FIELDS = (
    "library condition contrast barcode stratum left_rate right_rate right_minus_left",
    "library condition contrast left_arm right_arm left_arm_key right_arm_key population n_common mean_delta median_delta median_absolute_delta fraction_lower_in_right_arm",
    "library condition series_key arm arm_key assignment_basis roster_basis population source_label n_cells mean_scoring_profile_mass mean_exact_contam_burden fraction_of_mean_contam_burden mean_total_contam_rate",
    "library condition arm arm_key check status observed expected details",
)


def _rows(path):
    with open(path, encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def _scope(spec, library):
    binding = spec["identity_arm_applicability"][str(library)]
    context = json.loads(Path(binding["context_path"]).read_text())
    for field in ("plan_fingerprint", "candidate_set", "replacement_arm_eligible"):
        if context[field] != binding[field]:
            raise ValueError(f"lib{library} changed comparison context: {field}")
    if not context["plan_fingerprint"] or context["candidate_set"] != spec["identity_ambient_candidate_set"]:
        raise ValueError(f"lib{library} invalid candidate context")
    if not isinstance(context["replacement_arm_eligible"], bool):
        raise ValueError(f"lib{library} lacks a boolean replacement-arm decision")
    required = set(ARMS)
    if not context["replacement_arm_eligible"]:
        required.remove("reconciled_replacement")
    for condition in spec["conditions"]:
        items = [i for i in spec["series"] if i["condition"] == condition and i["arm_key"] in required]
        if {i["arm_key"] for i in items} != required or len(items) != len(required):
            raise ValueError(f"Incomplete or duplicate library/condition/arm scope: lib{library} {condition}")
        yield condition, items, binding


def _scrutiny(path):
    rows = {}
    for row in _rows(path):
        bc = row["barcode"]
        truth = {"1", "true", "t", "yes", "y"}
        expected = ("changed_target" if row["changed"].lower() in truth else
                    "scrutinized_other" if row["scrutinized"].lower() in truth else "background")
        if (not bc or bc in rows or row["stratum"] != expected or
                any(row[field].strip() in {"", "NA"} for field in ("demux_identity", "reconciled_identity"))):
            raise ValueError(f"Invalid scrutiny row for {bc} in {path}")
        rows[bc] = row
    if not rows:
        raise ValueError(f"No planned barcodes in {path}")
    return rows


def _identity(value):
    parts = [x.strip() for x in value.split("+") if x.strip()]
    if parts and len(set(parts)) == 1:
        return parts[0]
    return "+".join(sorted(parts))


def _burdens(fit, assignments, rates, donors, scrutiny, common, audit):
    """Check every donor, including explicit zeros and documented failed cells."""
    bits = {name: 1 << i for i, name in enumerate(sorted(donors))}
    full_mask = (1 << len(bits)) - 1
    seen = defaultdict(int)
    totals = defaultdict(float)
    declared = {}
    masses = defaultdict(lambda: defaultdict(float))
    burdens = defaultdict(lambda: defaultdict(float))
    samples = Path(fit["files"]["samples"]).read_text().splitlines()
    accepted = {"no_eligible_sources", "global_profile_no_exclusion", "hard_source_exclusion",
                "partial_source_exclusion", "degenerate_all_mass_excluded_fallback_global"}
    for row in _rows(fit["outputs"][".cell_source_profile.tsv"]):
        bc, donor = row["barcode"], row["source_label"]
        bit = bits.get(donor, 0)
        mass, total = float(row["scoring_profile_mass"]), float(row["scoring_profile_mass_sum"])
        status = row["scoring_profile_status"]
        if ("source_index" in row and (int(row["source_index"]) not in range(len(samples))
                or samples[int(row["source_index"])] != donor)):
            raise ValueError(f"Wrong donor index for {bc}, {donor}")
        if (bc not in assignments or not bit or seen[bc] & bit or status not in accepted
                or declared.setdefault(bc, (status,total)) != (status,total)
                or ("identity" in row and row["identity"] != assignments[bc][0])
                or not 0 <= mass <= 1+1e-12 or not abs(total-1) <= 1e-6):
            raise ValueError(f"Invalid scoring profile for {bc}, {donor}")
        seen[bc] |= bit
        totals[bc] += mass
        if bc in common:
            for group in ("full_library", scrutiny[bc]["stratum"]):
                masses[group][donor] += mass
                burdens[group][donor] += rates[bc] * mass
    error = max((abs(t-1) for t in totals.values()), default=math.inf)
    if (seen.keys() != assignments.keys() or any(mask != full_mask for mask in seen.values())
            or error > 1e-6 or any(abs(total-declared[bc][1]) > 1e-6 for bc,total in totals.items())):
        raise ValueError("Incomplete or invalid per-cell donor simplex")
    audit("ambient_candidate_roster", "PASS", len(bits), len(bits), "missing=none;unexpected=none")
    audit("cell_scoring_profile_simplex", "PASS", f"max_abs_error={error:.6g};invalid_rows=0",
          "max_abs_error<=1e-6;invalid_rows=0")
    audit("source_profile_common_barcode_coverage", "PASS", 1.0, 1.0)
    return masses, burdens


def _optimizer_diagnostics(fit, audit):
    def number(text):
        try:
            return float(text)
        except (TypeError, ValueError):
            return math.nan
    path = Path(fit["outputs"][".contam_rate"]).with_suffix(".profile_fit_diagnostics.tsv")
    first = next(_rows(path), {}) if path.is_file() else {}
    attempted = first.get("multistart_attempted", "")
    successful = number(first.get("multistart_successful_starts"))
    audit("profile_multistart", "PASS" if attempted in {"1", "true", "True"} and successful >= 1 else "WARN",
          f"attempted={attempted};successful={successful};nonunique={first.get('profile_nonunique_flag','')}" if first else "missing",
          "attempted=1;successful>=1" if first else "present")
    model = Path(fit["outputs"][".contam_rate"]).with_suffix(".model_fit.tsv")
    metrics = {r["metric"]: r["value"] for r in _rows(model)} if model.is_file() else {}
    ll = number(metrics.get("final_loglik"))
    audit("model_final_log_likelihood", "PASS" if math.isfinite(ll) and metrics.get("final_loglik_valid","").lower() == "true"
          else "WARN", ll, "finite with final_loglik_valid=true")


def _reduce_condition(spec, library, condition, items, binding, writers):
    import numpy as np
    cells, summaries, donor_table, diagnostics = writers

    def audit(check, status, observed, expected, details="", *, item=None):
        diagnostics.writerow((library, condition, item["arm"] if item else "NA", item["arm_key"] if item else "NA",
                              check, status, observed, expected, details))

    arms = {}
    weight_source = None
    scrutiny = None
    scrutiny_path = None
    for item in items:
        key, index = item["arm_key"], item["key"]
        fit = spec["identity_arm_fit_specs"][str(library)][index]
        if weight_source is None:
            weight_source = fit["demux_weight_source"]
        if fit["demux_weight_source"] != weight_source:
            raise ValueError(f"Competing original demux inputs in lib{library}")
        label, = _rows(fit["annotation_path"])
        letter, basis, roster = ARMS[key]
        if (item["arm"] != letter or item["assignment_basis"] != basis or item["roster_basis"] != roster
                or str(label["library"]).removeprefix("lib") != str(library)
                or label["assignment_update_mode"] != "iterative_frozen"
                or label["assignment_score_basis"] != "original_demux_all_arms"
                or label["plan_fingerprint"] != binding["plan_fingerprint"] or
                label["candidate_set"] != binding["candidate_set"] or label["context_path"] != binding["context_path"]
                or any(label[k] != item[k] for k in ("arm","arm_key","condition","assignment_basis","roster_basis"))):
            raise ValueError(f"Fit and declared comparison differ for lib{library} {index}")
        if scrutiny is None:
            scrutiny_path = label["scrutiny_cells"]
            scrutiny = _scrutiny(scrutiny_path)
        if label["scrutiny_cells"] != scrutiny_path:
            raise ValueError(f"Competing scrutiny populations in lib{library}")
        assignments, rates, donors = fits._validate(dict(fit, adopted=True))
        identity_column = "demux_identity" if basis == "demux" else "reconciled_identity"
        if assignments.keys() != scrutiny.keys() or any(
                _identity(row[0]) != _identity(scrutiny[bc][identity_column]) for bc,row in assignments.items()):
            raise ValueError(f"Planned assignments differ from supplied assignments for {index}")
        finite = {bc:v for bc,v in rates.items() if math.isfinite(v)}
        arms[key] = (fit, assignments, finite, donors)
        n = len(rates)
        audit("finite_rate_barcode_contract","PASS",f"finite={len(finite)};assignments={n};missing=0;extra=0;"
              f"nonfinite={n-len(finite)};malformed=0;cross_arm_delta=0",
              "finite+diagnosed_unavailable=assignments;missing=extra=malformed=cross_arm_delta=0", item=item)

    common = set.intersection(*(set(data[2]) for data in arms.values()))
    audit("fixed_common_barcode_set", "PASS" if common else "UNAVAILABLE",len(common),"matched finite rates",
          "intersection across " + ",".join(arms))
    groups = {"full_library": sorted(common)}
    groups.update({g:[bc for bc in groups["full_library"] if scrutiny[bc]["stratum"] == g] for g in STRATA})
    eligible = Counter(row["stratum"] for row in scrutiny.values())
    eligible["full_library"] = len(scrutiny)
    for item in items:
        arm_audit = partial(audit, item=item)
        fit, assignments, rates, donors = arms[item["arm_key"]]
        n = len(assignments)
        arm_audit("assignment_column4_score_fixed_across_arms", "PASS", f"mismatches=0;malformed=0;rows={n}", f"mismatches=0;malformed=0;rows={n}")
        raw = fits._table(fit["outputs"][".contam_prof"], 2)
        arm_audit("contam_profile_raw_total", "PASS", sum(float(r[0]) for r in raw.values()),
                  "unit mass across exactly the declared donors", "normalized fractions are reported separately")
        arm_audit("frozen_assignment_invariant","PASS",f"switches=0;input={n};final={n}","switches=0; identical barcode sets")
        arm_audit("assignment_matches_planned_basis","PASS",0,0,"missing planned identities=0")
        masses, burdens = _burdens(fit, assignments, rates, donors, scrutiny, common, arm_audit)
        for group, barcodes in groups.items():
            if not barcodes:
                continue
            size = len(barcodes)
            mean = float(np.mean([rates[bc] for bc in barcodes]))
            total = sum(burdens[group].values()) / size
            error = abs(total - mean)
            if error > 1e-6:
                raise ValueError(f"Donor burdens differ from mean contamination for {group}")
            arm_audit(f"exact_donor_burden_sum:{group}", "PASS", total, mean, f"absolute_error={error:.6g}")
            for donor in sorted(donors):
                burden = burdens[group][donor]/size
                donor_table.writerow((library, condition, item["key"], item["arm"], item["arm_key"], item["assignment_basis"],
                    item["roster_basis"],group,donor,size,masses[group][donor]/size,burden,burden/mean if mean>0 else math.nan,mean))
        _optimizer_diagnostics(fit, arm_audit)

    for contrast, left, right in COMPARISONS:
        if right not in arms:
            continue
        first, second = arms[left][2], arms[right][2]
        deltas = defaultdict(list)
        for bc in sorted(scrutiny):
            a, b = first.get(bc), second.get(bc)
            group = scrutiny[bc]["stratum"]
            dx = b - a if a is not None and b is not None else None
            if dx is not None:
                deltas["full_library"].append(dx)
                deltas[group].append(dx)
            cells.writerow((library,condition,contrast,bc,group, a if a is not None else "NA",
                            b if b is not None else "NA",dx if dx is not None else "NA"))
        for group in groups:
            values = np.asarray(deltas[group])
            size = len(values)
            coverage = "PASS"
            if size != eligible[group]:
                coverage = "PARTIAL" if size else "UNAVAILABLE"
            audit(f"paired_rate_coverage:{contrast}:{group}", coverage, size,
                  eligible[group], "matched finite / eligible assignment pairs")
            stats = ((np.mean(values), np.median(values), np.median(abs(values)), np.mean(values < 0))
                     if size else (math.nan,) * 4)
            summaries.writerow((library,condition,contrast,ARMS[left][0],ARMS[right][0],left,right,group,size,*stats))


def reduce_capture(spec, data):
    spec = _numeric_spec(spec)
    if not spec["libraries"] or len(set(spec["libraries"])) != len(spec["libraries"]):
        raise ValueError("An exact, nonempty unique four-arm library selection is required")
    with ExitStack() as stack:
        writers = []
        for name, columns in zip(_NUMERIC_OUTPUTS, FIELDS):
            stream = stack.enter_context((Path(data) / name).open("w",encoding="utf-8",newline=""))
            writer = csv.writer(stream,delimiter="\t")
            writer.writerow(columns.split())
            writers.append(writer)
        for lib in spec["libraries"]:
            for condition,items,binding in _scope(spec, lib):
                _reduce_condition(spec, lib, condition, items, binding, writers)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", required=True)
    parser.add_argument("--numeric-view")
    args = parser.parse_args()
    ambient_run_numeric_worker(args.spec, view_root=args.numeric_view)
