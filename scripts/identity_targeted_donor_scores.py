#!/usr/bin/env python3
"""Measure specific missing donor contrasts using saved pileups and fixed ambient backgrounds."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryFile

from atac_ambient import BALANCE_FIELDS, DEFAULT_MODEL, NATIVE_OPTIMIZER, model_version
from evidence_files import atomic_json, persistent_stamp, raw_digest
from final_identity_assessment import (AMBIENT_MODEL, MANIFEST_FIELDS, REFERENCE_MODEL,
                                       _native_locations, _replay_score_sources)
from identity_assay_evidence import _genotype_expectation_key
from identity_reconciliation_common import canonical_genotype, capture_barcode_key
from identity_release_receipts import RECEIPT
from identity_targeted_requests import SCOPE, library_request
from identity_replay_context import active as replay_active

METHOD = "fixed_background_targeted_pairwise_v1"
FIT_FIELDS = ("library", "barcode", "hypothesis_id", "donor_genotype", "contamination_fraction",
              "parental_fraction", "profile_id", "fit_status", "model_version", "parental_fraction_status")
MODELS = {"rna": "native_conditional_common_receiver_basis_v2", "atac": model_version(fixed=True)}


def fit_columns(assay):
    if assay == "rna":
        return FIT_FIELDS
    return tuple(dict.fromkeys((*FIT_FIELDS, *BALANCE_FIELDS, "native_fit_status", "log_likelihood",
                                "informative_fragments", "contamination_ci_low", "contamination_ci_high")))


def method(assay):
    return METHOD if assay == "rna" else "fixed_background_targeted_pairwise_atac_v5"


def expected_model(assay, profile, atac_mode=None):
    if assay == "atac" and atac_mode:
        return model_version(atac_mode, fixed=True)
    if assay == "atac" and profile.startswith(model_version("two-component") + "_"):
        return model_version("two-component", fixed=True)
    return MODELS[assay]


def current_fit(row, assay, profile, atac_mode=None):
    return (row["model_version"] == expected_model(assay, profile, atac_mode)
            and (assay == "rna" or (row.get("fit_method_version") == NATIVE_OPTIMIZER
                                    and set(BALANCE_FIELDS) <= row.keys())))


def _identity(request):
    if replay_active():
        return {key: request[key] for key in ("library", "assay", "generation", "keys")}
    return {key: request[key] for key in ("library", "receipt_sha256", "scope", "sha256", "assay")}


def _published(request, verify):
    folder = Path(request["directory"])
    if replay_active():
        assay = request["assay"]
        if assay not in MODELS:
            raise ValueError(f"Invalid measured assay: {assay}")
        path = folder / (assay + ".tsv.gz")
        # Row-level coverage is checked when these measurements are consumed.
        with path.open("rb"):
            pass
        if request.get("keys"):
            _require_requested_coverage(request, path)
        return {assay: (path, None)}
    receipt = json.loads((folder / "targeted_scores.json").read_bytes())
    if receipt["method"] != method(request["assay"]) or receipt["request"] != _identity(request):
        raise ValueError(f"Targeted scores belong to a different request: {folder}")
    members = receipt["products"]
    if request["assay"] not in MODELS or set(members) != {request["assay"]}:
        raise ValueError(f"Invalid measured assays: {folder}")
    result = {}
    for assay, product in members.items():
        path = folder / (assay + ".tsv.gz")
        if (persistent_stamp(path) != product["stamp"] and
                (not verify or raw_digest(path) != product["sha256"])):
            raise ValueError(f"Changed targeted donor scores: {path}")
        result[assay] = (path, product["sha256"])
    return result


def completed_targeted_scores(request, *, verify=False):
    try:
        _published(request, verify)
    except (OSError, ValueError, KeyError, TypeError, EOFError, csv.Error):
        return False
    return True


def targeted_score_paths(request):
    return _published(request, True)


def _require_requested_coverage(request, path):
    """A newly written result must contain every requested measured outcome.

    This inspects actual comparison identities, including inconclusive results;
    it does not consult hashes, timestamps, validation receipts or producer code.
    """
    from identity_direct_comparison import dosage_pair
    lib, assay = "lib" + str(request["library"]), request["assay"]
    expected = {}
    def freeze(value):
        return tuple(freeze(v) for v in value) if isinstance(value, (tuple, list)) else value
    for key in request["keys"]:
        if (len(key) != 8 or key[0] != request["library"] or key[3] != assay
                or set(key[6:]) != {REFERENCE_MODEL, AMBIENT_MODEL}):
            raise ValueError("Invalid requested comparison identity")
        expected[((key[2], key[1]), (freeze(key[4]), freeze(key[5])))] = set()
    with gzip.open(path, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (capture_barcode_key(row["barcode"], lib), dosage_pair(row["candidate_b"], row["candidate_a"]))
            model = row["expectation_model"]
            if (row["library"] != lib or row["assay"].lower() != assay or key not in expected
                    or model not in {REFERENCE_MODEL, AMBIENT_MODEL} or model in expected[key]):
                raise ValueError(f"Unexpected comparison identity in {path}")
            expected[key].add(model)
    if len(expected) != request["pairs"] or any(models != {REFERENCE_MODEL, AMBIENT_MODEL} for models in expected.values()):
        raise ValueError(f"Incomplete requested comparison outcomes: {path}")


def _source(request):
    lib = "lib" + str(request["library"])
    seal = Path(request["generation"]) / "aggregate" / RECEIPT
    trusted = replay_active()
    if not trusted and raw_digest(seal) != request["receipt_sha256"]:
        raise ValueError(f"Targeted request release changed: {seal}")
    record = request.get("source_seal") if trusted else None
    if record is None:
        record = json.loads(seal.read_bytes())
    source = _replay_score_sources(seal, record, [lib]).get(lib)
    if not source or (not trusted and not source.get("worker")):
        raise ValueError(f"{lib}: no saved native worker inputs under {request['generation']}")
    paths = _native_locations(lib, source)
    receipts = {p.parent.parent / "receipt.json" for p in paths.values()}
    if len(receipts) != 1:
        raise ValueError(f"{lib}: expected a shared fixed-profile assessment generation: {paths}")
    path, = receipts
    if not trusted and raw_digest(path) != source["worker"]:
        raise ValueError(f"Fixed-profile worker data differ from the published generation: {path}")
    worker = json.loads(path.read_bytes())
    mode = worker["sources"]["settings"]["mode"]
    allowed = {"rna": {"rna"}, "rna-atac": {"rna", "atac"}}
    if worker["spec"]["lib"] != lib or request["assay"] not in allowed.get(mode, set()):
        raise ValueError(f"{lib}: native measurements differ from the assessment assay configuration {mode!r}")
    return path, worker


def _manifest(request, dest):
    """Translate the exact listed comparisons to a native manifest, grouping only by physical cell."""
    lib = "lib" + str(request["library"])
    menus = {}
    with gzip.open(request["path"], "rt") as inp:
        for row in csv.DictReader(inp, delimiter="\t"):
            bc = row["barcode"]
            key = capture_barcode_key(bc, lib)
            if row["library"] != lib or key[1] is None:
                raise ValueError(f"Invalid barcode in donor request: {lib}/{bc}")
            # A and A+A have the same donor composition. Use one spelling per genotype
            # throughout a cell, including when multiple nominations share that donor.
            owner, spelling, edges = menus.setdefault(key, (bc, {}, {}))
            left, right = (canonical_genotype(row[name]) for name in ("reference", "rival"))
            lk, rk = _genotype_expectation_key(left), _genotype_expectation_key(right)
            pair = tuple(sorted((lk, rk)))
            if owner != bc or not lk or not rk or lk == rk or pair in edges:
                raise ValueError(f"Duplicate, equivalent or invalid requested contrast: {lib}/{bc}/{left}/{right}")
            edges[pair] = (spelling.setdefault(lk, left), spelling.setdefault(rk, right))
    expected = {}
    count = 0
    dest_tmp = dest.with_suffix(".tmp")
    with dest_tmp.open("w", newline="") as f:
        out = writer(f, [*MANIFEST_FIELDS, "targeted_donor_rivals"])
        out.writeheader()
        for key, (bc, spelling, edges) in menus.items():
            rivals = {g: [] for g in spelling.values()}
            for anchor, rival in edges.values():
                rivals[anchor].append(rival)
            original = next(iter(edges.values()))[0]
            expected[key] = (bc, set(edges.values()))
            count += len(edges)
            for g, others in rivals.items():
                out.writerow({"library": lib, "barcode": bc, "hypothesis_id": f"{lib}:{bc}:{g}",
                              "state_notation": g, "donor_genotype": g, "current_donor_genotype": original,
                              "final_donor_genotype": original, "candidate_origin": "TARGETED_DONOR_COMPARISON",
                              "biological_admissibility": "DIAGNOSTIC_ONLY", "candidate_scope_complete": "FALSE",
                              "targeted_donor_rivals": "|".join(others)})
    if len(expected) != request["cells"] or count != request["pairs"]:
        raise ValueError(f"{lib}: target manifest differs from the published request inventory")
    if dest.is_file() and (dest.read_bytes() == dest_tmp.read_bytes() if replay_active()
                          else raw_digest(dest) == raw_digest(dest_tmp)):
        dest_tmp.unlink()
    else:
        dest_tmp.replace(dest)
    say(request["assay"], f"{lib}: measuring {count:,} nominated donor contrasts for {len(expected):,} cells")
    return expected


def by_genotype(row):
    # Preserve the ordered spelling: the fitted fraction belongs to the first parent.
    return capture_barcode_key(row["barcode"], row["library"]), row["donor_genotype"]


def writer(handle, fields):
    return csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")


def say(assay, message):
    print(f"[{assay.upper()}] {message}", flush=True)


def saved_and_missing(manifest, old_fits, old_hash, assay, directory, library, profile_by_cell=None, atac_mode=None):
    wanted = {}
    with manifest.open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        fields = rows.fieldnames
        for row in rows:
            key = by_genotype(row)
            if row["library"] != library or key in wanted:
                raise ValueError(f"Wrong library or duplicate candidate in target manifest: {key}")
            wanted[key] = (row["barcode"], row["hypothesis_id"])
    saved = directory / "previous_fits.tsv"
    saved_keys, terminal = set(), {}
    # Authenticated calls can include multiple hypothesis IDs with the same donor.
    # Prefer a passing fit; an observed lack of information is also a reusable outcome.
    trusted = replay_active()
    original_digest = None if trusted else hashlib.sha256()
    def lines(handle):
        for chunk in handle:
            if original_digest is not None:
                original_digest.update(chunk)
            yield chunk.decode()
    sources = list(old_fits) if trusted and isinstance(old_fits, (list, tuple)) else [old_fits]
    def records():
        for source in sources:
            if trusted and (source is None or not Path(source).is_file()):
                continue
            with Path(source).open("rb") as handle:
                yield from csv.DictReader(lines(handle), delimiter="\t")
    with saved.open("w", newline="") as target:
        out = writer(target, fit_columns(assay))
        out.writeheader()
        for row in records():
            if row["library"] != library:
                raise ValueError(f"Unexpected library in {old_fits}")
            key = by_genotype(row)
            if key not in wanted or key in saved_keys or not current_fit(row, assay, row["profile_id"], atac_mode):
                continue
            if profile_by_cell is not None:
                profile = profile_by_cell.get(key[0], "unavailable")
                if row.get("profile_id") != profile:
                    continue
            if not row.get("parental_fraction_status"):
                continue
            row["barcode"], row["hypothesis_id"] = wanted[key]
            status = row["fit_status"].upper()
            if status == "PASS":
                out.writerow(row)
                saved_keys.add(key)
                terminal.pop(key, None)
            elif status.startswith(("UNIDENTIFIABLE", "NO_")) or status in {
                "WEAKLY_IDENTIFIED", "CAPTURE_KEY_UNRESOLVED", "CANDIDATE_OUTSIDE_PANEL",
                "CANDIDATE_OUTSIDE_REFERENCE_PANEL", "SELECTED_AMBIENT_FIT_UNAVAILABLE"
            }:
                terminal.setdefault(key, row)
        for key, row in terminal.items():
            out.writerow(row)
            saved_keys.add(key)
    if not trusted and original_digest.hexdigest() != old_hash:
        raise ValueError(f"Previously published fit data changed: {old_fits}")
    missing = directory / "missing_candidates.tsv"
    # Plain TSV is accepted by both fitters; identical retries have identical content.
    with manifest.open() as src, missing.open("w", newline="") as f:
        out = writer(f, fields)
        out.writeheader()
        for row in csv.DictReader(src, delimiter="\t"):
            if by_genotype(row) not in saved_keys:
                out.writerow(row)
    return wanted, len(saved_keys), saved, missing


def combine(directory, wanted, sources, assay, library):
    path = directory / f"{library}.ambient_candidate_fits.tsv"
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as f:
        out = writer(f, fit_columns(assay))
        out.writeheader()
        for source in sources:
            with source.open() as inp:
                for row in csv.DictReader(inp, delimiter="\t"):
                    match = wanted.pop(by_genotype(row), None)
                    if row["library"] != library or match != (row["barcode"], row["hypothesis_id"]):
                        raise ValueError(f"Unexpected or duplicate fitted candidate from {source}: {row['barcode']} {row['hypothesis_id']}")
                    out.writerow(row)
    if wanted:
        raise ValueError(f"Missing fitted outcomes for {len(wanted):,} candidates")
    tmp.replace(path)
    return path


def check_inputs(record, receipt_path, assay):
    from identity_file_checks import snapshot_files, verification_cache
    from identity_tail_receipts import evidence_paths
    spec, source = record["spec"], record["sources"]
    samples, sites, obs = map(Path, spec["assay_evidence"][assay])
    ends = list(map(Path, spec["endpoints"][assay]))
    profile = next(p for p in ends if p.name.endswith(".ambient_endpoint_profile.tsv"))
    state = next(p for p in ends if p.name.endswith(".ambient_selected_state.tsv"))
    prefix = str(samples).removesuffix(".samples")
    molecules = Path(prefix + ".pileup_molecules.tsv.gz")
    inputs = [samples, sites, obs, Path(str(obs) + ".capture_keys.tsv"), molecules, profile, state]
    if assay == "rna":
        ambient = str(profile).removesuffix(".ambient_endpoint_profile.tsv")
        inputs.extend(Path(ambient + suffix) for suffix in (".samples", ".counts", ".counts.capture_keys.tsv", ".condf"))
    else:
        ambient = spec["atac_library"]
        inputs.extend(evidence_paths(Path(ambient)))
    names = set(map(str, inputs))
    saved = source.get("files", {}) if replay_active() else source["files"]
    # Some optional inputs legitimately had no file at publication time.
    required = {str(p) for p in [samples, sites, obs, profile, state]}
    if replay_active():
        # Inspect only files actually consumed by this comparison. Historical
        # receipt coverage, hashes and timestamps do not authorize reuse.
        required_paths = [samples, sites, obs, profile, state]
        for path in required_paths:
            with Path(path).open("rb"):
                pass
        return samples, sites, obs, (molecules if molecules.is_file() else None), profile, state, ambient, {}
    if not all(saved.get(p) for p in required):
        raise ValueError(f"Incomplete source receipt for {assay}")
    if not names <= saved.keys():
        raise ValueError(f"Unrecorded {assay} evidence paths: {sorted(names - saved.keys())}")
    say(assay, "Checking published evidence metadata and fixed ambient background")
    cache = Path(spec["identity"]) / "timing/verified_file_generations.json"
    with verification_cache(cache):
        observed, stamps = snapshot_files(names, previous=saved, stamps=source.get("file_stamps"),
                                         legacy_before_ns=record.get("plan_time", 0), receipt=receipt_path)
    if any(value != saved[p] for p, value in observed.items()):
        raise ValueError(f"{assay} inputs differ from the completed assessment: {[p for p in names if observed[p] != saved[p]][:5]}")
    return samples, sites, obs, (molecules if saved.get(str(molecules)) else None), profile, state, ambient, stamps


def run(cmd):
    subprocess.run(list(map(str, cmd)), check=True)


def _publish_rows(native, output, lib, assay, expected):
    """Verify both directional outcomes for every requested pair and sort groups by barcode."""
    groups = {}
    tmp = output.with_suffix(".tmp")
    with TemporaryFile(dir=output.parent) as spool, gzip.open(native, "rb") as src:
        header = src.readline()
        cols = header.decode().rstrip("\r\n").split("\t")
        fields = [cols.index(f) for f in ("library", "barcode", "assay", "candidate_b", "candidate_a",
                                         "expectation_model")]
        def decode(line):
            row = line.rstrip(b"\r\n").split(b"\t")
            return tuple(row[i].decode() for i in fields)
        pairs_iter = ((line, decode(line)) for line in src)
        for bc, group in itertools.groupby(pairs_iter, key=lambda r: r[1][1]):
            key = capture_barcode_key(bc, lib)
            if key not in expected or expected[key][0] != bc or bc in groups:
                raise ValueError(f"Unexpected native barcode: {lib}/{assay}/{bc}")
            seen = set()
            block = bytearray()
            for line, (library, _, modality, anchor, rival, model) in group:
                if (library != lib or modality.lower() != assay or (anchor, rival) not in expected[key][1]
                        or model not in (REFERENCE_MODEL, AMBIENT_MODEL) or (anchor, rival, model) in seen):
                    raise ValueError(f"Unexpected native pair: {lib}/{bc}/{assay}/{anchor}/{rival}/{model}")
                seen.add((anchor, rival, model))
                block.extend(line)
            if len(seen) != 2 * len(expected[key][1]):
                raise ValueError(f"Incomplete raw or ambient-corrected native comparisons: {lib}/{assay}/{bc}")
            pos = spool.tell()
            spool.write(gzip.compress(block, compresslevel=1, mtime=0))
            groups[bc] = pos, spool.tell() - pos
        if len(groups) != len(expected):
            raise ValueError(f"Native comparison output omitted requested barcodes: {lib}/{assay}")
        with tmp.open("wb") as dest:
            dest.write(gzip.compress(header, compresslevel=1, mtime=0))
            for bc in sorted(groups):
                pos, count = groups[bc]
                spool.seek(pos)
                while count:
                    block = spool.read(min(count, 1 << 20))
                    if not block:
                        raise IOError(f"Could not copy complete validated rows: {lib}/{bc}")
                    dest.write(block)
                    count -= len(block)
    tmp.replace(output)


def _matches_file(path, product):
    if replay_active():
        return path.is_file()
    return path.is_file() and (persistent_stamp(path) == product["stamp"] or raw_digest(path) == product["sha256"])


def _product(path):
    if replay_active():
        return {"path": str(path), "provenance_verification": "skipped"}
    return {"stamp": persistent_stamp(path), "sha256": raw_digest(path)}


def _selected_profiles(state, library):
    """Read the selected biological background identity, without file signatures."""
    result = {}
    with Path(state).open() as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not {"barcode", "profile_id"} <= set(rows.fieldnames or ()):
            raise ValueError(f"Selected state lacks barcode/profile_id data: {state}")
        for row in rows:
            key = capture_barcode_key(row.get("capture_barcode") or row["barcode"], library)
            if key[1] is None:
                continue
            previous = result.setdefault(key, row["profile_id"])
            if previous != row["profile_id"]:
                raise ValueError(f"Conflicting selected background for {library}/{key}: {state}")
    return result


def score(request, receipt_path, worker, expected, manifest, assay, bin_dir, threads, memory_mb):
    work = Path(request["directory"])
    lib = "lib" + str(request["library"])
    output = work / (assay + ".tsv.gz")
    trusted = replay_active()
    signature = ({"method": method(assay), "assay": assay, "request": _identity(request)} if trusted else
                 {"method": method(assay), "manifest": raw_digest(manifest), "source": raw_digest(receipt_path),
                  "assay": assay, "request": _identity(request)})
    if assay == "atac":
        mode = worker["sources"]["settings"].get("atac_ambient_model", DEFAULT_MODEL)
        signature.update(atac_model=model_version(mode, fixed=True), optimizer=NATIVE_OPTIMIZER)
    samples, sites, obs, mol, profile, state, ambient, stamps = check_inputs(worker, receipt_path, assay)
    fits = work / f"{lib}.ambient_candidate_fits.tsv"
    fit_receipt = work / "fits.json"
    previous = json.loads(fit_receipt.read_bytes()) if not trusted and fit_receipt.is_file() else {}
    if not trusted and previous.get("inputs") == signature and _matches_file(fits, previous["product"]):
        say(assay, "Reusing matched and additional fixed-profile fits")
    else:
        member = f"{assay}/{lib}.ambient_candidate_fits.tsv"
        say(assay, "Matching saved fitted endpoints to the requested cells and donors")
        old_fits = receipt_path.parent / member
        if trusted:
            old_fits = [old_fits, fits, *(Path(p) for p in request.get("fit_sources", ()))]
        wanted, reused, saved, missing = saved_and_missing(manifest, old_fits,
                    worker.get("products", {}).get(member), assay, work, lib,
                    profile_by_cell=_selected_profiles(state, lib) if trusted or assay == "atac" else None,
                    atac_mode=mode if assay == "atac" else None)
        additional = len(wanted) - reused
        say(assay, f"Reusing {reused:,} fits; computing {additional:,} additional fixed-profile endpoints")
        parts = [saved]
        if additional:
            extra = work / "additional_fits.tsv"
            if assay == "rna":
                run([bin_dir / "tet_contam_estimate", "-o", ambient, "--selected-ambient-profile", profile,
                     "--selected-ambient-state", state, "--candidate-fits-out", extra, "-T", threads,
                     "--fit-selected-candidates", missing])
            else:
                recorded_id = Path(worker["spec"]["identity"])
                if (recorded_id / "atac" / f"{lib}.ambient_endpoint_profile.tsv" != profile or
                        recorded_id / "atac" / f"{lib}.ambient_selected_state.tsv" != state):
                    raise ValueError(f"{lib}: recorded ATAC profile and state do not match the fixed fitter inputs")
                helper = Path(__file__).resolve().with_name("atac_ambient.py") if trusted else bin_dir / "atac_ambient.py"
                command = [sys.executable, "-B", "-u", helper, "--fit-selected-candidates",
                           missing, "--root", ambient, "--identity-root", recorded_id,
                           "--output", extra, "--threads", threads, "--model", mode]
                if trusted:
                    command.extend(["--binary", bin_dir / "atac_ambient_model"])
                run(command)
            parts.append(extra)
        fits = combine(work, wanted, parts, assay, lib)
        _check_stamps(stamps)
        atomic_json(fit_receipt, {"inputs": signature, "product": _product(fits)})
    cache = work / "axis_cache"
    cache.mkdir(exist_ok=True)
    native = work / "axis.tsv.gz"
    settings = worker["sources"]["settings"]
    cmd = [bin_dir / "tetra_score_calls", "--final-call-axis-targeted-pairs", "--final-call-axis-output", native,
           "--candidate_manifest", manifest, "--samples", samples, "--pileup-sites", sites,
           "--pileup-observations", obs, "--candidate-axis-temp-dir", cache, "--libname", lib,
           "--modality", assay.upper(), "--threads", threads, "--final-call-axis-cache-prefix", cache / "evidence",
           "--final-call-axis-memory-mb", memory_mb, "--error_ref", .001 if assay == "rna" else settings["atac_error_ref"],
           "--error_alt", .001 if assay == "rna" else settings["atac_error_alt"], "--min_evidence", settings["min_evidence"],
           "--poor-fit-residual", settings["poor_fit"], "--final-call-axis-expectations", fits,
           "--final-call-axis-ambient-profile", profile, "--final-call-axis-ambient-state", state]
    if mol:
        cmd.extend(["--pileup-molecules", mol])
    say(assay, f"Measuring requested donor pairs from saved native evidence for {lib}")
    run(cmd)
    _check_stamps(stamps)
    _publish_rows(native, output, lib, assay, expected)
    return _product(output)


def _check_stamps(stamps):
    if replay_active():
        return
    for path, stamp in stamps.items():
        if (persistent_stamp(path) if Path(path).is_file() else None) != stamp:
            raise ValueError(f"Input changed while computing targeted donor scores: {path}")


def measure(request, bin_dir, threads, memory_mb):
    directory = Path(request["directory"])
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if completed_targeted_scores(request, verify=True):
            print("Reusing completed targeted donor measurements", flush=True)
            return
        path, worker = _source(request)
        assay = request["assay"]
        manifest = directory / "candidates.tsv"
        expected = _manifest(request, manifest)
        product = score(request, path, worker, expected, manifest, assay, bin_dir, threads, memory_mb)
        atomic_json(directory / "targeted_scores.json",
                    {"method": method(assay), "request": _identity(request),
                     "worker_sha256": None if replay_active() else raw_digest(path),
                     "provenance_verification": "skipped" if replay_active() else "verified",
                     "products": {assay: product}, "cells": len(expected),
                     "contrasts_per_assay": sum(len(pairs) for bc, pairs in expected.values())})
        print(f"Published targeted donor measurements: {directory}", flush=True)
        (directory / "axis.tsv.gz").unlink(missing_ok=True)
        shutil.rmtree(directory / "axis_cache", ignore_errors=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--identity-root", required=True, type=Path)
    parser.add_argument("--source-sha256", required=True)
    parser.add_argument("--scope", required=True, choices=[SCOPE])
    parser.add_argument("--assay", required=True, choices=sorted(MODELS))
    parser.add_argument("--library", required=True, type=int)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--memory-mb", type=int, required=True)
    args = parser.parse_args()
    if args.threads < 1 or args.memory_mb < 512:
        parser.error("--threads must be positive and --memory-mb must be at least 512")
    request = library_request(args.identity_root, args.source_sha256, args.scope, args.library, args.assay)
    if not request:
        parser.error("No targeted measurement was requested for this library")
    measure(request, Path(__file__).resolve().parent, args.threads, args.memory_mb)


if __name__ == "__main__":
    main()
