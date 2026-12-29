"""Optional read-only import of completed parent recovery evidence.

Only an explicit prior_parent_recovery enables this adapter. Use physical
captures and the originating measurement generation, never prior assignments,
report totals alone, hashes or revision-specific validation runtimes.
"""
import csv
import gzip
import json
from pathlib import Path

from identity_initial_rules import ASSAYS, MEASURED, barcode_key, label


RULE_VERSION = 'numeric-nn-r25'

def _require(ok, detail):
    if not ok:
        raise ValueError(f"Cannot use prior parent recovery: {detail}")


def _file(path):
    _require(path.is_file() and path.resolve() == path, f"missing or redirected file {path}")
    return path


def _read(path):
    return json.loads(_file(path).read_text())


def _library(config, n):
    prior = config.get("prior_parent_recovery")
    if not prior:
        return None
    root = Path(prior).expanduser().resolve(strict=True)
    meta = _read(root / "reports/summary.json")
    libraries = _read(root / "owner.json")["affected_libraries"]
    _require(meta["status"] == "REQUIRED_COMPARISONS_ACCOUNTED_FOR"
             and meta["failures"] == meta["unverified"] == 0
             and len(set(libraries)) == len(libraries) == meta["checked"]["replay"]
             and all(type(i) is int and i > 0 for i in libraries),
             f"incomplete recovery in {root}")
    folder = root / f"lib{n}"
    if n not in libraries:
        _require(not (folder / "replay/verified_updates.tsv.gz").exists(),
                 f"unexpected recovery results for lib{n}")
        return None
    return folder


def _verified(folder, n):
    replay = folder / "replay"
    counts = _read(replay / "summary.json")["counts"]
    results = {}
    path = _file(replay / "verified_updates.tsv.gz")
    with gzip.open(path, "rt", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        _require(next(rows, None) == "library capture_barcode pair assay parent raw adjusted".split(),
                 f"invalid columns in {path}")
        for lib, cell, pair, assay, parent, raw, adjusted in rows:
            bc, gem = barcode_key(cell, n)
            donors = label(pair)
            key = cell, pair, assay, parent
            _require(lib == f"lib{n}" and assay in ASSAYS and key not in results
                     and cell == f"{bc}-{gem}" and pair == "+".join(donors)
                     and len(donors) == len(set(donors)) == 2 and parent in donors
                     and {raw, adjusted} <= MEASURED | {"UNINFORMATIVE"},
                     f"invalid or repeated lib{n} update {key}")
            results[key] = raw, adjusted
    _require(len(results) == counts["returned"] == counts["requested"] > 0
             and counts["remaining"] == 0, f"missing or deferred results in {path}")
    return results


def _native(config, folder, n, assay, expected):
    from identity_parent_scores import grade, sources

    base = folder / assay
    meta = _read(base / "summary.json")
    _require(meta["library"] == n and meta["assay"] == assay and meta["mode"] == "measure"
             and meta["production_modified"] is False and meta["deferred"] == 0
             and meta["requested"] == meta["measured"] == len(expected)
             and meta["model_rows"] == 2 * len(expected), f"inconsistent receipt in {base}")
    if not expected:
        return None
    score = Path(meta["score_path"])
    attempt = score.parent
    _require(attempt.parent == base and score.name == f"{assay}.tsv.gz",
             f"wrong score location for {base}")
    request = _read(attempt / "request.json")
    # The ledger and the measurement snapshot can have different releases.
    # Resolve both through the same reader as ordinary saved comparisons.
    generation, _, files = sources(config, n, assay)
    origin = Path(request["generation"]).resolve(strict=True)
    pinned = request["source_seal"]["replay_native_sources"][f"lib{n}"]["locations"][assay]
    _require(origin == Path(generation).resolve(strict=True)
             and Path(pinned).resolve(strict=True) == files[0].resolve(strict=True)
             and request["library"] == n and request["assay"] == assay
             and Path(request["directory"]) == attempt and request["pairs"] == len(expected),
             f"wrong source generation or request for {base} and {generation}")
    # Compare the actual two model outcomes, including ties and completed
    # low-information results. Do not silently discard a damaged import and
    # let it become a request for another expensive native measurement.
    _require(grade(_file(score), n, assay, set(expected)) == expected,
             f"recorded results differ from native evidence in {score}")
    return attempt


def lookup(config, n, wanted):
    """Return only explicitly requested missing contrasts for this library."""
    wanted = set(wanted)
    folder = _library(config, n) if wanted else None
    if folder is None:
        return {}
    results = _verified(folder, n)
    for assay in {k[2] for k in wanted}:
        _require(assay in ASSAYS, f"unrecognized assay {assay}")
        _native(config, folder, n, assay, {k: v for k, v in results.items() if k[2] == assay})
    return {k: results[k] for k in wanted & results.keys()}


def fit_sources(config, n, assay):
    """Expose prior endpoint fits for the native producer's exact profile checks."""
    _require(assay in ASSAYS, f"unrecognized assay {assay}")
    folder = _library(config, n)
    if folder is None:
        return []
    results = _verified(folder, n)
    attempt = _native(config, folder, n, assay, {k: v for k, v in results.items() if k[2] == assay})
    if attempt is None:
        return []
    return [_file(attempt / f"lib{n}.ambient_candidate_fits.tsv")]
