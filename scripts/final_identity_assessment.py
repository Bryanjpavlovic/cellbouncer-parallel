#!/usr/bin/env python3
"""Assess exported identities and adjudicate direct donor comparisons from saved evidence.

Reference endpoints are always A=competitor (0), B=actual final assignment (100).
Candidate ranking is ascending weighted mean within-assay common-site raw Brier.
The declared joint model weights each assay's site means, not molecule counts:
N=sum(weight*N_assay/W_assay), D=sum(weight*D_assay/W_assay),
W=sum(weight); axis=100*N/D. Sampling-adjusted fit never selects the winner.
"""
from __future__ import annotations

import argparse
import csv
import fcntl
import gzip
import hashlib
import itertools
import io
import json
import math
from multiprocessing import get_context
import os
import sqlite3
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing, contextmanager, ExitStack
from functools import lru_cache
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

from identity_reconciliation_common import canonical_genotype, capture_barcode_key, clean, parse_library_spec, identity_scores_cover_candidates
from evidence_files import atomic_json, persistent_stamp
from identity_replay_context import active as replay_active

REFERENCE_MODEL = "HARD_GT_REFERENCE"
PAIRED_AMBIENT_MODEL = "CALLED_CELL_AMBIENT_PAIRWISE_REFIT"
AMBIENT_MODEL = "CALLED_CELL_AMBIENT_CANDIDATE_REFIT"
JOINT_MODEL = "equal_assay_mean_site_brier_v1"
AMBIENT_JOINT_MODEL = "equal_assay_mean_site_brier_candidate_ambient_v1"
NATIVE_SCHEMA = "final_call_candidate_axis_v1"
SCHEMA = "final_identity_assessment_v1"
LEGAL = {"SINGLET_IDENTITY_CANDIDATE", "BIOLOGICAL_SINGLE_CELL_ALLOWED", "LEGAL", "ALLOWED"}
MANIFEST_FIELDS = [
    "library", "barcode", "hypothesis_id", "state_notation", "donor_genotype",
    "current_donor_genotype", "final_donor_genotype", "candidate_origin",
    "biological_admissibility", "candidate_scope_complete",
]
ASSESSMENT_FIELDS = [
    "assessment_final_assignment", "strongest_competitor", "assessment_status",
    "assessment_reason", "identity_limitations", "rna_candidate_axis",
    "atac_candidate_axis", "joint_candidate_axis", "joint_axis_model",
    "assessment_expectation_model", "rna_assay_weight", "atac_assay_weight",
    "rna_axis_N", "rna_axis_D", "rna_axis_W", "atac_axis_N", "atac_axis_D",
    "atac_axis_W", "joint_axis_N", "joint_axis_D", "joint_axis_W",
    "rna_assessment_status", "atac_assessment_status", "assessment_direction_conflict",
    "assessment_opposes_final", "candidate_scope_complete", "candidate_ranking_contract",
    "n_assessment_candidates", "n_ranked_alternatives", "strongest_competitor_near_tie",
    "fit_ranked_competitor", "nuclear_equivalent_candidates", "competitor_selection_basis",
    "rna_ambient_site_scope", "atac_ambient_site_scope",
    "rna_ambient_candidate_axis", "atac_ambient_candidate_axis",
    "rna_ambient_assessment_status", "atac_ambient_assessment_status",
    "rna_ambient_axis_N", "rna_ambient_axis_D", "rna_ambient_axis_W",
    "atac_ambient_axis_N", "atac_ambient_axis_D", "atac_ambient_axis_W",
    "joint_ambient_candidate_axis", "joint_ambient_axis_N", "joint_ambient_axis_D",
    "joint_ambient_axis_W", "joint_ambient_axis_model",
    "joint_ambient_assessment_status", "joint_ambient_assessment_reason", "joint_ambient_direction_conflict",
]
DETAIL_FIELDS = [
    "candidate_observed_brier_mean_common", "common_sites", "axis_N", "axis_D", "axis_W",
    "brier_margin_b_minus_a", "axis_margin_tolerance", "separation_out_of_100",
    "discriminating_sites", "discriminating_depth", "direction", "evidence_status",
    "candidate_a_observed_brier_mean", "candidate_a_expected_sampling_brier_mean",
    "candidate_a_excess_brier_mean", "candidate_b_observed_brier_mean",
    "candidate_b_expected_sampling_brier_mean", "candidate_b_excess_brier_mean",
    "drop_top_site_preserves_direction", "drop_top_five_sites_preserves_direction",
    "leave_one_fold_out_status", "raw_residual_threshold_flag", "molecule_status", "molecule_basis",
    "molecule_axis_position_raw", "ambient_extension_status",
]
AUDIT_FIELDS = [
    "library", "barcode", "assessment_final_assignment", "alternative_rank",
    "competitor", "selected_strongest_competitor", "rank_brier_mean",
    "ranking_assays", "candidate_scope_complete", "candidate_origin",
] + [f"{assay}_{field}" for assay in ("rna", "atac") for field in
     ("axis_status", "axis_position_raw", *DETAIL_FIELDS)]


def text(value):
    return "" if value is None else str(value).strip()


def number(value):
    try:
        value = float(value)
        return value if math.isfinite(value) else math.nan
    except (ValueError, TypeError):
        return math.nan


def fmt(value):
    value = number(value)
    return format(value, ".17g") if math.isfinite(value) else "NA"


def truth(value):
    return text(value).upper() in {"TRUE", "YES", "1"}


def genotype(value):
    return canonical_genotype(value) or text(value) or "NA"


def ambient_axis_status(row):
    """Apply the native separation contract at the fitted inputs' precision.

    Native fits are binary64 even when the scorer accumulates in long double.
    This also qualifies existing score tables during aggregate-only recovery;
    no expensive fit or per-cell scoring needs to be repeated. Raw statistics
    and the reference-selected rival remain available for auditing.
    """
    status = text(row.get("axis_status"))
    d, w = number(row.get("axis_D")), number(row.get("axis_W"))
    if (status == "AVAILABLE" and math.isfinite(d) and d >= 0
            and math.isfinite(w) and w > 0
            and d <= 64 * sys.float_info.epsilon * max(w, 1.0)):
        return "INSUFFICIENT_CANDIDATE_SEPARATION"
    return status


def open_text(path, mode="rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode, newline="", compresslevel=1)
    return open(path, mode, newline="")


def fields_of(path):
    with open_text(path) as handle:
        fields = csv.DictReader(handle, delimiter="\t").fieldnames
    if not fields or len(fields) != len(set(fields)):
        raise ValueError(f"Missing or duplicate TSV header: {path}")
    return fields


def rows_of(path):
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"Missing or duplicate TSV header: {path}")
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Malformed TSV row: {path}")
            yield row


@contextmanager
def writer(path, fields, *, preserve_identical=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.stem + f".tmp.{os.getpid()}" + path.suffix)
    try:
        with open_text(temporary, "wt") as handle:
            result = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                    lineterminator="\n", extrasaction="ignore")
            result.writeheader()
            yield result
        if preserve_identical and path.is_file():
            # The native scorer keys its scientific checkpoints on compressed
            # manifest bytes. Retain the exact historical gzip stream on an
            # identical CSV refresh, including streams written by older releases.
            try:
                with gzip.open(temporary, "rb") as new, gzip.open(path, "rb") as old:
                    while True:
                        part = new.read(1 << 20)
                        if part != old.read(1 << 20):
                            break
                        if not part:
                            return
            except (OSError, EOFError):
                pass
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()


@contextmanager
def owned_lock(root, scope=""):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    with open(root / (".final_identity_assessment" + ("." + scope if scope else "") + ".lock"), "a+") as handle:
        try:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"An assessment writer already owns {root}") from exc
        yield


def ledger_path(root):
    root = Path(root)
    direct = root / "identity_reconciliation_final_cells.tsv.gz"
    return direct if direct.is_file() else root / "aggregate" / direct.name


def assignment_rows(path, digest=None):
    """Read the four assessment fields while checking the full ledger row structure."""
    columns = ("library", "barcode", "final_assignment", "current_assignment")
    with ExitStack() as stack:
        if digest is None:
            source = stack.enter_context(open_text(path))
        else:
            raw = stack.enter_context(Path(path).open("rb"))
            class HashingReader(io.RawIOBase):
                def readable(self):
                    return True
                def readinto(self, buffer):
                    amount = raw.readinto(buffer)
                    if amount:
                        digest.update(memoryview(buffer)[:amount])
                    return amount
            stream = stack.enter_context(io.BufferedReader(HashingReader(),buffer_size=1<<20))
            if str(path).endswith(".gz"):
                stream = stack.enter_context(gzip.GzipFile(fileobj=stream,mode="rb"))
            source = stack.enter_context(io.TextIOWrapper(stream,newline=""))
        rows = csv.reader(source, delimiter="\t")
        header = next(rows, [])
        if not header or len(set(header)) != len(header):
            raise ValueError(f"Missing or duplicate TSV header: {path}")
        indices = [header.index(c) if c in header else None for c in columns]
        for row in rows:
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"Malformed TSV row: {path}")
            library, barcode, final, current = (row[i] if i is not None else "" for i in indices)
            library, barcode = text(library), text(barcode)
            if not library or not barcode:
                raise ValueError("Final ledger contains a blank cell key")
            yield library, barcode, final, current


def _ledger_generation(path):
    """Pin the public pointer and the checksum from the matching immutable release."""
    from identity_release_receipts import LEDGER, RECEIPT
    pinned = path.resolve(strict=True)
    expected = None
    receipt = pinned.parent / RECEIPT
    if pinned.name == LEDGER and receipt.is_file():
        expected = json.loads(receipt.read_bytes())["products"]["aggregate/" + LEDGER]
        if not isinstance(expected,str) or len(expected)!=64:
            raise ValueError(f"Invalid final ledger checksum in {receipt}")
    # Cluster clients may assign different device numbers to the same BeeGFS file.
    stamp = json.dumps([2, persistent_stamp(pinned), expected])
    return pinned, stamp, expected


def _open_current_index(cache, stamp):
    try:
        # Detect a replaced or edited derived database as well as a changed
        # ledger. Open only an immutable generation that its builder completed.
        if json.loads(Path(str(cache)+".ready.json").read_bytes()) != persistent_stamp(cache):
            return None
    except (OSError,ValueError):
        return None
    db = sqlite3.connect(cache.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    try:
        if db.execute("SELECT stamp FROM ledger").fetchone() == (stamp,):
            return db
    except sqlite3.DatabaseError:
        pass
    db.close()
    return None


class AssignmentIndexUnavailable(RuntimeError):
    """The compute planner must prepare the assignment index for this release."""


def _update_projection(projections, library, barcode, final, current):
    if library not in projections:
        projections[library] = hashlib.sha256()
    row = json.dumps([barcode,final,current],separators=(",", ":")).encode() + b"\n"
    projections[library].update(row)


def _assignment_cache(path, cache, fallback_index=None):
    cache = Path(cache)
    if cache.resolve() == path.resolve():
        raise ValueError("Ledger and assignment index require different paths")
    generation = _ledger_generation(path)
    db = _open_current_index(cache, generation[1])
    if db is not None:
        return db
    # A planning request may read an existing index. Creation reads the entire
    # ledger and belongs on a compute node, where later workers can share it.
    if fallback_index is not None:
        raise AssignmentIndexUnavailable(f"The final assignment index needs preparation for {path}")
    cache.parent.mkdir(parents=True, exist_ok=True)
    with open(str(cache) + ".lock", "a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        pinned, stamp, expected = _ledger_generation(path)
        db = _open_current_index(cache, stamp)
        if db is not None:
            return db
        with NamedTemporaryFile(dir=cache.parent, prefix=cache.name + ".", delete=False) as tmp:
            temporary = Path(tmp.name)
        try:
            raw_digest = hashlib.sha256()
            projections = {}
            def ordered_rows():
                for library, barcode, final, current in assignment_rows(pinned, raw_digest):
                    _update_projection(projections, library, barcode, final, current)
                    yield library,barcode,final,current
            with closing(sqlite3.connect(temporary)) as db:
                db.execute("PRAGMA journal_mode=OFF")
                db.execute("PRAGMA synchronous=OFF")
                db.execute("CREATE TABLE cells(library TEXT, barcode TEXT, final TEXT, current TEXT)")
                db.executemany("INSERT INTO cells VALUES (?,?,?,?)", ordered_rows())
                try:
                    db.execute("CREATE UNIQUE INDEX captures ON cells(library, barcode)")
                except sqlite3.IntegrityError as exc:
                    raise ValueError(f"Duplicate library/barcode in final ledger: {pinned}") from exc
                observed = raw_digest.hexdigest()
                if expected is not None and observed != expected:
                    raise ValueError(f"Final ledger differs from its released SHA-256: {pinned}")
                db.execute("CREATE TABLE ledger(stamp TEXT, sha256 TEXT)")
                db.execute("INSERT INTO ledger VALUES (?,?)", (stamp, observed))
                db.execute("CREATE TABLE projections(library TEXT PRIMARY KEY, sha256 TEXT)")
                db.executemany("INSERT INTO projections VALUES (?,?)",
                               ((lib,h.hexdigest()) for lib,h in projections.items()))
                db.commit()
            if _ledger_generation(path)[1] != stamp:
                raise RuntimeError(f"Final ledger changed while indexing: {path}")
            os.replace(temporary, cache)
            atomic_json(str(cache)+".ready.json", persistent_stamp(cache))
            return _open_current_index(cache, stamp)
        finally:
            temporary.unlink(missing_ok=True)


def assignment_projection(path, library, cache, fallback_index=None):
    try:
        index = _assignment_cache(Path(path), cache, fallback_index)
    except AssignmentIndexUnavailable:
        # An assessed publication has already seen these fields while writing
        # the ledger. Use that projection only for the exact released ledger.
        from identity_release_receipts import LEDGER, RECEIPT
        ledger = Path(path).resolve(strict=True)
        gather = ledger.with_name("final_identity_assessment_inputs.json")
        release = ledger.with_name(RECEIPT)
        if ledger.name == LEDGER and gather.is_file() and release.is_file():
            seal = json.loads(release.read_bytes())
            gathered = gather.read_bytes()
            if (seal.get("products", {}).get("aggregate/" + gather.name) == hashlib.sha256(gathered).hexdigest()
                    and Path(path).resolve(strict=True) == ledger):
                inputs = json.loads(gathered)
                projection = inputs.get("assignment_projections", {}).get(library)
                if (inputs.get("projection_ledger_stamp") == persistent_stamp(ledger)
                        and isinstance(projection, str) and len(projection) == 64
                        and all(c in "0123456789abcdef" for c in projection)):
                    return projection
        raise
    with closing(index) as db:
        found = db.execute("SELECT sha256 FROM projections WHERE library=?",(library,)).fetchone()
        if found is None:
            raise ValueError(f"Requested library absent from final ledger: {library}")
        return found[0]


def ledger_index(path, selected, cache=None):
    result = {library: {} for library in selected}
    all_libraries = set()
    def add(library, barcode, final, current):
        cells = result[library]
        if barcode in cells:
            raise ValueError(f"Duplicate final ledger key: {library}/{barcode}")
        cells[barcode] = {"final_assignment": genotype(final), "current_assignment": genotype(current)}
    if cache:
        with closing(_assignment_cache(Path(path), cache)) as db:
            all_libraries = {r[0] for r in db.execute("SELECT library FROM projections")}
            for library in result:
                for row in db.execute("SELECT library,barcode,final,current FROM cells "
                                      "WHERE library=? ORDER BY rowid", (library,)):
                    add(*row)
    else:
        for row in assignment_rows(path):
            all_libraries.add(row[0])
            if row[0] in result:
                add(*row)
    missing = set(selected) - all_libraries
    if missing:
        raise ValueError("Requested libraries absent from final ledger: " + ",".join(sorted(missing)))
    return result, sorted(all_libraries, key=lambda x: int(x.removeprefix("lib")))


def assessment_fit_source(manifest, original_menu, original_fits, prefix, profile, state, audited, estimator=None):
    """Use the native candidate-fit input signature and exact four-part candidate keys."""
    # When the two menus contain the same identities, retain the original
    # candidate order and common receiver basis for a required new fit.
    if not identity_scores_cover_candidates(manifest, original_menu, ()):
        return "assessment"
    if not audited:
        return "original"
    model = "native_conditional_common_receiver_basis_v2"
    signature = Path(str(original_fits) + ".parts") / "inputs.tsv"
    try:
        inputs = [str(original_menu), str(profile), str(state),
                  str(prefix) + ".condf", str(prefix) + ".samples", str(prefix) + ".counts"]
        from identity_tail_receipts import file_sha256
        executable = Path(estimator) if estimator else Path(__file__).with_name("tet_contam_estimate")
        expected = ["candidate_fit_content_v3", file_sha256(executable)]
        capture_map = Path(str(prefix) + ".counts.capture_keys.tsv")
        if os.path.lexists(capture_map):
            inputs.append(str(capture_map))
        expected.extend(f"{path}\t{file_sha256(path)}" for path in inputs)
        complete = signature.parent / "published.sha256"
        if (signature.read_text().splitlines() != expected
                or complete.read_text().splitlines() != [file_sha256(signature),file_sha256(original_fits)]):
            return "original"
    except (OSError, UnicodeError):
        return "original"
    if identity_scores_cover_candidates(manifest, original_fits, ("fit_status", "profile_id"),
                                        score_values={"model_version": model}):
        return "published"
    return "original"


def assessment_menu(library, barcode, group, state):
    """Produce the exact candidate manifest used by both native scoring and its reuse check."""
    menu = {}
    for row in group:
        if text(row.get("library")) != library:
            raise ValueError(f"Candidate library mismatch: {library}/{barcode}")
        donor = genotype(row.get("donor_genotype"))
        prior = menu.get(donor)
        if prior is None:
            menu[donor] = dict(row, donor_genotype=donor)
        else:
            prior["candidate_origin"] = ";".join(sorted(set(
                text(prior.get("candidate_origin")).replace(",", ";").split(";") +
                text(row.get("candidate_origin")).replace(",", ";").split(";"))))
            prior["candidate_scope_complete"] = "TRUE" if (
                truth(prior.get("candidate_scope_complete")) and truth(row.get("candidate_scope_complete"))) else "FALSE"
            if text(row.get("biological_admissibility")) in LEGAL:
                prior["biological_admissibility"] = row["biological_admissibility"]
    complete = bool(menu) and all(truth(row.get("candidate_scope_complete")) for row in menu.values())
    for role, donor in (("FINAL", state["final_assignment"]), ("CURRENT", state["current_assignment"])):
        if donor not in menu:
            complete = False
            menu[donor] = {"hypothesis_id": f"{library}:{barcode}:{role}",
                           "donor_genotype": donor, "candidate_origin": role + "_ASSIGNMENT_AUDIT",
                           "biological_admissibility": "AUDIT_COMPARISON_ONLY"}
    for donor, row in sorted(menu.items()):
        yield dict(row, library=library, barcode=barcode, state_notation=row.get("state_notation", donor),
                   current_donor_genotype=state["current_assignment"], final_donor_genotype=state["final_assignment"],
                   candidate_scope_complete="TRUE" if complete else "FALSE")


def prepare(args):
    libraries = [f"lib{n}" for n in parse_library_spec(args.libraries)]
    index, _ = ledger_index(ledger_path(args.final_root), libraries, getattr(args, "ledger_cache", None))
    output = Path(args.output_root)
    for library in libraries:
        with owned_lock(output, library):
            source = Path(args.candidate_root) / f"{library}.identity_candidates.tsv.gz"
            seen, count = set(), 0
            with writer(output / f"{library}.final_call_candidates.tsv.gz", MANIFEST_FIELDS,
                        preserve_identical=True) as out:
                for barcode, group in itertools.groupby(rows_of(source), lambda row: text(row.get("barcode"))):
                    if barcode not in index[library] or barcode in seen:
                        raise ValueError(f"Candidate cell is missing, repeated or outside final universe: {library}/{barcode}")
                    seen.add(barcode)
                    for row in assessment_menu(library, barcode, group, index[library][barcode]):
                        out.writerow(row)
                        count += 1
                for barcode in sorted(set(index[library]) - seen):
                    for row in assessment_menu(library, barcode, (), index[library][barcode]):
                        out.writerow(row)
                        count += 1
            print(f"Assessment prepare {library}: {len(index[library])} cells, {count} candidate rows", flush=True)
    return 0


@contextmanager
def _score_rows(path, expected_digest):
    """Authenticate the compressed file during the scan that reads its measurements."""
    path = Path(path)
    if replay_active() or not expected_digest:
        yield rows_of(path)
        return
    digest = hashlib.sha256()
    with path.open("rb") as raw:
        class MeasuredReader(io.RawIOBase):
            def readable(self):
                return True
            def readinto(self, buffer):
                size = raw.readinto(buffer)
                digest.update(memoryview(buffer)[:size])
                return size
        with io.BufferedReader(MeasuredReader(), buffer_size=1 << 20) as stream:
            with gzip.GzipFile(fileobj=stream) as zipped, io.TextIOWrapper(zipped, newline="") as decoded:
                yield csv.DictReader(decoded, delimiter="\t")
    if digest.hexdigest() != expected_digest:
        raise ValueError(f"Native scores differ from the signed assessment inputs: {path}")


def score_groups(path, library, assay, expected_digest=None):
    with _score_rows(path, expected_digest) as records:
        yield from _native_groups(records, path, library, assay)


def _native_groups(records, path, library, assay):
    trusted = replay_active()
    required = {"schema_version", "library", "barcode", "assay", "expectation_model",
                "donor_genotype", "final_donor_genotype", "candidate_scope_complete",
                "biological_admissibility", "candidate_observed_brier_mean_common",
                "common_sites", "candidate_a", "candidate_b", "axis_status",
                "axis_position_raw", "axis_N", "axis_D", "axis_W"}
    if trusted:
        required.discard("schema_version")
    missing = required - set(fields_of(path))
    if missing:
        raise ValueError(f"Native assessment fields missing: {path}: {sorted(missing)}")
    seen = set()
    for barcode, grouped in itertools.groupby(records, lambda r: text(r.get("barcode"))):
        if not barcode or barcode in seen:
            raise ValueError(f"Native score rows are not contiguous and unique by cell: {path}/{barcode}")
        seen.add(barcode)
        models = defaultdict(dict)
        for row in grouped:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Malformed native score row: {path}/{barcode}")
            if ((not trusted and row.get("schema_version") != NATIVE_SCHEMA)
                    or row.get("library") != library or row.get("assay", "").upper() != assay.upper()):
                raise ValueError(f"Native score schema/library/assay mismatch: {path}/{barcode}")
            model, donor = row.get("expectation_model"), genotype(row.get("donor_genotype"))
            if donor in models[model]:
                raise ValueError(f"Duplicate native candidate/model: {path}/{barcode}/{donor}")
            models[model][donor] = row
        if REFERENCE_MODEL not in models:
            raise ValueError(f"Missing hard-genotype reference rows: {path}/{barcode}")
        yield barcode, models


def assess_cell(library, barcode, final, models, weights, unavailable_assays=()):
    reference = {assay: value.get(REFERENCE_MODEL, {}) for assay, value in models.items()}
    if len(reference) == 2 and set(reference["rna"]) != set(reference["atac"]):
        raise ValueError(f"RNA/ATAC candidate universe differs: {library}/{barcode}")
    all_rows = [row for menu in reference.values() for row in menu.values()]
    for assay, candidates in reference.items():
        if final not in candidates:
            raise ValueError(f"Native final reference row is missing: {library}/{barcode}/{assay}")
        common_counts = {number(row.get("common_sites")) for row in candidates.values()
                         if math.isfinite(number(row.get("candidate_observed_brier_mean_common")))}
        if len(common_counts) > 1:
            raise ValueError(f"Candidate ranking uses different within-assay site sets: {library}/{barcode}/{assay}")
    for row in all_rows:
        if genotype(row.get("final_donor_genotype")) != final or genotype(row.get("candidate_b")) != final:
            raise ValueError(f"Scored final endpoint differs from ledger: {library}/{barcode}")
    complete = bool(all_rows) and all(truth(row.get("candidate_scope_complete")) for row in all_rows)
    menu = {donor for values in reference.values() for donor, row in values.items()
            if donor != final and row.get("biological_admissibility") in LEGAL}
    ranked = []
    for donor in menu:
        entries = {assay: rows[donor] for assay, rows in reference.items() if donor in rows}
        terms = [(assay, number(row.get("candidate_observed_brier_mean_common"))) for assay, row in entries.items()]
        terms = [(assay, value) for assay, value in terms if math.isfinite(value) and number(entries[assay].get("common_sites")) > 0]
        score = sum(weights[assay] * value for assay, value in terms) / sum(weights[assay] for assay, _ in terms) if terms else math.inf
        ranked.append((score, donor, entries, ";".join(assay for assay, _ in terms)))
    ranked.sort(key=lambda item: (item[0], item[1]))
    finite_ranked = [item for item in ranked if math.isfinite(item[0])]
    # A biological alternative can be inseparable from the retained identity
    # at the assayed nuclear sites. Preserve its fit rank and occupancy ambiguity.
    separated = [item for item in finite_ranked if any(
        row.get("axis_status") == "AVAILABLE" for row in item[2].values())]
    selected = next(iter(separated or finite_ranked), None)
    equivalent = [item[1] for item in finite_ranked if any(
        row.get("axis_status") == "INSUFFICIENT_CANDIDATE_SEPARATION" for row in item[2].values())
        and not any(row.get("axis_status") == "AVAILABLE" for row in item[2].values())]
    competitor = selected[1] if selected else "NA"
    result = {field: "NA" for field in ASSESSMENT_FIELDS}
    result.update(assessment_final_assignment=final, strongest_competitor=competitor,
        fit_ranked_competitor=finite_ranked[0][1] if finite_ranked else "NA",
        nuclear_equivalent_candidates=";".join(equivalent) or "NONE",
        competitor_selection_basis=("LOWEST_COMMON_SITE_BRIER_SEPARABLE_FROM_FINAL" if separated else
                                    "NO_SEPARABLE_RANKED_RIVAL" if finite_ranked else "NO_FINITE_RANKING"),
        joint_axis_model=JOINT_MODEL, joint_ambient_axis_model=AMBIENT_JOINT_MODEL, assessment_expectation_model=REFERENCE_MODEL,
        rna_assay_weight=fmt(weights["rna"]), atac_assay_weight=fmt(weights["atac"]),
        candidate_scope_complete="TRUE" if complete else "FALSE",
        candidate_ranking_contract="WEIGHTED_ASSAY_MEAN_COMMON_SITE_RAW_BRIER_ASCENDING_V1",
        n_assessment_candidates=str(len({r.get("donor_genotype") for r in all_rows})),
        n_ranked_alternatives=str(sum(math.isfinite(item[0]) for item in ranked)),
        assessment_direction_conflict="FALSE", assessment_opposes_final="FALSE",
        strongest_competitor_near_tie="FALSE")
    limitations, available, directions, joint_terms = [], [], {}, []
    ambient_terms, ambient_available, ambient_directions = [], [], set()
    if not complete:
        limitations.append("Candidate coverage is incomplete")
    if equivalent:
        limitations.append("Nuclear evidence does not distinguish these alternatives from the final identity: " + ", ".join(equivalent))
    if not selected:
        limitations.append("No eligible alternative has a finite common-site Brier ranking")
    elif set(final.split("+")) == set(competitor.split("+")) and len(final.split("+")) != len(competitor.split("+")):
        limitations.append("These nuclear genotypes cannot resolve ploidy or same-donor occupancy")
    comparable_ranks = separated or finite_ranked
    if len(comparable_ranks) > 1 and math.isclose(comparable_ranks[0][0], comparable_ranks[1][0], rel_tol=1e-12, abs_tol=1e-15):
        result["strongest_competitor_near_tie"] = "TRUE"
        limitations.append("The strongest alternatives have indistinguishable ranking fit")
    masks = {item[3] for item in ranked if math.isfinite(item[0])}
    if len(masks) > 1:
        limitations.append("Candidates have different assay availability; combined ranking is incomplete")
    for assay in ("rna", "atac"):
        row = selected[2].get(assay) if selected else None
        status = text(row.get("axis_status")) if row else (
            "MODEL_INPUT_UNAVAILABLE" if assay in unavailable_assays else
            "NOT_REQUESTED" if assay not in models else "NO_ELIGIBLE_ALTERNATIVE")
        result[assay + "_assessment_status"] = status
        if row:
            for suffix in ("N", "D", "W"):
                result[assay + "_axis_" + suffix] = fmt(row.get("axis_" + suffix))
            n, d, w = (number(row.get("axis_" + suffix)) for suffix in ("N", "D", "W"))
            axis = number(row.get("axis_position_raw"))
            if all(math.isfinite(v) for v in (n, d, w)) and d >= 0 and w > 0:
                joint_terms.append((weights[assay], n/w, d/w))
            if status == "AVAILABLE" and not (all(math.isfinite(v) for v in (n, d, w, axis)) and d > 0 and w > 0):
                raise ValueError(f"Native available axis has invalid statistics: {library}/{barcode}/{assay}")
            if status == "AVAILABLE":
                if not math.isclose(axis, 100*n/d, rel_tol=1e-10, abs_tol=1e-10):
                    raise ValueError(f"Native axis algebra mismatch: {library}/{barcode}/{assay}")
                result[assay + "_candidate_axis"] = fmt(axis)
                available.append(assay)
                directions[assay] = row.get("direction")
                if row.get("raw_residual_threshold_flag") == "BOTH_ABOVE_LEGACY_THRESHOLD":
                    limitations.append(assay.upper() + " both endpoint residuals exceed the configured legacy fit diagnostic threshold")
                if row.get("evidence_status") != "INFORMATIVE":
                    limitations.append(assay.upper() + " distinguishing evidence is limited")
                if row.get("leave_one_fold_out_preserves_direction") == "FALSE" or row.get("drop_top_site_preserves_direction") == "FALSE":
                    limitations.append(assay.upper() + " direction is sensitive to evidence removal")
            else:
                readable = {"INSUFFICIENT_CANDIDATE_SEPARATION": "cannot distinguish the two nuclear genotype expectations", "NO_COMMON_NUCLEAR_EVIDENCE": "has no usable common nuclear sites"}.get(status, "assessment is unavailable (" + status + ")")
                limitations.append(assay.upper() + " " + readable)
        elif assay in models:
            limitations.append(assay.upper() + " has no tested eligible alternative")
        elif assay in unavailable_assays:
            limitations.append(assay.upper() + " input evidence is unavailable; the assay assessment was not performed")
        else:
            limitations.append(assay.upper() + " assessment was not requested")
        ambient = models.get(assay, {}).get(AMBIENT_MODEL, {}).get(competitor)
        result[assay + "_ambient_site_scope"] = "ALL_MENU_COMMON_SITES" if ambient else "UNAVAILABLE"
        paired = models.get(assay, {}).get(PAIRED_AMBIENT_MODEL, {}).get(competitor)
        if paired and (not ambient or number(ambient.get("common_sites")) == 0):
            ambient = paired
            result[assay + "_ambient_site_scope"] = "CANDIDATE_AND_FINAL_COMMON_SITES"
        if ambient and (genotype(ambient.get("candidate_a")) != competitor or genotype(ambient.get("candidate_b")) != final):
            raise ValueError(f"Ambient and reference endpoints differ: {library}/{barcode}/{assay}")
        ambient_status = "MODEL_INPUT_UNAVAILABLE" if assay in unavailable_assays else "NOT_EMITTED"
        if ambient:
            extension_status = text(ambient.get("ambient_extension_status") or ambient.get("candidate_status"))
            ambient_status = (ambient_axis_status(ambient) if extension_status in {"", "NA", "AVAILABLE"}
                              else extension_status)
            for suffix in ("N", "D", "W"):
                result[assay + "_ambient_axis_" + suffix] = fmt(ambient.get("axis_" + suffix))
            an, ad, aw = (number(ambient.get("axis_" + suffix)) for suffix in ("N", "D", "W"))
            extension_available = extension_status in {"", "NA", "AVAILABLE"}
            # Validate an old AVAILABLE record before downgrading its numerical
            # separation. Conditioning must not conceal malformed statistics.
            if extension_available and ambient.get("axis_status") == "AVAILABLE":
                axis = number(ambient.get("axis_position_raw"))
                if not (all(math.isfinite(value) for value in (an, ad, aw, axis)) and ad > 0 and aw > 0
                        and math.isclose(axis, 100*an/ad, rel_tol=1e-10, abs_tol=1e-10)):
                    raise ValueError(f"Ambient native axis algebra mismatch: {library}/{barcode}/{assay}")
            if extension_available and ambient_status == "AVAILABLE":
                axis = number(ambient.get("axis_position_raw"))
                ambient_status = "AVAILABLE"
                ambient_terms.append((weights[assay], an/aw, ad/aw))
                ambient_available.append(assay)
                ambient_directions.add(ambient.get("direction"))
                result[assay + "_ambient_candidate_axis"] = fmt(axis)
            elif ambient_status == "INSUFFICIENT_CANDIDATE_SEPARATION":
                limitations.append(assay.upper() + " ambient-fitted endpoints have insufficient numerical separation; no ambient direction is assigned")
        result[assay + "_ambient_assessment_status"] = ambient_status
    if ambient_terms:
        an = sum(weight*value for weight, value, _ in ambient_terms)
        ad = sum(weight*value for weight, _, value in ambient_terms)
        aw = sum(weight for weight, _, _ in ambient_terms)
        result.update(joint_ambient_axis_N=fmt(an), joint_ambient_axis_D=fmt(ad),
                      joint_ambient_axis_W=fmt(aw), joint_ambient_candidate_axis=fmt(100*an/ad) if ad > 0 and ambient_available else "NA")
    result["joint_ambient_assessment_status"] = (
        "AVAILABLE" if len(ambient_available) == 2 else "PARTIAL" if ambient_available else "UNAVAILABLE")
    result["joint_ambient_assessment_reason"] = (
        "Candidate-refitted ambient expectations for the same reference-selected pair; sampling subtraction is not used"
        if len(ambient_available) == 2 else
        (ambient_available[0].upper() + " ambient-adjusted comparison only; the other assay is unavailable")
        if ambient_available else "No separable candidate-refitted ambient comparison is available")
    ambient_conflict = ambient_directions >= {"FINAL_SIDE", "COMPETITOR_SIDE"}
    result["joint_ambient_direction_conflict"] = "TRUE" if ambient_conflict else "FALSE"
    if ambient_conflict:
        result["joint_ambient_assessment_status"] = "PARTIAL"
        result["joint_ambient_assessment_reason"] += "; ambient-adjusted RNA and ATAC relative preferences oppose one another"
        limitations.append("Ambient-adjusted RNA and ATAC relative preferences oppose one another")
    if joint_terms:
        n = sum(weight*value for weight, value, _ in joint_terms)
        d = sum(weight*value for weight, _, value in joint_terms)
        w = sum(weight for weight, _, _ in joint_terms)
        result.update(joint_axis_N=fmt(n), joint_axis_D=fmt(d), joint_axis_W=fmt(w), joint_candidate_axis=fmt(100*n/d) if d > 0 and available else "NA")
    opposed = set(directions.values()) >= {"FINAL_SIDE", "COMPETITOR_SIDE"}
    if opposed:
        result["assessment_direction_conflict"] = "TRUE"
        limitations.append("RNA and ATAC relative preferences oppose one another; return this contrast for adjudication")
    if "COMPETITOR_SIDE" in directions.values():
        result["assessment_opposes_final"] = "TRUE"
        limitations.append("An assay fits the competitor better; this assessment does not apply a change")
    status = "AVAILABLE" if available and not limitations else "PARTIAL" if available else "UNAVAILABLE"
    result["assessment_status"] = status
    result["assessment_reason"] = (
        "Compared the exported final identity with its strongest tested alternative" if available else
        "No comparative axis is available for the strongest tested alternative")
    result["identity_limitations"] = "; ".join(dict.fromkeys(limitations)) or "NONE"
    audit = []
    recorded = list(enumerate(ranked[:3], 1))
    if selected and selected not in ranked[:3]:
        recorded.append((ranked.index(selected) + 1, selected))
    for rank, (score, donor, entries, assays) in recorded:
        item = dict(library=library, barcode=barcode, assessment_final_assignment=final,
            alternative_rank=str(rank) if math.isfinite(score) else "NA", competitor=donor, selected_strongest_competitor="TRUE" if donor == competitor else "FALSE",
            rank_brier_mean=fmt(score), ranking_assays=assays or "NONE",
            candidate_scope_complete=result["candidate_scope_complete"],
            candidate_origin=";".join(sorted({text(row.get("candidate_origin")) for row in entries.values()})))
        for assay, row in entries.items():
            for field in ("axis_status", "axis_position_raw", *DETAIL_FIELDS):
                item[assay + "_" + field] = row.get(field, "NA")
        audit.append(item)
    return result, audit


def _paired_scores(library, paths, digests=None):
    streams = {assay: iter(score_groups(path, library, assay, (digests or {}).get(assay)))
               for assay, path in paths.items()}
    while streams:
        chunks = {assay: next(stream, None) for assay, stream in streams.items()}
        if all(value is None for value in chunks.values()):
            return
        if any(value is None for value in chunks.values()) or len({value[0] for value in chunks.values()}) != 1:
            raise ValueError(f"RNA/ATAC native cell order or accounting differs: {library}")
        yield next(iter(chunks.values()))[0], {assay: value[1] for assay, value in chunks.items()}


def _receipt_version(path, expected, store):
    """Locate the generation recorded in a gather even if its public alias moved."""
    if path is not None and path.is_file():
        data = path.read_bytes()
        if replay_active() or hashlib.sha256(data).hexdigest() == expected:
            return path.resolve(), json.loads(data)
    if replay_active():
        raise FileNotFoundError(f"Saved assessment source index is unavailable: {path or store}")
    for candidate in store.glob("*/aggregate/identity_release_receipt.json"):
        if candidate.parent.parent.name == "current":
            continue
        data = candidate.read_bytes()
        if hashlib.sha256(data).hexdigest() == expected:
            return candidate, json.loads(data)
    raise ValueError(f"Assessment predecessor {expected} is unavailable under {store}")


def _native_locations(lib, source):
    """Resolve each expected score table in the recorded worker or by its exact signed bytes."""
    locations, scores = source["locations"], source["scores"]
    if replay_active():
        paths = {assay: Path(path).resolve(strict=True) for assay, path in locations.items() if path}
        for path in paths.values():
            if not path.is_file():
                raise FileNotFoundError(f"Saved native score table is unavailable: {path}")
        return paths
    worker_digest = source.get("worker")
    if worker_digest and locations:
        sample = Path(next(iter(locations.values())))
        store = (sample.parent.parent.parent if sample.parent.parent.name.startswith("scores-")
                 else sample.parent.parent / ".releases" / lib)
        candidates = [store/"current"/"receipt.json", *store.glob("scores-*/receipt.json")]
        for record in candidates:
            if not record.is_file():
                continue
            data = record.read_bytes()
            if hashlib.sha256(data).hexdigest() != worker_digest:
                continue
            worker = json.loads(data)
            if worker["spec"]["lib"] != lib:
                raise ValueError(f"Assessment worker capture mismatch: {record}")
            paths = {}
            for assay, sha in scores.items():
                member = f"{assay}/{lib}.final_call_axis_scores.tsv.gz"
                if member not in worker["products"] or worker["products"][member] != sha:
                    raise ValueError(f"Assessment worker and gather disagree on {lib} {assay}")
                if sha:
                    paths[assay] = record.resolve().parent / member
            return paths
    # Older standalone assessments can lack a worker pin. The gather still
    # binds the content of each score file, including when a location is a link.
    return {assay: Path(locations[assay]).resolve(strict=True) for assay, sha in scores.items() if sha}


def _replay_score_sources(receipt_path, seal, libraries):
    if replay_active():
        from identity_saved_sources import resolve_score_sources
        return resolve_score_sources(receipt_path, seal, libraries)
    wanted, found, visited = set(libraries), {}, set()
    while wanted-set(found):
        receipt_path = receipt_path.resolve()
        if receipt_path in visited:
            raise ValueError(f"Cyclic assessment receipt chain: {receipt_path}")
        visited.add(receipt_path)
        gather_name = "final_identity_assessment_inputs.json"
        digest = seal["products"].get("aggregate/" + gather_name)
        if not digest and not replay_active():
            break
        gather_path = receipt_path.parent / gather_name
        if replay_active() and not gather_path.is_file():
            break
        payload = gather_path.read_bytes()
        if not replay_active() and hashlib.sha256(payload).hexdigest() != digest:
            raise ValueError(f"Assessment gather differs from release receipt: {receipt_path}")
        gather = json.loads(payload)
        for lib in wanted-set(found):
            source = gather.get("direct_score_sources", {}).get(lib)
            if source is None and lib in gather.get("scores", {}):
                source = {"locations": gather["locations"][lib], "scores": gather["scores"][lib],
                          "worker": gather.get("workers", {}).get(lib)}
            if source is not None:
                found[lib] = source
        if not wanted-set(found):
            break
        parent_path = gather.get("source_receipt")
        if parent_path:
            previous = Path(parent_path)
            expected = gather["source_receipt_sha256"]
            store = previous.resolve().parent.parent.parent if previous.is_file() else previous.parent.parent.parent
        elif seal["source"].get("replayed_from_receipt_sha256"):
            previous = None
            expected = seal["source"]["replayed_from_receipt_sha256"]
            store = receipt_path.parent.parent.parent
        else:
            break
        receipt_path, seal = _receipt_version(previous, expected, store)
    return found


def _candidate_audit(source, library):
    name = f"{library}.identity_candidate_audit.tsv.gz"
    paths = [Path(p) for p, sha in source["files"].items() if (sha or replay_active()) and Path(p).name == name]
    if len(paths) > 1:
        raise ValueError(f"{library}: multiple authenticated candidate audits")
    return paths[0] if paths else None


@lru_cache(maxsize=1024)
def _target_vote(direction, stable, measured, reason, qualified):
    return direction, stable, measured, reason, qualified


def _targeted_votes(requests, library, source, *, review=None):
    """Authenticate both assays and retain just per-pair votes and failure reasons in memory."""
    if not requests:
        return {}
    trusted = replay_active()
    from identity_direct_comparison import axis_direction_and_fit, dosage_pair, _parent_contrast
    from identity_assay_evidence import _genotype_expectation_key
    from identity_targeted_donor_scores import targeted_score_paths
    expected_assays = (set(source["locations"]) if trusted else
                       {a for a, sha in source["scores"].items() if sha})
    items = list(requests.values()) if isinstance(requests, dict) else requests
    if {r["assay"] for r in items} - expected_assays:
        raise ValueError(f"{library}: targeted measurements differ from the signed assessment assays")
    cells = {}
    module = sys.modules[__name__]
    for request in items:
        assay = request["assay"]
        receipt = ({} if trusted else
                   json.loads((Path(request["directory"]) / "targeted_scores.json").read_bytes()))
        if not trusted and source.get("worker") and receipt["worker_sha256"] != source["worker"]:
            raise ValueError(f"{library}: targeted {assay} measurement uses a different native assessment")
        paths = targeted_score_paths(request)
        if set(paths) != {assay}:
            raise ValueError(f"{library}: targeted {assay} measurement receipt has mismatched modalities")
        path, sha = paths[assay]
        seen = set()
        with _score_rows(path, sha) as records:
            for barcode, rows in itertools.groupby(records, key=lambda r: r["barcode"]):
                key = capture_barcode_key(barcode, library)
                if key in seen or key[1] is None:
                    raise ValueError(f"{library}: invalid or duplicate targeted score barcode {barcode}")
                seen.add(key)
                votes = cells.setdefault(key, {})
                current = {}
                for row in rows:
                    model = row["expectation_model"]
                    ambient = model == AMBIENT_MODEL
                    rival = canonical_genotype(row["candidate_a"])
                    ref = canonical_genotype(row["candidate_b"])
                    if ((not trusted and row["schema_version"] != NATIVE_SCHEMA) or row["library"] != library
                            or row["assay"].lower() != assay or model not in (REFERENCE_MODEL, AMBIENT_MODEL)
                            or canonical_genotype(row["donor_genotype"]) != rival
                            or canonical_genotype(row["final_donor_genotype"]) != ref
                            or not clean(row["evidence_status"]) or not clean(row["axis_status"])):
                        raise ValueError(f"{library}/{barcode}: mismatched targeted {assay} score schema or endpoints")
                    edge = dosage_pair(ref, rival)
                    entry = current.setdefault(edge, {})
                    if ambient in entry:
                        raise ValueError(f"{library}/{barcode}: duplicate targeted comparison {ref}/{rival}/{model}")
                    result = axis_direction_and_fit(module, row, ambient=ambient)
                    direction, stable, measured, reason, qualified = result["assignment"]
                    if review is not None and _parent_contrast(ref, rival):
                        observations = review.setdefault(key, {}).setdefault(edge, {}).setdefault((assay, ambient), [])
                        record = (result["evidence"], result["fit"], _genotype_expectation_key(ref) == edge[0])
                        if record not in observations:
                            observations.append(record)
                    if _genotype_expectation_key(ref) != edge[0]:
                        direction = -direction
                    entry[ambient] = _target_vote(direction, stable, measured, reason, qualified)
                for edge, pair in current.items():
                    if set(pair) != {False, True}:
                        raise ValueError(f"{library}/{barcode}: missing raw or ambient targeted outcome for {edge}")
                    assays = votes.setdefault(edge, {})
                    observed = (pair[False], pair[True])
                    if assay in assays and assays[assay][0] != observed:
                        raise ValueError(f"{library}/{barcode}: conflicting immutable {assay} measurements for {edge}")
                    inherited = request.get("inherited", False)
                    assays[assay] = (observed, inherited and assays.get(assay, (None, True))[1])
        if len(seen) != request["cells"]:
            raise ValueError(f"{library}: targeted scores do not cover the requested cells across assays")
    return cells


def _signed_assignments(aggregate, seal, library):
    name = f"final_assignments/{library}.reconciled.assignments"
    digest = seal["products"].get(name)
    path = Path(aggregate).parent / name
    return (path, digest) if (path.is_file() if replay_active() else digest) else None


def _has_native_scores(source):
    return bool(source and (any(source.get("locations", {}).values()) if replay_active()
                            else any(source.get("scores", {}).values())))


def _replay_equivalent_score_anchor(models, retained):
    """Recover a saved axis anchor only when its genotype expectation is unchanged.

    A publication can clear its assessment after spelling a homotypic donor as
    a singlet. The saved per-assay rows still name the actual scoring anchor.
    Do not rewrite those endpoints or admit rows from a different composition.
    The regular direct-evidence reader retains all row and evidence checks.
    """
    from identity_assay_evidence import _genotype_expectation_key
    retained = canonical_genotype(retained)
    if not retained:
        return None
    anchors = set()
    for assay, tables in models.items():
        if assay not in {"rna", "atac"} or REFERENCE_MODEL not in tables:
            return None
        for model, records in tables.items():
            if model not in {REFERENCE_MODEL, AMBIENT_MODEL, PAIRED_AMBIENT_MODEL}:
                continue
            for row in records.values():
                left = canonical_genotype(row.get("candidate_b"))
                right = canonical_genotype(row.get("final_donor_genotype"))
                if not left or left != right:
                    return None
                anchors.add(left)
    if len(anchors) != 1:
        return None
    anchor = next(iter(anchors))
    key = _genotype_expectation_key(anchor)
    return anchor if key and key == _genotype_expectation_key(retained) else None


def _direct_for_library(task):
    from identity_assay_evidence import release_pair_votes
    from identity_direct_comparison import DIRECT_FIELDS, direct_evidence
    library, source, assessment, decisions, audit, *options, dest = task
    requests, already_assessed, *policy = options if options else (None, False)
    if replay_active():
        already_assessed = False
    request_pair, require_complete, published, *extra = policy or (None, False, None)
    copy_input = extra[0] if extra else None
    incumbents = {}
    if published and (not already_assessed or requests):
        from evidence_files import raw_digest
        from validate_identity_reconciliation import read_exported_assignments
        path, expected_sha = published
        before = None if replay_active() else persistent_stamp(path)
        if not replay_active() and raw_digest(path) != expected_sha:
            raise ValueError(f"{library}: published incumbent assignments differ from the release receipt")
        incumbents = read_exported_assignments(path)
        if not replay_active() and persistent_stamp(path) != before:
            raise ValueError(f"{library}: published incumbent assignments changed during the read")
    target_review = {} if requests and request_pair is None else None
    targeted = _targeted_votes(requests, library, source, review=target_review)
    copy_measurements = {}
    copy_manifest = None
    if copy_input and request_pair is None:
        from identity_copy_controls import defer_native_copy_controls, read_control_targets, _eligible
        copy_manifest = read_control_targets(library, copy_input[0])

    def has_measurements(barcode):
        return capture_barcode_key(barcode, library) in targeted

    def comparisons(barcode, provider, retained):
        from identity_assay_evidence import _genotype_expectation_key
        rows = targeted.pop(capture_barcode_key(barcode, library), {})
        scope = {_genotype_expectation_key(name) for name in (retained, *getattr(provider, "nomination_sources", ()))}
        result = {}
        for edge, assays in rows.items():
            for assay, (vote, inherited) in assays.items():
                # Earlier incumbent comparisons remain in their source publication.
                if inherited and not scope.issuperset(edge):
                    continue
                result.setdefault(edge, {})[assay] = vote
        return result
    eligible, native_only, result, seen = {}, {}, {}, set()
    if source is None and not set(DIRECT_FIELDS) <= set(fields_of(assessment)):
        raise ValueError(f"Published direct evidence columns are missing: {assessment}")
    for row in rows_of(assessment):
        barcode = row["barcode"]
        if row["library"] != library or barcode in seen:
            raise ValueError(f"Misplaced or duplicate assessment row in {assessment}")
        seen.add(barcode)
        if source is None or (already_assessed and not has_measurements(barcode)):
            # Already adjudicated under the same method. The original pair
            # remains evidence even for a decision that changed its endpoint.
            result[barcode] = {key: row[key] for key in DIRECT_FIELDS}
            if require_complete and "ABSENT_NOMINATED_COMPARISON" in clean(row["direct_comparison_warning"]).split("|"):
                raise ValueError(f"{library}/{barcode}: saved assessment still lacks a nominated comparison")
        else:
            reference = canonical_genotype(row.get("assessment_final_assignment"))
            retained = incumbents.get(barcode) if published and (not already_assessed or requests) else reference
            if (require_complete or request_pair or incumbents) and not retained:
                raise ValueError(f"{library}/{barcode}: no authenticated current donor for a published assessment row")
            previous_reference = canonical_genotype(row.get("direct_score_reference"))
            previously_tested = bool(clean(row.get("direct_comparison_tested")))
            native_only_before = "NATIVE_ADJUSTED_COMPARISONS_ONLY" in clean(row.get("direct_comparison_warning")).split("|")
            if previous_reference and previously_tested and not native_only_before:
                # Changing the released assignment clears its Brier summary.
                # The signed comparison still names the actual score-table anchor.
                if not _has_native_scores(source):
                    raise ValueError(f"{library}/{barcode}: signed source scores missing for prior donor comparison")
                eligible[barcode] = previous_reference, retained or previous_reference
            elif not reference:
                if retained:
                    native_only[barcode] = retained
                continue
            elif number(row.get("n_assessment_candidates")) > 0 and _has_native_scores(source):
                eligible[barcode] = reference, retained or reference
            elif audit is not None or require_complete or request_pair is not None:
                # An invalidated Brier comparison no longer measures the new
                # endpoint. The current ledger-bound endpoint can still be
                # compared using the current audited native genotype menu.
                native_only[barcode] = retained or reference
            elif previously_tested:
                raise ValueError(f"{library}/{barcode}: candidate audit missing for prior native donor comparison")
    if incumbents and seen != incumbents.keys():
        raise ValueError(f"{library}: published donor and assessment cell universes disagree")
    reuse_native = bool(replay_active() and native_only and _has_native_scores(source))
    paths = _native_locations(library, source) if eligible or reuse_native else {}
    native_only_count = len(native_only)
    if paths or native_only:
        votes = release_pair_votes(decisions, library, candidate_audit=audit)
        def compute(barcode, reference, retained, models):
            provider = votes(barcode)
            if copy_manifest is not None:
                defer_native_copy_controls(provider, barcode, library, retained, copy_manifest)
            if request_pair and not hasattr(provider, "nomination_sources"):
                raise ValueError(f"{library}/{barcode}: archived selection does not identify per-assay nominees")
            measured_pairs = comparisons(barcode, provider, retained)
            outcome = direct_evidence(library, barcode, reference, models, pair_votes=provider,
                                      targeted=measured_pairs, request_pair=request_pair, retained=retained,
                                      inventory_only=request_pair is not None,
                                      targeted_review=target_review.pop(capture_barcode_key(barcode, library), None)
                                      if target_review else None)
            if request_pair is None:
                if require_complete and "ABSENT_NOMINATED_COMPARISON" in outcome["direct_comparison_warning"].split("|"):
                    pairs = json.loads(outcome["direct_comparison_trace"])["pairs"]
                    detail = ", ".join(f"{pair['left']} vs {pair['right']} ({'/'.join(sorted(pair['assays']))})"
                                       for pair in pairs)
                    raise ValueError(f"{library}/{barcode}: missing an exact nominated comparison after measurement: "
                                     f"{detail}; inventory incumbent={retained}, score reference={reference}")
                if copy_manifest is not None and measured_pairs and _eligible(outcome):
                    copy_measurements[capture_barcode_key(barcode, library)] = measured_pairs
                result[barcode] = outcome

        if not reuse_native:
            for barcode, reference in native_only.items():
                compute(barcode, reference, reference, {})
        for barcode, models in _paired_scores(library, paths, None if replay_active() else source["scores"]):
            endpoints = eligible.pop(barcode, None)
            if endpoints is not None:
                compute(barcode, *endpoints, models)
            elif reuse_native and barcode in native_only:
                retained = native_only.pop(barcode)
                anchor = _replay_equivalent_score_anchor(models, retained)
                if anchor:
                    native_only_count -= 1
                compute(barcode, anchor or retained, retained, models if anchor else {})
        if reuse_native:
            for barcode, reference in native_only.items():
                compute(barcode, reference, reference, {})
        if eligible:
            raise ValueError(f"{library}: {len(eligible)} assessed cells missing from signed score tables")
    if targeted:
        raise ValueError(f"{library}: {len(targeted)} measured cells could not be joined to the signed donor assessments")
    if request_pair is not None:
        print(f"Checked nominated donor comparison coverage for {len(seen):,} assessment cells in {library}", flush=True)
        return
    if copy_input:
        from identity_copy_controls import apply_archived_copy_controls
        for barcode, record in result.items():
            record.update(library=library, barcode=barcode)
        spec, active_source = copy_input
        apply_archived_copy_controls(result.values(), library, decisions, spec, active_source, audit, copy_measurements,
                                     copy_manifest)
    detail = (f", {native_only_count:,} using only the audited fitted comparisons" if native_only_count else "")
    print(f"Direct donor comparisons {library}: {len(result):,} cells{detail}", flush=True)
    if dest is not None:
        with writer(dest / (library + ".tsv.gz"), ["barcode", *DIRECT_FIELDS]) as out:
            out.writerows(dict(record, barcode=barcode) for barcode, record in result.items())
        return library
    return result


def discover_library_comparisons(identity_root, generation, seal, library, request_pair, prior_requests=()):
    """Verify one published capture and emit only absent, decision-relevant nominated pairs."""
    library = "lib" + str(int(str(library).removeprefix("lib")))
    aggregate = Path(generation) / "aggregate"
    marker = aggregate / "identity_release_receipt.json"
    if not replay_active() and json.loads(marker.read_bytes()) != seal:
        raise ValueError(f"Release changed during donor pair discovery: {marker}")
    source = _replay_score_sources(marker, seal, [library]).get(library)
    name = library + ".final_identity_assessment.tsv.gz"
    if not source or (not (aggregate / name).is_file() if replay_active() else "aggregate/" + name not in seal["products"]):
        raise ValueError(f"{library}: cannot locate the signed assessment for nominated comparisons")
    decisions = Path(seal["source"]["decisions"])
    audit = _candidate_audit(seal["source"], library)
    from identity_release_receipts import _verify_files
    evidence = [decisions / "reconciliation_manifest.json", decisions / f"{library}.reconciled_cells.tsv.gz"]
    if audit is not None:
        evidence.append(audit)
    if replay_active():
        for path in (*evidence, aggregate / name):
            if not path.is_file():
                raise FileNotFoundError(f"Saved replay data is unavailable: {path}")
    else:
        _verify_files({str(p): seal["source"]["files"][str(p)] for p in evidence},
                      marker, seal.get("source_stamps"))
        _verify_files({str(aggregate / name): seal["products"]["aggregate/" + name]},
                      marker, seal.get("product_stamps"))
    assignments = _signed_assignments(aggregate, seal, library)
    if not assignments:
        raise ValueError(f"{library}: nomination inventory requires signed incumbent assignments")
    _direct_for_library((library, source, aggregate / name, decisions, audit,
                         prior_requests, False, request_pair, False, assignments, None))


class replay_direct_evidence:
    """Read each retained native library once, on the worker under its release lock."""
    def __init__(self, aggregate, *, target_scope=None, target_root=None, copy_controls=None, previous_copy_libraries=(),
                 extra_requests=None, source_seal=None):
        aggregate = Path(aggregate)
        if replay_active():
            self._init_saved(aggregate, target_root, copy_controls, extra_requests, source_seal)
            return
        if extra_requests is not None or source_seal is not None:
            raise ValueError("Explicit saved replay inputs require the replay context")
        marker = (aggregate / "identity_release_receipt.json").resolve(strict=True)
        raw = marker.read_bytes()
        seal = json.loads(raw)
        libraries = ["lib" + str(n) for n in seal["source"]["libraries"]]
        copy_controls = copy_controls or {}
        copy_libraries = {lib for lib in libraries if lib in copy_controls}
        active_copy_sources = _replay_score_sources(marker, seal, copy_libraries) if copy_libraries else {}
        missing = copy_libraries - active_copy_sources.keys()
        if missing:
            raise ValueError(f"No signed active assessment worker for requested copy controls: {sorted(missing)}")
        refresh_direct = copy_libraries | (set(libraries) & set(previous_copy_libraries))
        requests = {}
        inventory_generation = None
        inventory_seal = None
        if target_scope:
            from identity_targeted_requests import (current_inventory, inherited_requests, library_requests,
                                                   published_inventory_generation)
            if target_root is None:
                raise ValueError("Targeted scores require the public source identity root")
            published_pin = hashlib.sha256(raw).hexdigest()
            if current_inventory(seal["source"]):
                inventory_generation, inventory_seal = published_inventory_generation(target_root, seal["source"])
                if any(inventory_seal["source"].get(k) != seal["source"].get(k)
                       for k in ("libraries", "mode", "decisions")):
                    raise ValueError("Published donor inventory differs from the release cohort or nomination source")
            for lib in libraries:
                prior = inherited_requests(target_root, seal, lib, consuming_inventory=inventory_generation is not None)
                if inventory_generation is None:
                    prior.extend(library_requests(target_root, published_pin, target_scope, lib).values())
                requests[lib] = prior
        from identity_reconciliation import FINAL_SCHEMA_VERSION
        already_assessed = (seal["source"].get("direct_comparison_applied") is True and
                            seal["source"].get("donor_release_method") == FINAL_SCHEMA_VERSION)
        needed = [lib for lib in libraries if not already_assessed or lib in refresh_direct
                  or (inventory_generation is None and requests.get(lib))]
        found = _replay_score_sources(marker, seal, needed) if needed else {}
        if inventory_generation is not None and needed:
            inventory_marker = inventory_generation / "aggregate/identity_release_receipt.json"
            inventory_scores = _replay_score_sources(inventory_marker, inventory_seal, needed)
        sources = {lib: found.get(lib, {"scores": {}, "locations": {}}) if lib in needed else None
                   for lib in libraries}
        self.tasks = {}
        self.cache = None
        for lib in libraries:
            name = f"{lib}.final_identity_assessment.tsv.gz"
            if "aggregate/" + name in seal["products"]:
                source = sources.get(lib, {"scores": {}, "locations": {}})
                assessment_root, assessment_seal = marker.parent, seal
                decisions = Path(seal["source"]["decisions"])
                audit = _candidate_audit(seal["source"], lib)
                reuse_rows = already_assessed and lib not in refresh_direct
                if inventory_generation is not None and lib in needed:
                    # Replay the exact discovery inputs. A published winner is an
                    # output of this comparison; making it the incumbent queries
                    # a different set of edges from the one actually inventoried.
                    assessment_root, assessment_seal = inventory_marker.parent, inventory_seal
                    original = assessment_seal["source"]
                    pins = [decisions / "reconciliation_manifest.json", decisions / f"{lib}.reconciled_cells.tsv.gz"]
                    if audit is not None:
                        pins.append(audit)
                    if (_candidate_audit(original, lib) != audit or any(
                            not original["files"].get(str(p)) or
                            original["files"][str(p)] != seal["source"]["files"].get(str(p)) for p in pins)):
                        raise ValueError(f"{lib}: assay nominations differ from the published comparison inventory")
                    old_scores = inventory_scores.get(lib)
                    if not old_scores or not found.get(lib) or any(
                            old_scores.get(k) != found[lib].get(k) for k in ("scores", "worker")):
                        raise ValueError(f"{lib}: native assessment scores differ from the published comparison inventory")
                    source = old_scores
                    from identity_release_receipts import _verify_files
                    _verify_files({str(assessment_root / name): assessment_seal["products"]["aggregate/" + name]},
                                  inventory_marker, assessment_seal.get("product_stamps"))
                    reuse_rows = False
                assignments = _signed_assignments(assessment_root, assessment_seal, lib)
                if target_scope and lib in needed and not assignments:
                    raise ValueError(f"{lib}: comparison inventory lacks signed incumbent assignments")
                self.tasks[lib] = (lib, source, assessment_root/name, decisions,
                                   audit, requests.get(lib) if lib in needed else None, reuse_rows,
                                   None, bool(target_scope), assignments,
                                   (copy_controls[lib], active_copy_sources[lib]) if lib in copy_libraries else None)
            elif requests.get(lib) or lib in refresh_direct or (target_scope and lib in needed):
                raise ValueError(f"{lib}: donor and copy comparisons require a signed per-cell assessment")
            else:
                print(f"Direct donor comparisons {lib}: no signed per-cell assessment", flush=True)

    def _init_saved(self, aggregate, target_root, copy_controls, extra_requests, source_seal):
        """Apply current rules to explicit saved paths without release admission checks."""
        marker = aggregate / "identity_release_receipt.json"
        seal = source_seal if source_seal is not None else json.loads(marker.read_bytes())
        libraries = ["lib" + str(n) for n in seal["source"]["libraries"]]
        found = _replay_score_sources(marker, seal, libraries)
        decisions = Path(seal["source"]["decisions"])
        root = Path(target_root) if target_root is not None else decisions.parent
        from identity_targeted_requests import inherited_requests
        self.tasks, self.cache = {}, None
        for lib in libraries:
            assessment = aggregate / f"{lib}.final_identity_assessment.tsv.gz"
            if not assessment.is_file():
                raise FileNotFoundError(f"Saved per-cell assessment is unavailable: {assessment}")
            source = found.get(lib)
            if source is None:
                raise FileNotFoundError(f"Saved native score locations for {lib} are absent from {aggregate / 'final_identity_assessment_inputs.json'}")
            assignments = _signed_assignments(aggregate, seal, lib)
            if assignments is None:
                raise FileNotFoundError(f"Saved incumbent assignments are unavailable: {aggregate.parent / 'final_assignments' / (lib + '.reconciled.assignments')}")
            requests = list(inherited_requests(root, seal, lib))
            requests.extend((extra_requests or {}).get(lib, ()))
            # A resumed round may identify an already inherited layer again.
            requests = list({(r["assay"], str(r["directory"])): r for r in requests}.values())
            controls = (copy_controls or {}).get(lib)
            self.tasks[lib] = (lib, source, assessment, decisions,
                               _candidate_audit(seal["source"], lib), requests, False,
                               None, True, assignments, (controls, source) if controls else None)

    def prepare(self, libraries, directory, workers):
        self.cache = Path(directory)/"direct"
        self.cache.mkdir()
        tasks = [(*self.tasks[lib], self.cache) for lib in libraries if lib in self.tasks]
        print(f"Reading saved donor evidence for {len(tasks)} libraries on {min(workers,len(tasks))} workers", flush=True)
        if workers > 1 and len(tasks) > 1:
            with ProcessPoolExecutor(max_workers=min(workers, len(tasks)),
                                     mp_context=get_context("spawn") if replay_active() else None) as pool:
                for _ in pool.map(_direct_for_library, tasks):
                    pass
        else:
            for task in tasks:
                _direct_for_library(task)

    def __call__(self, library):
        if library not in self.tasks:
            return {}
        if self.cache is None:
            return _direct_for_library((*self.tasks[library], None))
        return {r["barcode"]: r for r in rows_of(self.cache/(library+".tsv.gz"))}


def _assess_library(task):
    from identity_direct_comparison import DIRECT_FIELDS, direct_evidence
    from identity_assay_evidence import release_pair_votes
    library, cells, rna_root, atac_root, weights, output, *pinned = task
    score_paths = {"rna": Path(rna_root) / f"{library}.final_call_axis_scores.tsv.gz"}
    if atac_root:
        score_paths["atac"] = Path(atac_root) / f"{library}.final_call_axis_scores.tsv.gz"
    if pinned:
        score_paths = pinned[0]
    unavailable_assays = [assay for assay, path in score_paths.items() if not path.is_file()]
    available = {assay: path for assay, path in score_paths.items() if path.is_file()}
    votes = (release_pair_votes(pinned[1], library, candidate_audit=pinned[2])
             if len(pinned) > 2 and pinned[1] and (available or pinned[2]) else None)
    paired = _paired_scores(library, available) if available else ((barcode,{}) for barcode in sorted(cells))
    copy_input = pinned[3] if len(pinned) > 3 else None
    copy_rows = [] if copy_input else None
    copy_manifest = None
    if copy_input:
        from identity_copy_controls import read_control_targets, defer_native_copy_controls
        copy_manifest = read_control_targets(library, copy_input[0])
    seen, counts = set(), Counter()
    with writer(output / f"{library}.final_identity_assessment.tsv.gz", ["library", "barcode", *ASSESSMENT_FIELDS, *DIRECT_FIELDS]) as out, writer(output / f"{library}.final_identity_alternatives.tsv.gz", AUDIT_FIELDS) as audit:
        for barcode, models in paired:
            if barcode not in cells or barcode in seen:
                raise ValueError(f"Native score key outside final universe: {library}/{barcode}")
            seen.add(barcode)
            result, alternatives = assess_cell(library, barcode, cells[barcode]["final_assignment"],
                models, weights, unavailable_assays)
            provider = votes(barcode) if votes else None
            if copy_manifest is not None and provider is not None:
                defer_native_copy_controls(provider, barcode, library, cells[barcode]["final_assignment"], copy_manifest)
            result.update(direct_evidence(library, barcode, cells[barcode]["final_assignment"], models,
                                          pair_votes=provider))
            record = dict(result, library=library, barcode=barcode)
            if copy_rows is None:
                out.writerow(record)
            else:
                copy_rows.append(record)
            audit.writerows(alternatives)
            counts[result["assessment_status"]] += 1
        if seen != set(cells):
            raise ValueError(f"Missing native cell assessments for {library}: {len(set(cells)-seen)}")
        if copy_rows is not None:
            from identity_copy_controls import apply_archived_copy_controls
            spec, active_source = copy_input
            apply_archived_copy_controls(copy_rows, library, pinned[1], spec, active_source, pinned[2],
                                         target_manifest=copy_manifest)
            out.writerows(copy_rows)
    summary = dict(library=library, n_cells=len(seen), n_available=counts["AVAILABLE"], n_partial=counts["PARTIAL"], n_unavailable=counts["UNAVAILABLE"], schema_version=SCHEMA)
    print(f"Assessment aggregate {library}: {dict(counts)}", flush=True)
    return summary


def _preserved_assessment_rows(ledger, libraries, fields):
    """Compare the actual inherited columns, allowing new blank assessment columns elsewhere."""
    digest = hashlib.sha256()
    for row in rows_of(ledger):
        if row["library"] in libraries:
            digest.update(json.dumps([row.get(key) for key in fields],separators=(",",":")).encode()+b"\n")
    return digest.hexdigest()


def publish_assessment_handoff(public, stage, handoff):
    from evidence_files import atomic_json, raw_digest
    if (public / ".identity_releases/current").resolve(strict=True) != stage.parent:
        raise ValueError("Newly published assessment generation changed before handoff")
    atomic_json(Path(handoff), {"generation": str(stage.parent),
                                "pin": raw_digest(stage / "identity_release_receipt.json")})


def aggregate(args):
    import shutil
    from identity_release_receipts import (release_stage, require_current_final, validate_assessed_stage,
                                          refresh_replayed_assessment, set_stage_source)
    from identity_tail_receipts import (ASSESSMENT_METHOD, assessment_current, assessment_record,
                                        assessment_gather_method_current, file_sha256, fingerprint, _json)
    public = ledger_path(args.final_root).parent.absolute()
    external = Path(args.output_root).absolute()
    libraries = parse_library_spec(args.libraries)
    mode = 'rna-atac' if args.atac_root else 'rna'
    specs_file = getattr(args,'worker_specs_file',None)
    sources = json.loads(Path(specs_file).read_bytes()) if specs_file else None
    with owned_lock(public), ExitStack() as locks:
        final_release = require_current_final(public)
        full_scope = sorted(final_release["source"]["libraries"])
        if not set(libraries)<=set(full_scope) or mode!=final_release["source"]["mode"]:
            raise ValueError("Assessment scope or evidence mode differs from the canonical release")
        for n in full_scope:
            work = public.parent / "all_cell_axis" / ".worker" / f"lib{n}"
            work.mkdir(parents=True,exist_ok=True)
            handle = locks.enter_context((work/"worker.lock").open("a"))
            fcntl.flock(handle,fcntl.LOCK_SH)
        with release_stage(public,inherit=True) as stage:
            staged = argparse.Namespace(**vars(args))
            staged.final_root = staged.output_root = stage
            staged.assignment_source = ledger_path(public)
            selected = {f"lib{n}" for n in libraries}
            # A partial gather of a historical release cannot migrate only some
            # of its canonical rows. Whole-release replay handles that migration.
            from identity_reconciliation import FINAL_SCHEMA_VERSION
            release_source = final_release["source"]
            adjudicate = release_source.get("donor_release_method") == FINAL_SCHEMA_VERSION
            staged.decisions_root = Path(release_source["decisions"]) if adjudicate else None
            staged.candidate_audits = {lib: _candidate_audit(release_source, lib) for lib in selected}
            axis = public.parent / "all_cell_axis"
            input_roots = {"rna":Path(args.rna_root)}
            if args.atac_root:
                input_roots["atac"] = Path(args.atac_root)
            canonical = all(path.absolute()==(axis/name).absolute() for name,path in input_roots.items())
            if sources is None and canonical:
                sources = [json.loads((axis/".releases"/lib/"current/receipt.json").read_bytes())["spec"]
                           for lib in sorted(selected)]
            if sources is not None and (not canonical or {s["lib"] for s in sources}!=selected or
                    len(sources)!=len(selected) or any(Path(s["identity"]).absolute()!=public.parent
                    or s["settings"]["mode"]!=mode for s in sources)):
                raise ValueError("Assessment worker contracts do not match the requested libraries, source paths or assays")
            verified_products = {}
            def check_worker(spec):
                if not assessment_current(spec):
                    raise ValueError(f"Stale native scores for {spec['lib']}")
                payload = assessment_record(spec).read_bytes()
                verified_products[spec['lib']] = json.loads(payload)['products']
                return hashlib.sha256(payload).hexdigest()
            def worker_inputs():
                return {spec['lib']: check_worker(spec) for spec in sources or ()}
            def scored_paths():
                return {lib:{assay:(directory/f"{lib}.final_call_axis_scores.tsv.gz").resolve()
                                 for assay,directory in input_roots.items()} for lib in selected}
            def score_digest(lib, assay, path):
                member = f"{assay}/{lib}.final_call_axis_scores.tsv.gz"
                products = verified_products.get(lib, {})
                if member in products and Path(path).resolve() == (axis/member).resolve():
                    return products[member]
                return fingerprint(path)
            def score_digests(paths):
                return {lib:{assay:score_digest(lib,assay,path) for assay,path in by_assay.items()}
                        for lib,by_assay in paths.items()}
            other = {f"lib{n}" for n in full_scope} - selected
            prior_path = public / "final_identity_assessment_inputs.json"
            prior = json.loads(prior_path.read_bytes()) if other and prior_path.is_file() else {}
            inherited = {lib for lib in other if (public/f"{lib}.final_identity_assessment.tsv.gz").is_file()}
            weights = [args.rna_weight,args.atac_weight]
            method = file_sha256(__file__)
            inherited_sources = (_replay_score_sources((public / "identity_release_receipt.json").resolve(strict=True),
                                 final_release, inherited) if inherited else {})
            carried = (prior.get("reuse_method") == "same_signed_endpoints_and_native_candidates_v1" and
                       bool(prior.get("source_receipt_sha256")))
            def verify_inherited():
                if inherited and ((not carried and not assessment_gather_method_current(prior,method))
                                  or prior.get("weights")!=weights):
                    raise ValueError("Unselected assessments use an unverified method or weights; refresh the full release")
                for lib in inherited:
                    old = prior.get("workers",{}).get(lib)
                    if old:
                        record = axis/".releases"/lib/"current/receipt.json"
                        spec = json.loads(record.read_bytes())["spec"]
                        if spec['lib'] != lib or check_worker(spec) != old:
                            raise ValueError(f"Unselected assessment worker changed for {lib}")
                    locations = prior.get("locations",{}).get(lib,{})
                    if not locations and lib in inherited_sources:
                        # Its original worker compared a previous endpoint. The
                        # signed release preserves only still-applicable rows.
                        continue
                    if not locations or score_digests({lib:locations})[lib]!=prior.get("scores",{}).get(lib):
                        raise ValueError(f"Unselected assessment inputs changed for {lib}; refresh the complete affected selection")
            if other:
                verify_inherited()
                original_fields = fields_of(ledger_path(public))
                unselected_rows = _preserved_assessment_rows(ledger_path(public),other,original_fields)
            before = worker_inputs()
            staged.score_paths = scored_paths()
            scores = score_digests(staged.score_paths)
            locations = {lib:{name:str(path/f"{lib}.final_call_axis_scores.tsv.gz")
                              for name,path in input_roots.items()} for lib in selected}
            controls = (release_source.get("copy_controls") or {}).get("libraries", {})
            staged.copy_control_inputs = {lib: (controls[lib], {"scores": scores[lib], "locations": locations[lib],
                                                                 "worker": before.get(lib)})
                                          for lib in selected if lib in controls}
            _aggregate_stage(staged)
            if other:
                if _preserved_assessment_rows(ledger_path(stage),other,original_fields)!=unselected_rows:
                    raise ValueError("Assessment changed an unselected library's ledger rows")
                for lib in other:
                    for path in (public.parent/"final_assignments").glob(f"{lib}.*"):
                        if path.is_file() and (stage.parent/"final_assignments"/path.name).is_file():
                            shutil.copy2(path,stage.parent/"final_assignments"/path.name)
                verify_inherited()
            if worker_inputs()!=before or score_digests(scored_paths())!=scores:
                raise ValueError("Assessment inputs changed during aggregation")
            def retain(key,current):
                return {**{k:v for k,v in prior.get(key,{}).items() if k in inherited}, **current}
            direct_sources = dict(inherited_sources)
            direct_sources.update({lib: {"scores": scores[lib], "locations": locations[lib], "worker": before.get(lib)}
                                   for lib in sorted(selected)})
            _json(stage/"final_identity_assessment_inputs.json",dict(version=1,workers=retain("workers",before),
                  direct_score_sources=direct_sources,
                  scores=retain("scores",scores),locations=retain("locations",locations),
                  updated_libraries=sorted(selected),weights=weights,method=method,method_version=ASSESSMENT_METHOD,
                  assignment_projections=staged.assignment_projections,
                  projection_ledger_stamp=persistent_stamp(ledger_path(stage))))
            if any(staged.invalidated_assessments.values()):
                refresh_replayed_assessment(stage, staged.assignment_projections, staged.invalidated_assessments)
            if (not other and staged.direct_evaluated) or release_source.get("direct_comparison_applied"):
                updated_source = dict(final_release["source"], direct_comparison_applied=True)
                # New primary assessments have not yet checked their own assay nominations.
                updated_source.pop("donor_repair_scope", None)
                updated_source.pop("donor_repair_source", None)
                updated_source.pop("donor_repair_layers", None)
                set_stage_source(stage, updated_source)
            validate_assessed_stage(stage,full_scope,mode)
        handoff = getattr(args, "published_release_handoff", None)
        if handoff:
            publish_assessment_handoff(public, stage, handoff)
        if external!=public:
            external.mkdir(parents=True,exist_ok=True)
            for n in libraries:
                for suffix in ('assessment','alternatives'):
                    name=f'lib{n}.final_identity_{suffix}.tsv.gz'
                    shutil.copy2(public/name,external/name)
            shutil.copy2(public/'final_identity_assessment_summary.tsv',external)
    return 0


def _aggregate_stage(args):
    libraries = [f"lib{n}" for n in parse_library_spec(args.libraries)]
    ledger = ledger_path(args.final_root)
    output, final_root = Path(args.output_root), ledger.parent
    weights = {"rna": args.rna_weight, "atac": args.atac_weight}
    if any(not math.isfinite(value) or value <= 0 for value in weights.values()):
        raise ValueError("Assay weights must be finite and strictly positive")
    # Finalization uses this same publication lock. Take the ledger
    # snapshot only after ownership, so another writer cannot publish
    # between our cell-universe read and the assessment join.
    index, all_libraries = ledger_index(getattr(args,"assignment_source",ledger), libraries, getattr(args, "ledger_cache", None))
    workers = min(len(libraries), getattr(args, "workers", 1))
    if workers < 1:
        raise ValueError("Assessment requires a positive worker count and library selection")
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output, prefix=".assessment.") as stage:
        tasks = [(lib, index[lib], args.rna_root, args.atac_root, weights, Path(stage),args.score_paths[lib],
                  getattr(args,"decisions_root",None),getattr(args,"candidate_audits",{}).get(lib),
                  getattr(args,"copy_control_inputs",{}).get(lib)) for lib in libraries]
        if workers == 1:
            summary = list(map(_assess_library, tasks))
        else:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                summary = list(pool.map(_assess_library, tasks))
        for product in Path(stage).iterdir():
            os.replace(product, output / product.name)
    return join_assessment_tables(args, ledger, output, libraries, all_libraries, summary)


def join_assessment_tables(args, ledger, output, libraries, all_libraries, summary):
    """Publish evaluated assessment rows into the staged assignment ledger and exports."""
    import identity_reconciliation as reconciliation
    final_root = Path(ledger).parent
    prior_fields = fields_of(ledger)
    from identity_direct_comparison import DIRECT_FIELDS
    decisions_root = getattr(args, "decisions_root", None)
    population_fields = reconciliation.POPULATION_RELEASE_FIELDS if decisions_root else ()
    fields = list(dict.fromkeys(prior_fields + ASSESSMENT_FIELDS + list(DIRECT_FIELDS) + [
        *reconciliation.FINAL_UID_SOURCE_FIELDS, *reconciliation.MEASURED_ENDPOINT_FIELDS,
        "uid_or_uid_set", "uid_candidate_count", "uid_resolution_status",
        "reconciled_droplet_state", "identity_limitations_before_assessment",
        *reconciliation.RETENTION_FIELDS, *population_fields,
        *("predecessor_" + field for field in reconciliation.PREDECESSOR_RELEASE_FIELDS)]))
    added_fields = set(fields).difference(prior_fields)
    receipt = final_root / "identity_release_receipt.json"
    signed = json.loads(receipt.read_text())["source"] if decisions_root and receipt.is_file() else {}
    replayed = bool(signed.get("replayed_from_receipt_sha256"))
    manifest, local_metadata, cultures = (reconciliation._assessment_release_metadata(
        decisions_root, require_recorded=replayed) if decisions_root else ({}, {}, None))
    population = reconciliation._release_population_context(decisions_root) if decisions_root else None
    mode = "rna-atac" if getattr(args, "atac_root", None) else "rna"
    invalidated = defaultdict(dict)
    args.direct_evaluated = False
    uid_source_fields = (
        "current_refined_assignment", "original_demux_assignment", "proposed_donor_genotype",
        "reconciled_droplet_state", *reconciliation.FINAL_UID_SOURCE_FIELDS, *reconciliation.SOURCE_FIELDS)

    def join_row(row, result, source):
        reconciliation._final_apply_uid_metadata(row, source)
        if (source is not None and "current_physical_state" not in row
                and not reconciliation.clean(row.get("reconciled_droplet_state"))):
            row["reconciled_droplet_state"] = reconciliation._final_resolved_droplet_state(source)
        prior = text(row.get("identity_limitations_before_assessment", row.get("identity_limitations", "")))
        row["identity_limitations_before_assessment"] = prior or "NONE"
        row.update({field: result[field] for field in ASSESSMENT_FIELDS})
        values = [value for value in (prior, row["identity_limitations"]) if value and value != "NONE"]
        row["identity_limitations"] = "; ".join(dict.fromkeys(values)) or "NONE"
        if decisions_root:
            # The preceding release may have bound these fields to a different donor.
            row.update({field: source[field] for field in reconciliation.SOURCE_FIELDS})
            reconciliation._attach_assessment_evidence(row, result)
            if reconciliation.clean(result["direct_comparison_tested"]):
                args.direct_evaluated = True
        return row

    def joined():
        from identity_measured_endpoint import bind_rows, measure_endpoints
        measured_by_library = {}
        counts_by_library = {}
        for library, section in itertools.groupby(rows_of(ledger), key=lambda row: row["library"]):
            if library not in libraries:
                yield from section
                continue
            cache = {r["barcode"]: r for r in rows_of(output / f"{library}.final_identity_assessment.tsv.gz")}
            decisions = Path(decisions_root or final_root.parent / "decisions") / f"{library}.reconciled_cells.tsv.gz"
            sources, members = {}, {}
            if decisions_root or decisions.is_file():
                if replayed:
                    confidence = signed.get("release_nn_tetraploid_min", reconciliation.published_nn_confidence(manifest))
                    decision_rows = reconciliation._policy_capture_decisions(
                        decisions_root, library, local_metadata, cultures, float(confidence), mode,
                        int(manifest["event_min_cells"]))
                else:
                    decision_rows = rows_of(decisions)
                for source in decision_rows:
                    if source.get("library") == library:
                        barcode = source["barcode"]
                        if barcode in sources:
                            raise ValueError(f"Duplicate preliminary decision for {library}/{barcode}")
                        sources[barcode] = {f: source.get(f, "NA") for f in uid_source_fields}
                        if decisions_root and library not in counts_by_library:
                            members[barcode] = reconciliation._population_preliminary_member(source, mode)
            def prepare(section):
                for row in section:
                    barcode = row["barcode"]
                    yield join_row(row, cache[barcode], sources.get(barcode))
            if not decisions_root:
                yield from prepare(section)
                continue

            lookup = reconciliation.origin_lookup(cultures, library)
            rows = list(prepare(section))
            if library not in counts_by_library:
                # Published rows are normally contiguous. A historical interleaved ledger
                # must give the first cell the same full-capture count as the last cell.
                cohort = rows if len(rows) == len(cache) else list(prepare(
                    r for r in rows_of(ledger) if r["library"] == library))
                measured_by_library[library] = measure_endpoints(decisions_root, library, cohort, reuse=True)
                bind_rows(cohort, measured_by_library[library])
                counts_by_library[library] = reconciliation._library_population_context(
                    population, library, members, cohort, mode)
                del cohort
            bind_rows(rows, measured_by_library[library])
            for row in rows:
                barcode = row["barcode"]
                original = genotype(row["assessment_final_assignment"])
                reconciliation._bind_population_evidence(row, counts_by_library[library])
                row = reconciliation._final_apply_three_state(
                    row, mode, uid_metadata=sources[barcode], local_meta=local_metadata.get(library),
                    culture_lookup=lookup)
                if genotype(row["final_assignment"]) != original:
                    invalidated[library][barcode] = row["final_assignment"]
                yield row
            del rows
    updated = final_root / "identity_reconciliation_final_cells.assessed.tsv.gz"
    reconciliation.FINAL_FIGURE_ROOT_OVERRIDE = Path(args.figure_root) if args.figure_root else None
    assignments = final_root.parent / "final_assignments"
    demux = {library: reconciliation.read_assignments(str(assignments / f"{library}.reconciled.assignments")) for library in all_libraries}
    # Existing assignment files are authoritative for compatibility scores;
    # no evidence, recommendations or applications are recalculated here.
    projections = {}
    with writer(updated, fields) as out:
        def published_rows():
            for row in joined():
                # Match the CSV round-trip for legacy ledgers with missing
                # fields, and for the numeric unresolved UID count.
                for field in added_fields:
                    row.setdefault(field, "")
                if isinstance(row.get("uid_candidate_count"), int):
                    row["uid_candidate_count"] = str(row["uid_candidate_count"])
                _update_projection(projections, text(row["library"]), text(row["barcode"]),
                                   row.get("final_assignment") or "", row.get("current_assignment") or "")
                out.writerow(row)
                yield row
        metrics = reconciliation._final_write_three_state_products(published_rows(), fields, final_root, assignments,
            all_libraries, demux, render_plots=bool(args.figure_root))
    os.replace(updated, ledger)
    args.assignment_projections = {lib: digest.hexdigest() for lib, digest in projections.items()}
    args.invalidated_assessments = invalidated
    if decisions_root:
        reconciliation._final_update_run_summary(final_root, all_libraries, metrics)
    summary_path = output / "final_identity_assessment_summary.tsv"
    if summary_path.is_file():
        summary.extend(row for row in rows_of(summary_path) if row["library"] not in libraries)
    summary.sort(key=lambda row: int(row["library"].removeprefix("lib")))
    with writer(summary_path, list(summary[0])) as out:
        out.writerows(summary)
    if args.figure_root:
        try:
            render_assessment(ledger, Path(args.figure_root), libraries)
        except Exception as exc:
            print(f"WARNING: assessment tables published; optional A8 rendering failed: {exc}", file=sys.stderr)
    return 0


def render_assessment(ledger, figure_root, libraries):
    import importlib.util
    import pandas as pd
    candidates = [Path(__file__).with_name("identity_reconciliation_figures.py"),
                  Path(__file__).parent.parent / "plot" / "identity_reconciliation_figures.py"]
    script = next((path for path in candidates if path.is_file()), None)
    if script is None:
        raise FileNotFoundError("Identity reconciliation figure helper is not installed")
    spec = importlib.util.spec_from_file_location("final_assessment_figures", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    fields = ["library", "rna_candidate_axis", "atac_candidate_axis", "joint_candidate_axis",
              "assessment_status", "assessment_direction_conflict"]
    frames = []
    for frame in pd.read_csv(ledger, sep="\t", usecols=fields, dtype=str, chunksize=50000):
        frames.append(frame[frame["library"].isin(libraries)])
    cells = pd.concat(frames, ignore_index=True)
    figure_root.mkdir(parents=True, exist_ok=True)
    module.figure_a8({"cells": cells}, str(figure_root), argparse.Namespace(dpi=180))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    prep = sub.add_parser("prepare")
    agg = sub.add_parser("aggregate")
    for command in (prep, agg):
        command.add_argument("--libraries", nargs="+", required=True)
        command.add_argument("--final-root", required=True)
        command.add_argument("--output-root", required=True)
        command.add_argument("--ledger-cache", help="Shared assignment index bound to the canonical ledger generation")
    prep.add_argument("--candidate-root", required=True)
    agg.add_argument("--worker-specs-file")
    agg.add_argument("--published-release-handoff", help="Publish the exact generation and receipt for dependent nomination checks")
    agg.add_argument("--rna-root", required=True)
    agg.add_argument("--atac-root", default="")
    agg.add_argument("--rna-weight", type=float, default=1.0)
    agg.add_argument("--atac-weight", type=float, default=1.0)
    agg.add_argument("--figure-root", default="")
    agg.add_argument("--workers", type=int, default=1)
    args = parser.parse_args(argv)
    return prepare(args) if args.command == "prepare" else aggregate(args)


if __name__ == "__main__":
    raise SystemExit(main())
