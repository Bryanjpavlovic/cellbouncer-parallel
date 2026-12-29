#!/usr/bin/env python3
"""Partition complete ATAC templates by the paired library’s RNA-called barcode roster."""

import argparse
from contextlib import ExitStack, contextmanager
import errno
import fcntl
import filecmp
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import zlib

PROJECT = Path("/mnt/beegfs/tetraploid_multiome_cis_trans")
ATAC_ROOT = PROJECT / "ATAC/mapping_output"
RNA_ROOT = PROJECT / "3P/mapping_output"
OUTPUT_ROOT = PROJECT / "ATAC/mapping_output_rna_cb_split_v3"
BINARY = Path(__file__).resolve().parents[1] / "bin/atac_rna_cb_split"
MATCH = "atac.rna_cells.bam"
REST = "atac.remainder.bam"
MATCH_NAME = "atac.rna_cells.namesort.bam"
REST_NAME = "atac.remainder.namesort.bam"
SCORE = "atac.rna_cells.scoring.bam"
FULL_SCORE = "atac.full.scoring.bam"
BACKGROUND = "atac.background.sampled.namesort.bam"
ROUTING = "template-v3"
SCHEMA = 3
METRICS = "split.metrics.json"
INPUTS = "split.inputs.json"
CHECKPOINT = "split.checkpoint"


def coordinate_products(spec):
    return (MATCH, REST) + ((SCORE,) if spec["scoring"] else ()) + ((FULL_SCORE,) if spec["full_scoring"] else ())


def name_products(spec):
    return (MATCH_NAME, REST_NAME, BACKGROUND) if spec["sample_modulus"] else (MATCH_NAME, REST_NAME)


def products(spec):
    coords = coordinate_products(spec)
    return (*coords, *(name + ".csi" for name in coords), *name_products(spec), METRICS)


def positive(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return number


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--libraries", nargs="+", type=positive, metavar="N",
                        help="selected library numbers (default: discover current ATAC library directories)")
    parser.add_argument("--atac-root", type=Path, default=ATAC_ROOT)
    parser.add_argument("--rna-root", type=Path, default=RNA_ROOT)
    parser.add_argument("--output-root", type=Path, help=f"parent for project library outputs (default: {OUTPUT_ROOT})")
    parser.add_argument("--bam", type=Path, help="one coordinate-sorted BAM, with --barcodes and --out-dir")
    parser.add_argument("--namesort", type=Path, help="complete query-name-sorted copy of the explicit coordinate BAM; otherwise derive it")
    parser.add_argument("--allow-no-called", action="store_true",
                        help="publish a zero-overlap partition for an intentionally disjoint nonempty roster")
    parser.add_argument("--full-scoring", action="store_true", help="also publish a barcode-resolved full coordinate BAM for the control arm")
    parser.add_argument("--sample-modulus", type=positive, default=16,
                        help="include each eligible background template with the linked extractor's barcode sampling modulus (1 includes all)")
    parser.add_argument("--sort-memory-mib", type=positive, default=1024, help="total sort buffer budget across threads in MiB")
    parser.add_argument("--barcodes", type=Path, help="paired called-cell list, one per line, plain text or gzip")
    parser.add_argument("--out-dir", type=Path, help="output directory dedicated to the explicit input pair")
    parser.add_argument("--binary", type=Path, default=BINARY, help="path to the native splitter")
    parser.add_argument("--barcode-mode", choices=("strip-1", "exact"), default="strip-1")
    parser.add_argument("--threads", "--cpus", type=positive, default=8, help="total CPU budget per BAM (default: 8)")
    parser.add_argument("--compression", type=int, choices=range(10), default=1, metavar="0..9")
    parser.add_argument("--checkpoint-bytes", type=positive, help="checkpoint interval in compressed input bytes (native default: 4 GiB)")
    parser.add_argument("--partition", default="foreground_b")
    parser.add_argument("--mem", default="4G", help="memory per array task (default: 4G)")
    parser.add_argument("--time", default="7-00:00:00")
    parser.add_argument("--nodelist")
    parser.add_argument("--max-concurrent", type=int, default=0,
                        help="Legacy option. Slurm controls array concurrency.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--submit", action="store_true", help="submit the requested split(s) as one Slurm array")
    mode.add_argument("--run-local", "--local", action="store_true", help="run directly in the current environment")
    mode.add_argument("--dry-run", action="store_true", help="inspect selected sources and destinations (default)")
    args = parser.parse_args()
    if args.max_concurrent < 0:
        parser.error("--max-concurrent must be zero or positive")
    pair = (args.bam, args.barcodes, args.out_dir)
    if any(pair) and not all(pair):
        parser.error("--bam, --barcodes and --out-dir must be supplied together")
    if args.namesort and not args.bam:
        parser.error("--namesort requires the explicit --bam input")
    if args.bam and (args.libraries or args.output_root):
        parser.error("use --out-dir for an explicit BAM; --libraries and --output-root apply to project inputs")
    return args


def check_capture(bam, barcodes, namesort=None):
    """Reject contradictory capture IDs when the paths carry the project's explicit labels."""
    captured = set()
    for path, assay in ((bam, "ATAC"), (namesort, "ATAC"), (barcodes, "RNA")):
        if path is None:
            continue
        name = re.compile(r"Tet_2025_Multiome-" + assay + r"_([1-9][0-9]*)")
        for spelling in (Path(path).absolute(), Path(path).resolve()):
            for i, part in enumerate(spelling.parts):
                match = name.fullmatch(part)
                if match:
                    captured.add(int(match[1]))
                    if assay == "RNA" and "raw" in spelling.parts[i+1:-1] and spelling.name in ("barcodes.tsv", "barcodes.tsv.gz"):
                        raise ValueError(f"Raw RNA barcodes cannot supply a STARsolo filtered called-cell roster: {spelling}")
    if len(captured) > 1:
        raise ValueError(f"Conflicting Multiome capture numbers in ATAC input and RNA roster paths: {sorted(captured)}")


def task(bam, barcodes, output, namesort=None):
    check_capture(bam, barcodes, namesort)
    return dict(bam=str(bam.resolve()), namesort=str(namesort.resolve()) if namesort else None,
                barcodes=str(barcodes.resolve()), out_dir=str(output.resolve()))


def discover(args):
    if args.bam:
        return [task(args.bam, args.barcodes, args.out_dir, args.namesort)]
    pattern = re.compile(r"Tet_2025_Multiome-ATAC_([1-9]\d*)")
    selected = args.libraries
    if selected is None:
        selected = []
        for path in args.atac_root.iterdir():
            match = pattern.fullmatch(path.name)
            if match and path.is_dir():
                selected.append(int(match[1]))
        if not selected:
            raise ValueError(f"no project ATAC libraries found in {args.atac_root.resolve()}")
    tasks = []
    for library in sorted(set(selected)):
        name = f"Tet_2025_Multiome-ATAC_{library}"
        filtered = args.rna_root / f"Tet_2025_Multiome-RNA_{library}" / "filtered"
        roster = filtered / "barcodes.tsv.gz"
        if not roster.exists() and (filtered / "barcodes.tsv").is_file():
            roster = filtered / "barcodes.tsv"
        namesort = args.atac_root / name / "atac_namesort.bam"
        tasks.append(task(args.atac_root / name / "atac.bam", roster,
                          (args.output_root or OUTPUT_ROOT) / name, namesort if namesort.is_file() else None))
    return tasks


def read_json(path):
    with path.open(encoding="utf-8") as stream:
        return json.load(stream)


def write_json(path, contents):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as stream:
        json.dump(contents, stream, indent=2, sort_keys=True)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(tmp, path)


def input_stamp(path, allow_empty=False):
    source = Path(path)
    stat = source.stat()
    if not source.is_file() or not os.access(source, os.R_OK) or (not allow_empty and not stat.st_size):
        raise ValueError(f"split requires a readable file{'' if allow_empty else ' with a nonzero size'}: {source}")
    # BeeGFS device numbers are local to the client mount; paths and inodes
    # remain stable when a Slurm retry moves to another node.
    return dict(path=path, bytes=stat.st_size, mtime_ns=stat.st_mtime_ns, inode=stat.st_ino)


def verifier(binary):
    candidate = Path(binary).resolve(strict=True).with_name("atac_bam_verify")
    if candidate.is_file() and os.access(candidate, os.X_OK):
        return candidate
    installed = shutil.which("atac_bam_verify")
    if installed:
        return Path(installed).resolve(strict=True)
    raise ValueError(f"Missing atac_bam_verify from the template split distribution: {candidate}")


def file_digest(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def scientific_spec(record):
    # Older snapshots also described the installed router, verifier and driver.
    if not isinstance(record, dict):
        raise ValueError("Invalid template split input record")
    result = {key: value for key, value in record.items() if key != "implementation"}
    roster = result.get("barcodes")
    if not isinstance(roster, dict) or not re.fullmatch("[0-9a-f]{64}", str(roster.get("sha256", ""))):
        raise ValueError("Missing complete RNA barcode content digest in split input record")
    result["barcodes"] = {key: value for key, value in roster.items()
                          if key not in ("path", "mtime_ns", "inode", "bytes")}
    return result


def spec_for(unit, options):
    check_capture(unit["bam"], unit["barcodes"], unit.get("namesort"))
    roster = input_stamp(unit["barcodes"])
    roster["sha256"] = roster_digest(unit["barcodes"])
    return dict(schema=SCHEMA, routing=ROUTING, bam=input_stamp(unit["bam"]), barcodes=roster,
                namesort=input_stamp(unit["namesort"]) if unit.get("namesort") else None,
                allow_no_called=bool(options.get("allow_no_called")),
                barcode_mode=options["barcode_mode"], compression=options["compression"],
                scoring=options["scoring"], full_scoring=options["full_scoring"], sample_modulus=options["sample_modulus"])


def open_roster(path):
    with open(path, "rb") as raw:
        compressed = raw.read(2) == b"\x1f\x8b"
    return (gzip.open if compressed else open)(path, "rb")


def roster_digest(path):
    # Hash the decompressed list so a plain and a gzipped copy are interchangeable.
    digest = hashlib.sha256()
    with open_roster(path) as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def checkpoint_roster(roster, checkpoint, digest):
    # The native checkpoint records the exact pathname and inode handed to it.
    # Give a new pass an immutable local copy of the already-verified small list.
    snapshot = checkpoint.with_name(checkpoint.name + ".roster")
    if snapshot.exists():
        if roster_digest(snapshot) != digest:
            raise ValueError(f"Damaged saved RNA barcode list: {snapshot}")
        return snapshot
    if checkpoint.exists():
        # Old native checkpoints were made against the caller's path. Leave
        # their own input/offset validation intact.
        return roster
    with tempfile.NamedTemporaryFile(dir=checkpoint.parent, delete=False) as tmp:
        pending = Path(tmp.name)
    try:
        with open_roster(roster) as source, pending.open("wb") as dest:
            shutil.copyfileobj(source, dest, 1 << 20)
        if roster_digest(pending) != digest:
            raise ValueError(f"RNA barcode list changed during checkpoint setup: {roster}")
        os.replace(pending, snapshot)
        return snapshot
    finally:
        pending.unlink(missing_ok=True)

def stage_for(dest):
    return dest.parent / f".{dest.name}.split-work"


def product_stats(directory, names):
    result = {}
    for name in names:
        info = (directory / name).stat()
        result[name] = {"bytes": info.st_size, "mtime_ns": info.st_mtime_ns, "inode": info.st_ino}
    return result


def valid_product(path, expected):
    try:
        info = path.stat()
        if not path.is_file() or info.st_size == 0 or info.st_size != expected.get("bytes"):
            return False
        if info.st_ino != expected.get("inode") or info.st_mtime_ns != expected.get("mtime_ns"):
            return False
        if path.name == METRICS:
            return True
        # Constant-cost header/EOF checks avoid a second pass over the alignments.
        is_bam = path.suffix == ".bam"
        with gzip.open(path, "rb") as stream:
            if stream.read(4) != (b"BAM\x01" if is_bam else b"CSI\x01"):
                return False
        if is_bam:
            with path.open("rb") as stream:
                stream.seek(-28, os.SEEK_END)
                if stream.read() != bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"):
                    return False
        return True
    except (OSError, EOFError, zlib.error):
        return False


def verified_membership(metrics):
    proof = metrics.get("partition_verification", {})
    if (proof.get("coordinate_multisets_match") is not True or proof.get("exact_name_membership") is not True or
            proof.get("called") != metrics.get("matched_records") or proof.get("remainder") != metrics.get("remainder_records") or
            not all(isinstance(proof.get(k), str) and proof[k].startswith("bam-multiset-v1:")
                    for k in ("input_digest", "called_digest", "remainder_digest"))):
        raise ValueError("Missing or inconsistent independent BAM membership verification")


def verify_counts(directory, spec):
    metrics = read_json(directory / METRICS)
    check_counts(metrics)
    verified_membership(metrics)
    expected = {"input_bytes": spec["bam"]["bytes"], "barcode_mode": spec["barcode_mode"],
                "compression": spec["compression"], "matched_bytes": (directory / MATCH).stat().st_size,
                "remainder_bytes": (directory / REST).stat().st_size,
                "namesort_matched_bytes": (directory / MATCH_NAME).stat().st_size,
                "namesort_remainder_bytes": (directory / REST_NAME).stat().st_size}
    if spec["sample_modulus"]:
        expected["sample_modulus"] = spec["sample_modulus"]
        for key, total in (("sampled_control_records", "remainder_records"), ("sampled_control_templates", "remainder_templates")):
            if type(metrics.get(key)) is not int or not 0 <= metrics[key] <= metrics[total]:
                raise ValueError(f"sampled background counts disagree at {directory}")
    if any(metrics.get(key) != value for key, value in expected.items()):
        raise ValueError(f"split metrics disagree with inputs or products at {directory}")


def check_counts(m):
    keys = ("input_records", "matched_records", "remainder_records", "input_primary", "matched_primary",
            "remainder_primary", "own_matched_cb", "missing_cb", "invalid_cb", "off_roster_cb",
            "rescued_records", "own_matched_primary", "rescued_primary_records",
            "input_templates", "matched_templates", "remainder_templates",
            "rescued_primary_mates", "rescued_r1", "rescued_r2", "primary_pairs", "singletons",
            "split_primary_pairs", "conflicting_templates", "conflicting_primary_pairs")
    if m.get("schema") != SCHEMA or m.get("routing") != ROUTING or any(
            type(m.get(k)) is not int or m[k] < 0 for k in keys):
        raise ValueError("missing or incompatible template-routing counts")
    equations = (
        (m["input_records"], m["matched_records"] + m["remainder_records"]),
        (m["input_records"], sum(m[k] for k in ("own_matched_cb", "missing_cb", "invalid_cb", "off_roster_cb"))),
        (m["matched_records"], m["own_matched_cb"] + m["rescued_records"]),
        (m["input_primary"], m["matched_primary"] + m["remainder_primary"]),
        (m["matched_primary"], m["own_matched_primary"] + m["rescued_primary_records"]),
        (m["input_templates"], m["matched_templates"] + m["remainder_templates"]),
        (m["rescued_primary_mates"], m["rescued_r1"] + m["rescued_r2"]),
        (m["split_primary_pairs"], m["rescued_primary_mates"]),
    )
    if any(x != y for x, y in equations) or any(m[x] > m[y] for x, y in (
            ("input_primary", "input_records"), ("matched_primary", "matched_records"),
            ("remainder_primary", "remainder_records"), ("rescued_primary_mates", "rescued_primary_records"),
            ("rescued_primary_records", "rescued_records"),
            ("split_primary_pairs", "primary_pairs"), ("conflicting_primary_pairs", "primary_pairs"))):
        raise ValueError("template routing, source CB categories or primary counts disagree")


def validated_scoring_view(path, roster, barcode_mode=None):
    """Resolve a published ATAC scoring BAM and verify its two sources, roster, BAM and CSI."""
    path = Path(path).resolve(strict=True)
    if path.name not in (SCORE, FULL_SCORE):
        raise ValueError(f"expected a published template-scoring BAM: {path}")
    receipt = read_json(path.parent / INPUTS)
    spec = receipt["inputs"]
    if spec.get("schema") != SCHEMA or spec.get("routing") != ROUTING or path.name not in coordinate_products(spec):
        raise ValueError(f"incompatible ATAC split receipt: {path}")
    if barcode_mode is not None and spec.get("barcode_mode") != barcode_mode:
        raise ValueError(f"barcode normalization differs for scoring view: {path}")
    for key in ("bam", "namesort"):
        source = spec[key]
        if source and input_stamp(source["path"]) != source:
            raise ValueError(f"original {key} changed for scoring view: {path}")
    # The published digest covers every decompressed roster byte. Validate the
    # actual roster supplied for this capture even if the original was relocated.
    check_capture(spec["bam"]["path"], roster, (spec.get("namesort") or {}).get("path"))
    if roster_digest(roster) != spec["barcodes"]["sha256"]:
        raise ValueError(f"RNA barcode roster differs for scoring view: {path}")
    for name in (path.name, path.name + ".csi", METRICS):
        if not valid_product(path.parent / name, receipt["outputs"].get(name, {})):
            raise ValueError(f"damaged or unpublished scoring product: {name}")
    verify_counts(path.parent, spec)
    return path


def inspect(directory, spec):
    """A directory rename publishes all products at once. Only owned indexes are repairable."""
    spec = scientific_spec(spec)
    if not directory.exists():
        return "split"
    if not directory.is_dir():
        raise ValueError(f"output destination is not a directory: {directory}")
    if not (directory / INPUTS).is_file():
        if next(directory.iterdir(), None) is None:
            return "split"
        raise ValueError(f"unrecognized nonempty output directory: {directory}. Select a new output directory.")
    receipt = read_json(directory / INPUTS)
    if scientific_spec(receipt.get("inputs")) != spec:
        raise ValueError(f"input pair or split settings differ at {directory}. Select a new output directory.")
    expected = receipt.get("outputs", {})
    repair = False
    for name in products(spec):
        path = directory / name
        if not valid_product(path, expected.get(name, {})):
            if name.endswith(".csi"):
                repair = True
            else:
                raise ValueError(f"published split has a damaged or missing product: {path}. Select a new output directory to rebuild.")
    verify_counts(directory, spec)
    return "repair indexes" if repair else "complete"


@contextmanager
def output_lock(dest, wait):
    # Keep the inode stable. flock is released on exit or worker loss; Slurm uses the
    # same lock to associate a queued array element with its one output directory.
    dest.parent.mkdir(parents=True, exist_ok=True)
    path = dest.parent / f".{dest.name}.split.lock"
    with path.open("a+", encoding="utf-8") as stream:
        flags = fcntl.LOCK_EX if wait else fcntl.LOCK_EX | fcntl.LOCK_NB
        fcntl.flock(stream, flags)
        stream.seek(0)
        yield stream


def set_ticket(stream, value):
    stream.seek(0)
    stream.truncate()
    stream.write(value)
    stream.flush()


def repair_indexes(dest, threads, lock):
    receipt = read_json(dest / INPUTS)
    for bam_name in coordinate_products(receipt["inputs"]):
        name = bam_name + ".csi"
        idx = dest / name
        if valid_product(idx, receipt["outputs"].get(name, {})):
            continue
        # samtools -@ counts extra threads beyond its main thread.
        with tempfile.TemporaryDirectory(dir=dest.parent, prefix=f".{dest.name}.index-") as tmp:
            rebuilt = Path(tmp) / name
            bam = dest / name[:-4]
            subprocess.run(["samtools", "index", "-c", "-@", str(threads - 1),
                            "-o", str(rebuilt), str(bam)], check=True, pass_fds=(lock.fileno(),))
            os.replace(rebuilt, idx)
        receipt["outputs"].update(product_stats(dest, [name]))
        write_json(dest / INPUTS, receipt)


def bam_header(path, order):
    result = subprocess.run(["samtools", "view", "--no-PG", "-H", str(path)],
                            check=True, stdout=subprocess.PIPE, text=True)
    lines = result.stdout.splitlines()
    sort = [t[3:] for line in lines if line.startswith("@HD\t") for t in line.split("\t") if t.startswith("SO:")]
    if (sort and sort != [order]) or (order == "queryname" and not sort):
        raise ValueError(f"{path} must be {order} sorted, header has SO={sort}")
    return ([line for line in lines if line.startswith("@SQ\t")],
            sorted(line for line in lines if line.startswith("@RG\t")))


def index_counts(path):
    # Both mapped and unmapped counts (including the '*' row) matter.
    output = subprocess.run(["samtools", "idxstats", str(path)], capture_output=True, text=True, check=True)
    rows = {}
    for line in output.stdout.splitlines():
        chrom, length, mapped, unmapped = line.split("\t")
        if chrom in rows:
            raise ValueError(f"duplicate reference in index for {path}")
        rows[chrom] = (int(length), int(mapped), int(unmapped))
    if "*" not in rows:
        raise ValueError(f"incomplete index statistics for {path}")
    return rows


def check_index_counts(source, directory, spec, metrics):
    matches = index_counts(directory / MATCH)
    rest = index_counts(directory / REST)
    if matches.keys() != source.keys() or rest.keys() != source.keys():
        raise ValueError("split coordinate reference dictionaries differ")
    for ref, (length, mapped, unmapped) in source.items():
        l1, m1, u1 = matches[ref]
        l2, m2, u2 = rest[ref]
        if l1 != length or l2 != length or m1 + m2 != mapped or u1 + u2 != unmapped:
            raise ValueError(f"source and output alignment counts differ on {ref} (check --namesort input)")
    for rows, key in ((matches, "matched_records"), (rest, "remainder_records"), (source, "input_records")):
        if sum(mapped + unmapped for _, mapped, unmapped in rows.values()) != metrics[key]:
            raise ValueError(f"indexed record count differs from template router: {key}")
    if spec["scoring"] and index_counts(directory / SCORE) != matches:
        raise ValueError("called scoring BAM alignment counts differ")
    if spec["full_scoring"] and index_counts(directory / FULL_SCORE) != source:
        raise ValueError("full scoring BAM alignment counts differ")


def prepare_outputs(stage, unit, options, spec, lock):
    # Completed sorts and the native template checkpoint survive worker loss. The native
    # pass writes only name-grouped records; all coordinate sorts are external merges.
    work = stage / "preparation"
    work.mkdir(exist_ok=True)
    if work.is_symlink():
        raise ValueError(f"refusing symlink work directory {work}")
    steps_file = work / "steps.json"
    steps = read_json(steps_file) if steps_file.exists() else {}
    threads = options["threads"]
    sort_threads = min(threads, max(1, options["sort_memory_mib"] // 2))
    common = ["--no-PG", "-@", str(threads - 1)]
    sort_options = ["--no-PG", "-@", str(sort_threads - 1), "-m",
                    f"{options['sort_memory_mib'] // sort_threads}M", "-l", str(options["compression"])]
    tmp = work / "temp"
    # Children inherit the parent lock, so orphaned samtools sorts cannot race cleanup.
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir()

    def run(args):
        command = list(map(str, args))
        print(shlex.join(command), flush=True)
        subprocess.run(command, check=True, pass_fds=(lock.fileno(),))

    def exists_done(path):
        expected = steps.get(str(path.relative_to(stage)))
        if expected is None:
            return False
        if not valid_product(path, expected):
            raise ValueError(f"checkpointed preparation product changed: {path}")
        return True

    def generate(path, args):
        if exists_done(path):
            return
        intermediate = tmp / path.name
        # samtools sort takes -o before its source. For index, the index path
        # is the final positional argument.
        if args[1] == "sort":
            run([*args[:-1], "-o", intermediate, args[-1]])
        else:
            run([*args, intermediate])
        os.replace(intermediate, path)
        steps[str(path.relative_to(stage))] = product_stats(path.parent, [path.name])[path.name]
        write_json(steps_file, steps)

    def sort(src, dst, by_name=False):
        generate(dst, ["samtools", "sort", *sort_options, *(["-n"] if by_name else []),
                       "-T", str(tmp / "runs"), str(src)])

    def build_index(bam):
        idx = Path(str(bam) + ".csi")
        generate(idx, ["samtools", "index", "-c", "-@", str(threads - 1), str(bam)])

    source = Path(unit["bam"])
    src_ref = bam_header(source, "coordinate")
    run(["samtools", "quickcheck", "-v", source])
    # If an input has no index, keep a private one. This also detects order
    # inversions and supplies independent original-record counts.
    candidates = [Path(str(source) + ext) for ext in (".csi", ".bai")]
    candidates.extend(source.with_suffix(ext) for ext in (".csi", ".bai"))
    fresh = next((p for p in candidates if p.is_file() and p.stat().st_mtime_ns >= source.stat().st_mtime_ns), None)
    indexed_source = work / ("indexed.original.bam" if fresh else "original.bam")
    if not indexed_source.is_symlink():
        indexed_source.symlink_to(source)
    elif indexed_source.resolve() != source:
        raise ValueError("source link changed in staging directory")
    if fresh:
        idx = Path(str(indexed_source) + fresh.suffix)
        if not idx.is_symlink():
            idx.symlink_to(fresh)
        elif idx.resolve() != fresh.resolve():
            raise ValueError("source index link changed in staging directory")
    else:
        build_index(indexed_source)
    source_counts = index_counts(indexed_source)

    provided = unit.get("namesort")
    namesort = Path(provided) if provided else work / "input.namesort.bam"
    score_m = work / "called.scoring.namesort.bam"
    score_r = work / "rest.scoring.namesort.bam"
    score_r_coord = work / "rest.scoring.bam"
    native_metrics = work / "native.metrics.json"
    checkpoint = work / CHECKPOINT
    if not native_metrics.exists():
        if not provided:
            sort(source, namesort, by_name=True)
        if bam_header(namesort, "queryname") != src_ref:
            raise ValueError(f"reference dictionary or read groups differ between {source} and {namesort}")
        run(["samtools", "quickcheck", "-v", namesort])
        cells = checkpoint_roster(unit["barcodes"], checkpoint, spec["barcodes"]["sha256"])
        cmd = [options["binary"], "--template-stream", "--bam", namesort, "--barcodes", cells,
               "--matched", stage / MATCH_NAME, "--remainder", stage / REST_NAME,
               "--metrics", native_metrics, "--barcode-mode", options["barcode_mode"],
               "--threads", threads, "--compression", options["compression"], "--checkpoint", checkpoint]
        if spec["allow_no_called"]:
            cmd.append("--allow-no-called")
        if spec["sample_modulus"]:
            cmd.extend(("--sample-modulus", spec["sample_modulus"], "--sampled-background", stage / BACKGROUND))
        if spec["scoring"]:
            cmd.extend(("--scoring-matched", score_m))
        if spec["full_scoring"]:
            cmd.extend(("--scoring-remainder", score_r))
        if options["checkpoint_bytes"] is not None:
            cmd.extend(("--checkpoint-bytes", options["checkpoint_bytes"]))
        if checkpoint.exists():
            cmd.append("--resume")
        else:
            for path in (*(stage / name for name in name_products(spec)), score_m, score_r):
                path.unlink(missing_ok=True)
        run(cmd)

    metrics = read_json(native_metrics)
    check_counts(metrics)
    if (metrics["matched_bytes"] != (stage / MATCH_NAME).stat().st_size or
            metrics["remainder_bytes"] != (stage / REST_NAME).stat().st_size or
            (provided and metrics["input_bytes"] != spec["namesort"]["bytes"])):
        raise ValueError("template-stage byte counts disagree")
    if metrics["input_records"] and not metrics["matched_records"] and not spec["allow_no_called"]:
        raise ValueError("RNA roster matched zero ATAC templates; check the capture and barcode namespace")
    for name, output_name in ((MATCH_NAME, MATCH), (REST_NAME, REST)):
        sort(stage / name, stage / output_name)
        build_index(stage / output_name)
    if spec["scoring"]:
        sort(score_m, stage / SCORE)
        build_index(stage / SCORE)
        score_m.unlink(missing_ok=True)
    if spec["full_scoring"]:
        full = stage / FULL_SCORE
        if not exists_done(full):
            sort(score_r, score_r_coord)
            score_r.unlink(missing_ok=True)
            # -c/-p preserve the original RG/PG identifiers in the two partitions.
            merged = tmp / FULL_SCORE
            run(["samtools", "merge", *common, "-c", "-p", "-l", options["compression"],
                 "-o", merged, stage / SCORE, score_r_coord])
            os.replace(merged, full)
            steps[FULL_SCORE] = product_stats(stage, [FULL_SCORE])[FULL_SCORE]
            write_json(steps_file, steps)
        build_index(full)
        score_r_coord.unlink(missing_ok=True)
    check_index_counts(source_counts, stage, spec, metrics)
    for product in coordinate_products(spec):
        bam_header(stage / product, "coordinate")
    for product in name_products(spec):
        bam_header(stage / product, "queryname")
    run(["samtools", "quickcheck", "-v", *(stage / n for n in (*coordinate_products(spec), *name_products(spec)))])
    # All validations run inside staging. Comparing each complete alignment also
    # detects a stale companion with identical dictionaries and idxstats totals.
    proof = read_json(stage / METRICS).get("partition_verification") if (stage / METRICS).is_file() else None
    if not proof:
        args = [verifier(options["binary"]), "partition", threads, options["barcode_mode"], unit["barcodes"], namesort,
                stage / MATCH_NAME, stage / REST_NAME, source, stage / MATCH, stage / REST]
        proc = subprocess.run(list(map(str, args)), check=True, stdout=subprocess.PIPE, text=True, pass_fds=(lock.fileno(),))
        proof = json.loads(proc.stdout)
    metrics["partition_verification"] = proof
    verified_membership(metrics)
    for key in ("input_bytes", "matched_bytes", "remainder_bytes"):
        metrics["namesort_" + key] = metrics[key]
    metrics.update(input_bytes=spec["bam"]["bytes"], matched_bytes=(stage / MATCH).stat().st_size,
                   remainder_bytes=(stage / REST).stat().st_size,
                   namesort_source=unit.get("namesort"), supplied_namesort=bool(provided),
                   source_check="exact name-group records, independent mate membership and complete coordinate BAM multiset fingerprints")
    write_json(stage / METRICS, metrics)


def split_one(unit, options, lock_stream):
    dest = Path(unit["out_dir"])
    spec = spec_for(unit, options)
    if scientific_spec(unit.get("submitted_inputs", spec)) != scientific_spec(spec):
        raise ValueError(f"Input or split settings changed since this ATAC split was scheduled: {dest}")
    state = inspect(dest, spec)
    if state == "complete":
        print(f"Reusing completed split {dest}", flush=True)
        return
    if state == "repair indexes":
        repair_indexes(dest, options["threads"], lock_stream)
        return

    stage = stage_for(dest)
    stage.mkdir(exist_ok=True)
    if stage.is_symlink():
        raise ValueError(f"refusing symlink staging directory {stage}")
    receipt_path = stage / INPUTS
    if receipt_path.exists():
        receipt = read_json(receipt_path)
        if scientific_spec(receipt.get("inputs")) != scientific_spec(spec):
            raise ValueError(f"staged split at {stage} belongs to a different input pair or split settings. Select a new output directory.")
    else:
        if any(p.name != INPUTS + ".tmp" for p in stage.iterdir()):
            raise ValueError(f"unrecognized staging files at {stage}. Select a new output directory.")
        receipt = {"inputs": spec}
        write_json(receipt_path, receipt)

    if "outputs" not in receipt:
        prepare_outputs(stage, unit, options, spec, lock_stream)
        verify_counts(stage, spec)
        if scientific_spec(spec_for(unit, options)) != scientific_spec(spec):
            raise ValueError(f"input changed during template split: {dest}")
        receipt["outputs"] = product_stats(stage, products(spec))
        write_json(receipt_path, receipt)
    if inspect(stage, spec) != "complete":
        raise ValueError(f"incomplete staged split {stage}")
    jobs = stage / "preparation"
    if jobs.exists():
        shutil.rmtree(jobs)
    extras = set(p.name for p in stage.iterdir()) - {*products(spec), INPUTS}
    if extras:
        raise ValueError(f"unexpected files in staging directory {stage}: {sorted(extras)}")
    os.rename(stage, dest)
    print(f"Published {dest}", flush=True)


def worker(unit, options):
    dest = Path(unit["out_dir"])
    with output_lock(dest, wait=True) as lock:
        split_one(unit, options, lock)
        set_ticket(lock, "")


def active_slurm_tasks():
    result = subprocess.run(["squeue", "--me", "--array", "--noheader", "--format=%i"],
                            text=True, capture_output=True, check=True)
    return set(result.stdout.split())


def render_job(script, tasks_file):
    return """#!/bin/bash -l
set -eo pipefail
module purge
module load miniforge/3 htslib/1.20 samtools/1.20
module list 2>&1
exec python3 %s --array-worker %s "${SLURM_ARRAY_TASK_ID:?}"
""" % (shlex.quote(str(script)), shlex.quote(str(tasks_file)))


def submit(candidates, options, args):
    root = Path(candidates[0]["out_dir"]).parent
    with ExitStack() as locks:
        units = []
        tickets = []
        live = None
        for unit in candidates:
            dest = Path(unit["out_dir"])
            try:
                lock = locks.enter_context(output_lock(dest, wait=False))
            except BlockingIOError:
                print(f"Active split {dest}")
                continue
            if inspect(dest, spec_for(unit, options)) == "complete":
                print(f"Reusing completed split {dest}")
                continue
            ticket = lock.read().strip()
            if ticket:
                if live is None:
                    live = active_slurm_tasks()
                if ticket in live:
                    print(f"Already scheduled {ticket} {dest}")
                    continue
            units.append(unit)
            tickets.append(lock)
        if not units:
            return
        jobs = root / ".split-jobs"
        jobs.mkdir(exist_ok=True)
        run = Path(tempfile.mkdtemp(prefix="run-", dir=jobs))
        script = Path(shutil.copy2(__file__, run))
        binary = Path(options["binary"])
        if binary.is_file() and binary.is_relative_to(Path("/home")):
            # Cluster node home directories are independent.
            shutil.copy2(verifier(binary), run / "atac_bam_verify")
            options = dict(options, binary=shutil.copy2(binary, run))
        tasks_file = run / "tasks.json"
        snapshots = [dict(unit, submitted_inputs=spec_for(unit, options)) for unit in units]
        write_json(tasks_file, dict(units=snapshots, options=options))
        batch = run / "split.sbatch"
        batch.write_text(render_job(script, tasks_file), encoding="utf-8")
        subprocess.run(["bash", "-n", str(batch)], check=True)
        array = f"0-{len(units)-1}"
        command = ["sbatch", "--parsable", "--job-name=atac_cb_split", "--ntasks=1",
                   f"--partition={args.partition}", f"--time={args.time}", f"--mem={args.mem}",
                   f"--cpus-per-task={args.threads}", f"--array={array}", f"--chdir={run}",
                   f"--output={run}/split_%A_%a.out", f"--error={run}/split_%A_%a.err"]
        if args.nodelist:
            command.append(f"--nodelist={args.nodelist}")
        result = subprocess.run([*command, str(batch)], check=True, text=True, stdout=subprocess.PIPE)
        job = result.stdout.strip().split(";")[0]
        if not re.fullmatch(r"\d+", job):
            raise ValueError(f"unexpected sbatch response {result.stdout!r}; inspect the queue before resubmitting")
        for i, lock in enumerate(tickets):
            set_ticket(lock, f"{job}_{i}")
        print(f"Submitted Slurm job {job}. Logs in {run}")


def direct_coordinate(argv):
    """The native binary delegates its legacy coordinate CLI here for external sorting."""
    parser = argparse.ArgumentParser(prog="atac_rna_cb_split")
    for flag in ("native-executable", "bam", "barcodes", "matched", "remainder", "metrics"):
        parser.add_argument("--" + flag, required=True, type=Path)
    parser.add_argument("--namesort", type=Path)
    parser.add_argument("--barcode-mode", choices=("exact", "strip-1"), default="strip-1")
    parser.add_argument("--threads", type=positive, default=1)
    parser.add_argument("--compression", type=int, choices=range(10), default=1)
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--checkpoint-bytes", type=positive)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--allow-no-called", action="store_true")
    args = parser.parse_args(argv)
    if (args.resume or args.checkpoint_bytes is not None) and not args.checkpoint:
        parser.error("--checkpoint is required for --resume and --checkpoint-bytes")
    matched, rest, metrics = (p.absolute() for p in (args.matched, args.remainder, args.metrics))
    exports = {MATCH: matched, REST: rest, MATCH + ".csi": Path(str(matched) + ".csi"),
               REST + ".csi": Path(str(rest) + ".csi"), METRICS: metrics}
    # Keep the name-sorted called and background streams available to consumers
    # of an exported BAM. On the same filesystem the coordinate exports are
    # hard links, so this does not duplicate their bytes.
    publication = matched.with_name(matched.name + ".template-inputs")
    pointers = {key: Path(str(exports[key]) + ".template.json") for key in (MATCH, REST)}
    cp = args.checkpoint.absolute() if args.checkpoint else None
    paths = [args.bam, args.barcodes, publication, *pointers.values(), *exports.values()]
    if args.namesort:
        paths.append(args.namesort)
    if cp:
        paths.append(cp)
    if len({p.resolve() for p in paths}) != len(paths):
        raise ValueError("split input/output paths collide")
    destinations = [*exports.values(), *pointers.values(), *([cp] if cp else [])]
    if any(p.is_symlink() for p in destinations):
        raise ValueError("refusing symlink output or checkpoint")
    if not args.resume and any(p.exists() for p in destinations):
        raise ValueError("output or checkpoint path already exists")
    options = dict(binary=str(args.native_executable.resolve(strict=True)), threads=args.threads,
                   compression=args.compression, barcode_mode=args.barcode_mode,
                   allow_no_called=args.allow_no_called, checkpoint_bytes=args.checkpoint_bytes, sort_memory_mib=1024, scoring=False, full_scoring=False, sample_modulus=None)
    if args.resume and not cp.is_file():
        raise ValueError(f"no split checkpoint to resume: {cp}")
    direct_work(publication, exports, pointers, cp, args, options)


def direct_work(result, exports, pointers, checkpoint, args, options):
    unit = task(args.bam, args.barcodes, result, args.namesort)
    identity = dict(behavior=ROUTING, inputs=spec_for(unit, options),
                    outputs={key: str(path) for key, path in exports.items()})
    with output_lock(result, wait=False) as lock:
        if checkpoint:
            if args.resume:
                previous = read_json(checkpoint)
                previous["inputs"] = scientific_spec(previous.get("inputs"))
                if previous != dict(identity, inputs=scientific_spec(identity["inputs"])):
                    raise ValueError("checkpoint belongs to a different template split")
            else:
                write_json(checkpoint, identity)
        split_one(unit, options, lock)
        ordered = [(key, path) for key, path in exports.items() if key != METRICS]
        ordered.append((METRICS, exports[METRICS]))
        for key, final in ordered:
            src = result / key
            if key in pointers:
                # A published registration may only claim the caller's exact output generation.
                # Write it immediately after its BAM has been produced, before metrics commit.
                pointer = pointers[key]
            else:
                pointer = None
            if final.exists():
                if args.resume and (final.samefile(src) or
                                    (final.stat().st_dev != src.stat().st_dev and filecmp.cmp(final, src, shallow=False))):
                    if pointer:
                        write_export_pointer(pointer, src, final)
                    continue
                raise ValueError(f"output already exists: {final}")
            # link() publishes without overwriting an unrelated file. For an output on
            # another filesystem, copy to a sibling temp and publish it the same way.
            try:
                os.link(src, final)
            except OSError as exc:
                if exc.errno != errno.EXDEV:
                    raise
                with tempfile.NamedTemporaryFile(prefix="." + final.name + ".", dir=final.parent) as temp:
                    with src.open("rb") as stream:
                        shutil.copyfileobj(stream, temp, length=1024 * 1024)
                    temp.flush()
                    os.fsync(temp.fileno())
                    shutil.copymode(src, temp.name)
                    os.link(temp.name, final)
            if pointer:
                write_export_pointer(pointer, src, final)
        if checkpoint:
            checkpoint.unlink()


def write_export_pointer(pointer, product, exported):
    value = {"routing": ROUTING, "product": str(product), "exported": input_stamp(str(exported))}
    if pointer.exists() and read_json(pointer) != value:
        raise ValueError(f"Another ATAC export owns {pointer}")
    write_json(pointer, value)


def partition_source(source):
    exported = Path(source).resolve(strict=True)
    pointer = Path(str(exported) + ".template.json")
    if not pointer.is_file():
        return exported
    value = read_json(pointer)
    if value.get("routing") != ROUTING or value.get("exported") != input_stamp(str(exported)):
        raise ValueError(f"Changed or incompatible standalone ATAC export: {exported}")
    product = Path(value["product"]).resolve(strict=True)
    if product.name not in (MATCH, REST) or not (product.parent / INPUTS).is_file():
        raise ValueError(f"Missing standalone ATAC split companions for {exported}")
    return product


def main():
    if len(sys.argv) == 4 and sys.argv[1] == "--array-worker":
        plan = read_json(Path(sys.argv[2]))
        worker(plan["units"][int(sys.argv[3])], plan["options"])
        return
    if sys.argv[1:2] == ["--native-coordinate"]:
        direct_coordinate(sys.argv[2:])
        return
    args = parse_args()
    units = discover(args)
    options = dict(binary=str(args.binary.resolve()), threads=args.threads, compression=args.compression,
                   barcode_mode=args.barcode_mode, checkpoint_bytes=args.checkpoint_bytes,
                   allow_no_called=args.allow_no_called, sort_memory_mib=args.sort_memory_mib, scoring=True, full_scoring=args.full_scoring,
                   sample_modulus=args.sample_modulus)
    print(f"Split by RNA roster ({args.barcode_mode}), {args.threads} CPUs per BAM, compression {args.compression}")
    candidates = []
    needs_native = False
    for unit in units:
        dest = Path(unit["out_dir"])
        state = inspect(dest, spec_for(unit, options))
        print(f"{state}: {unit['bam']}\n  RNA cells  {unit['barcodes']}\n  output     {dest}")
        if state != "complete":
            candidates.append(unit)
            if state == "split" and not (stage_for(dest) / METRICS).is_file():
                needs_native = True
    if not candidates or not (args.submit or args.run_local):
        return
    if needs_native and (not args.binary.is_file() or not os.access(args.binary, os.X_OK)):
        raise ValueError(f"native splitter is not executable: {args.binary.resolve()}")
    if args.submit:
        print(f"Slurm {args.partition}, {args.mem}, {args.time}", flush=True)
        submit(candidates, options, args)
    else:
        for unit in candidates:
            worker(unit, options)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        sys.exit(f"split failed: {error}")
