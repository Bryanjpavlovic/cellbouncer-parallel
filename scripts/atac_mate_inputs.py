#!/usr/bin/env python3
"""Select template-resolved ATAC scoring inputs and keep their preparation resumable."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import orchestrate_atac_rna_cb_split as split


def signature(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def coordinate_index(bam):
    path = Path(bam)
    for index in (Path(str(path) + ".bai"), Path(str(path) + ".csi"), path.with_suffix(".bai"), path.with_suffix(".csi")):
        if index.is_file():
            return index
    if path.is_symlink():
        return coordinate_index(path.resolve(strict=True))
    return Path(str(path) + ".bai")


def direct_cache_key(inputs, args):
    # Sharded refresh and the independent ATAC_DEMUX entry point have distinct
    # publication receipts. An old count set cannot acquire one by being present.
    content = {}
    for label in ("bam", "main_vcf", "whitelist", "roster"):
        path = Path(inputs[label]).resolve()
        content[label] = split.input_stamp(str(path)) if path.is_file() else str(path)
    for label in ("whitelist", "roster"):
        p = Path(inputs[label]); content[label+"_sha256"] = split.roster_digest(p) if p.is_file() else None
    bam = Path(inputs["bam"]).resolve()
    if bam.is_file():
        bam = split.partition_source(bam)
    for p in (Path(inputs["bam"]).with_name("atac_namesort.bam"), bam.parent / split.INPUTS):
        if p.is_file():
            content[str(p.resolve())] = split.input_stamp(str(p.resolve()))
    knobs = ("variant_qual", "doublet_rate", "error_ref", "error_alt", "error_sigma",
             "min_mapq", "exclude_flags", "runner_ups", "close_threshold")
    settings = [getattr(args, "atac_demux_" + key) for key in knobs]
    return signature([split.ROUTING, content, settings])


def prepared_partition(source, roster):
    """Find the original-tag called BAM and its control stream from one publication."""
    bam = split.partition_source(source)
    if bam.name not in (split.MATCH, split.SCORE, split.FULL_SCORE, split.REST):
        return None
    if not (bam.parent / split.INPUTS).is_file():
        raise ValueError(f"ATAC partition has no current publication receipt. Recreate it from the full source BAM: {bam}")
    receipt = split.read_json(bam.parent / split.INPUTS)
    spec = receipt["inputs"]
    if spec.get("routing") != split.ROUTING or spec.get("schema") != split.SCHEMA:
        raise ValueError(f"Legacy record-wise ATAC partition requires a fresh template split: {bam}")
    if bam.name == split.REST:
        raise ValueError(f"The ATAC remainder cannot supply called-cell evidence: {bam}")
    if split.roster_digest(roster) != spec["barcodes"]["sha256"]:
        raise ValueError(f"RNA-called roster does not match this ATAC partition: {bam}")
    for key in ("bam", "namesort"):
        source_stamp = spec.get(key)
        if source_stamp and split.input_stamp(source_stamp["path"]) != source_stamp:
            raise ValueError(f"Original ATAC {key} changed since split preparation: {bam}")
    for name in (bam.name, split.MATCH_NAME, split.REST_NAME, split.METRICS):
        if not split.valid_product(bam.parent / name, receipt["outputs"].get(name, {})):
            raise ValueError(f"Missing or changed template split product: {bam.parent / name}")
    split.verify_counts(bam.parent, spec)
    return spec


def scientific_view(record, kind):
    if not isinstance(record, dict):
        return None
    legacy = ("verifier_sha256",) if kind == "pair" else ("worker", "verifier")
    return {key: value for key, value in record.items() if key not in legacy}


def view_directory(work, kind, identity):
    work = Path(work)
    target = work / (kind + "-" + signature(identity))
    filename, field = ("verified.json", "inputs") if kind == "pair" else ("ready.json", "identity")
    if (target / filename).is_file():
        return target
    # Older completed views have a different directory name. Validate the recorded
    # directory key and every scientific input before reusing their actual files.
    for receipt in sorted(work.glob(kind + "-*/" + filename)):
        try:
            previous = split.read_json(receipt)[field]
        except (OSError, ValueError, KeyError, TypeError):
            continue
        if (scientific_view(previous, kind) == identity
                and receipt.parent.name == kind + "-" + signature(previous)):
            return receipt.parent
    return target


def verify_pair(coord, names, work, binary, threads, verified_partition=None):
    """Bind the complete alignment-content comparison to the actual source generations."""
    coord, names = (Path(p).resolve(strict=True) for p in (coord, names))
    identity = {"routing": split.ROUTING,
                "coordinate": split.input_stamp(str(coord)), "namesort": split.input_stamp(str(names))}
    root = view_directory(work, "pair", identity)
    root.mkdir(parents=True, exist_ok=True)
    ready = root / "verified.json"
    with split.output_lock(root, True) as lock:
        if ready.exists():
            result = split.read_json(ready)
            if scientific_view(result.get("inputs"), "pair") != identity or not result["result"]["input_digest"].startswith("bam-multiset-v1:"):
                raise ValueError(f"Invalid source-pair receipt: {ready}")
            return identity
        if split.bam_header(coord, "coordinate") != split.bam_header(names, "queryname"):
            raise ValueError("Coordinate and name-sorted ATAC inputs have different sequence or read-group headers")
        if verified_partition is not None:
            # The partition verifier already compared both ORIGINAL alignment multisets.
            # Reuse only this proof. The full control still scores the original name stream.
            directory = Path(verified_partition)
            receipt = split.read_json(directory / split.INPUTS)
            spec = receipt["inputs"]
            if (spec["routing"] != split.ROUTING or spec["schema"] != split.SCHEMA or
                    spec["bam"] != identity["coordinate"] or spec["namesort"] != identity["namesort"] or
                    not split.valid_product(directory / split.METRICS, receipt["outputs"].get(split.METRICS, {}))):
                raise ValueError("Partition receipt does not verify this original BAM pair")
            metrics = split.read_json(directory / split.METRICS)
            split.verified_membership(metrics)
            split.write_json(ready, {"inputs": identity, "result": metrics["partition_verification"],
                                     "partition_receipt": str((directory / split.INPUTS).resolve())})
            return identity
        result = subprocess.run([str(split.verifier(binary)), "pair", str(threads), str(coord), str(names)],
                                check=True, stdout=subprocess.PIPE, text=True, pass_fds=(lock.fileno(),))
        if identity["coordinate"] != split.input_stamp(str(coord)) or identity["namesort"] != split.input_stamp(str(names)):
            raise ValueError("ATAC input changed during content verification")
        split.write_json(ready, {"inputs": identity, "result": json.loads(result.stdout)})
    return identity


def linked_inputs(source, roster, namesort=None, background=None, sample_modulus=16, barcode_map=None,
                  *, verify_work=None, threads=1, binary=None):
    split.check_capture(source, roster, namesort)
    src = split.partition_source(source)
    spec = prepared_partition(src, roster)
    if spec is not None:
        if src.name == split.FULL_SCORE or barcode_map:
            # A raw barcode remapped to a caller barcode may live in the remainder.
            # Re-extract full evidence under the explicit mapping in this case.
            full_names = spec.get("namesort")
            if full_names:
                if split.input_stamp(full_names["path"]) != full_names:
                    raise ValueError("Original name-sorted BAM has changed since split preparation")
                return Path(full_names["path"]), None
            candidate = Path(spec["bam"]["path"]).with_name("atac_namesort.bam")
            if verify_work:
                verify_pair(spec["bam"]["path"], candidate, verify_work, binary, threads)
            return candidate.resolve(strict=True), None
        called, rest = src.parent / split.MATCH_NAME, src.parent / split.REST_NAME
        if sample_modulus and sample_modulus == spec.get("sample_modulus"):
            rest = src.parent / split.BACKGROUND
            receipt = split.read_json(src.parent / split.INPUTS)
            if not split.valid_product(rest, receipt["outputs"].get(rest.name, {})):
                raise ValueError(f"Missing or changed sampled-control BAM: {rest}")
        if background:
            explicit = Path(background).resolve(strict=True)
            if explicit.samefile(src.parent / split.REST_NAME):
                rest = explicit
            elif not rest.samefile(explicit):
                raise ValueError("Linked evidence requires controls from the same split and sampling modulus")
        return called, rest
    names = Path(namesort) if namesort else Path(source).with_name("atac_namesort.bam")
    if background:
        raise ValueError("A separate background BAM requires a published called/remainder partition")
    if verify_work:
        verify_pair(src, names, verify_work, binary, threads)
    return names, None


def scoring_bam(source, roster, namesort, work, binary, threads, barcode_mode=None, *, verified_partition=None):
    split.check_capture(source, roster, namesort)
    src = split.partition_source(source)
    spec = prepared_partition(src, roster)
    if spec:
        if src.name in (split.FULL_SCORE, split.SCORE):
            return split.validated_scoring_view(src, roster, barcode_mode)
        scoring = src.parent / split.SCORE
        if scoring.is_file():
            return split.validated_scoring_view(scoring, roster, barcode_mode)
        namesort = src.parent / split.MATCH_NAME

    # A raw full BAM only needs one scoring view. Commit the name-group pass
    # separately, so restarting the coordinate sort never reclassifies all reads.
    names = Path(namesort) if namesort else Path(source).with_name("atac_namesort.bam")
    names = names.resolve(strict=True) if names.is_file() else None
    mode = spec["barcode_mode"] if spec else barcode_mode or "strip-1"
    if barcode_mode is not None and barcode_mode != mode:
        raise ValueError("Scoring barcode mode differs from the partition receipt")
    proof = verify_pair(src, names, work, binary, threads, verified_partition) if names and spec is None else None
    coord_stamp = proof["coordinate"] if proof else split.input_stamp(str(src))
    name_stamp = (proof["namesort"] if proof else split.input_stamp(str(names))) if names else None
    identity = {"routing": split.ROUTING, "coord": coord_stamp, "names": name_stamp,
                "roster": split.roster_digest(roster), "mode": mode}
    root = view_directory(work, "score", identity)
    root.mkdir(parents=True, exist_ok=True)
    named = root / "resolved.namesort.bam"
    final = root / "resolved.bam"
    index = Path(str(final) + ".csi")
    receipt = root / "ready.json"
    with split.output_lock(root, True) as lock:
        def run(*args):
            # If the Python worker is killed, its native child owns the lock
            # until it stops writing. A retry can then reuse its checkpoint.
            subprocess.run([str(a) for a in args], check=True, pass_fds=(lock.fileno(),))
        if receipt.exists():
            manifest = split.read_json(receipt)
            if scientific_view(manifest["identity"], "score") == identity and all(
                split.valid_product(p, manifest["outputs"].get(p.name, {})) for p in (final, index)
            ):
                return final
            raise ValueError(f"Changed published ATAC scoring view: {root}")
        sort_tmp = root / "sort.tmp"
        if sort_tmp.exists():
            shutil.rmtree(sort_tmp)
        sort_tmp.mkdir()
        extra = max(0, int(threads) - 1)
        raw_names = root / "source.namesort.bam"
        if names is None:
            if not raw_names.is_file():
                tmp = root / "source.partial.bam"
                run("samtools", "sort", "-n", "-@", extra, "-l", 1, "-m", "256M", "-T", sort_tmp / "query",
                    "-o", tmp, src)
                os.replace(tmp, raw_names)
            names = raw_names
        if split.bam_header(src, "coordinate") != split.bam_header(names, "queryname"):
            raise ValueError("Coordinate and name-sorted ATAC inputs have different sequence or read-group headers")
        metrics = root / "resolve.json"
        checkpoint = root / "resolve.ckpt"
        if not metrics.is_file():
            if not checkpoint.exists():
                named.unlink(missing_ok=True)
            cells = split.checkpoint_roster(roster, checkpoint, identity["roster"])
            cmd = [binary, "--template-stream", "--bam", names, "--barcodes", cells,
                   "--score-only", named, "--metrics", metrics, "--checkpoint", checkpoint,
                   "--threads", threads, "--barcode-mode", mode]
            if checkpoint.exists():
                cmd.append("--resume")
            run(*cmd)
        tmp = root / "coordinate.partial.bam"
        run("samtools", "sort", "-@", extra, "-l", 1, "-m", "256M", "-T", sort_tmp / "coordinate", "-o", tmp, named)
        run("samtools", "index", "-@", extra, "-c", "-o", str(tmp) + ".csi", tmp)
        run("samtools", "quickcheck", "-v", tmp)
        if split.index_counts(src) != split.index_counts(tmp):
            raise ValueError("Coordinate and resolved ATAC inputs differ in indexed per-reference read counts")
        if split.input_stamp(str(src)) != identity["coord"] or (
                identity["names"] and split.input_stamp(str(names)) != identity["names"]):
            raise ValueError("Source BAM changed during scoring-view construction")
        if split.roster_digest(roster) != identity["roster"]:
            raise ValueError("RNA barcode roster changed during scoring-view construction")
        os.replace(tmp, final)
        os.replace(str(tmp) + ".csi", index)
        split.write_json(receipt, {"identity": identity, "outputs": split.product_stats(root, [final.name, index.name])})
        for scratch in (named, raw_names, checkpoint, checkpoint.with_name(checkpoint.name + ".roster")):
            scratch.unlink(missing_ok=True)
        sort_tmp.rmdir()
    return final


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("bam", "roster", "work", "binary"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--threads", type=int, required=True)
    argv = sys.argv[1:]
    separator = argv.index("--")
    args = parser.parse_args(argv[:separator])
    command = argv[separator + 1:]
    selected = scoring_bam(args.bam, args.roster, None, args.work, args.binary, args.threads)
    location = command.index("-b") + 1
    command[location] = str(selected)
    subprocess.run(command, check=True)
