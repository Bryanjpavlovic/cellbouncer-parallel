"""Build and verify one shared interindividual donor SNP panel from two indexed BCFs."""
import argparse
from collections import Counter
from contextlib import closing
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


SCHEMA = "interindividual_snp_union_v1"
PANEL = "interindividual_union.bcf"


def stamp(path, final_path=None):
    path = Path(path).resolve(strict=True)
    s = path.stat()
    if not path.is_file() or not s.st_size:
        raise ValueError(f"Empty or missing input: {path}")
    return dict(path=str(final_path or path), size=s.st_size, ino=s.st_ino,
                mtime_ns=s.st_mtime_ns)


def index_path(path):
    return Path(str(path) + ".csi")


def verify_counts(c):
    if any(type(c[k]) is not int or c[k] < 0 for k in
           ("rna", "atac", "rna_only", "atac_only", "shared", "union")):
        raise ValueError("Invalid SNP counts in union receipt")
    if (min(c["rna"], c["atac"]) < 1 or c["rna"] != c["rna_only"] + c["shared"]
            or c["atac"] != c["atac_only"] + c["shared"]
            or c["union"] != c["rna_only"] + c["atac_only"] + c["shared"]):
        raise ValueError("Input, overlap and union counts do not reconcile")


def validate_union(panel, rna=None, atac=None, *, verify_source_files=True):
    """Cheap launch/worker verification; optionally bind receipt to both expected parent panels."""
    panel = Path(panel).resolve()
    if panel.name != PANEL:
        raise ValueError(f"Expected a published {PANEL}: {panel}")
    receipt = json.loads((panel.parent / "union.json").read_bytes())
    if receipt["schema"] != SCHEMA or receipt["status"] != "complete":
        raise ValueError(f"Invalid interindividual union receipt for {panel}")
    verify_counts(receipt["counts"])
    samples = receipt["samples"]
    if not samples or len(set(samples)) != len(samples):
        raise ValueError("Missing or repeated donor IDs in union receipt")
    if receipt["output"] != stamp(panel) or receipt["output_index"] != stamp(index_path(panel)):
        raise ValueError(f"Published union or CSI changed: {panel}")
    if not verify_source_files:
        # The frozen run binds this receipt by digest. Workers read the union and its index.
        return receipt
    for kind, expected in (("rna", rna), ("atac", atac)):
        old = receipt["inputs"][kind]
        parent = Path(old["path"])
        if expected is not None and parent != Path(expected).resolve():
            raise ValueError(f"Union was built using a different {kind.upper()} panel: {parent}")
        if old != stamp(parent) or receipt["input_indexes"][kind] != stamp(index_path(parent)):
            raise ValueError(f"Source {kind.upper()} panel or CSI changed after union build: {parent}")
    return receipt


def index_count(path):
    value = subprocess.check_output(["bcftools", "index", "-n", str(path)], text=True).strip()
    if not value.isdigit() or int(value) < 1:
        raise ValueError(f"Missing positive CSI variant count for {path}: {value}")
    return int(value)


def merged_header(rna, atac):
    samples = list(rna.samples)
    if not samples or len(set(samples)) != len(samples) or samples != list(atac.samples):
        raise ValueError("RNA and ATAC donor sample lists or their order differ")
    if list(rna.contigs) != list(atac.contigs):
        raise ValueError("Chromosome dictionaries differ between the two panels; check reference and order")
    for name in rna.contigs:
        if rna.contigs[name].length != atac.contigs[name].length:
            raise ValueError(f"Contig lengths differ for {name}")
    for kind in ("formats", "info"):
        left, right = getattr(rna, kind), getattr(atac, kind)
        for name in set(left) & set(right):
            a, b = left[name], right[name]
            if (a.type, a.number) != (b.type, b.number):
                raise ValueError(f"Incompatible {kind}/{name} type or cardinality in the two headers")
    if "GT" not in rna.formats or "GT" not in atac.formats:
        raise ValueError("Both interindividual panels must declare donor GT")
    header = rna.copy()
    header.merge(atac)
    return header


def equivalent_value(left, right):
    if left == right:
        return True
    if isinstance(left, tuple) and isinstance(right, tuple):
        return len(left) == len(right) and all(equivalent_value(x,y) for x,y in zip(left,right))
    return (isinstance(left, float) and isinstance(right, float)
            and math.isnan(left) and math.isnan(right))


def compare_records(a, b):
    locus = f"{a.contig}:{a.pos}"
    if a.alleles != b.alleles:
        raise ValueError(f"Conflicting alleles at {locus}: {a.alleles} versus {b.alleles}. "
                         "CellBouncer's allele reader keys SNPs by position")
    if not equivalent_value(a.qual, b.qual) or set(a.filter) != set(b.filter):
        raise ValueError(f"QUAL or FILTER differs at shared SNP {locus}")
    fa, fb = tuple(a.format), tuple(b.format)
    if set(fa) != set(fb):
        raise ValueError(f"Donor FORMAT fields differ at shared SNP {locus}: {fa} versus {fb}")
    # These two panel generators normally emit GT alone. HTSlib formats phased,
    # missing and polyploid GTs losslessly in C; avoid a Python call per donor.
    if fa == fb == ("GT",):
        if str(a).split("\t", 8)[8] != str(b).split("\t", 8)[8]:
            raise ValueError(f"Donor genotypes or phasing differ at shared SNP {locus}")
    else:
        for donor in a.samples:
            av, bv = a.samples[donor], b.samples[donor]
            if av.phased != bv.phased or any(not equivalent_value(av[k], bv[k]) for k in fa):
                raise ValueError(f"Donor GT, phase or FORMAT differs at shared SNP {locus} for {donor}")


def records(source, kind, counts):
    last = None
    last_snp = None
    previous = None
    counts[kind + "_non_snp_excluded"] = 0
    for variant in source:
        position = (variant.rid, variant.start)
        if last is not None and position < last:
            raise ValueError(f"{kind.upper()} panel is out of order at {variant.contig}:{variant.pos}")
        last = position
        counts[kind + "_records"] += 1
        alleles = variant.alleles
        if not alleles:
            raise ValueError(f"Absent allele definition at {variant.contig}:{variant.pos}")
        ref, *alts = alleles
        if ref not in BASES or not any(alt in BASES and alt != ref for alt in alts):
            # The requested union consists of donor SNPs. Indels, symbolic
            # alleles and nonvariant records do not enter either SNP scorer.
            counts[kind + "_non_snp_excluded"] += 1
            continue
        if len(alts) != 1 or "GT" not in variant.format:
            raise ValueError(f"{kind.upper()} source SNP is multiallelic or lacks a donor GT field "
                             f"at {variant.contig}:{variant.pos}")
        if last_snp == position:
            compare_records(previous, variant)
            continue
        last_snp, previous = position, variant
        yield position, variant


BASES = frozenset(("A", "C", "G", "T"))


def merge_files(rna, atac, target, threads):
    import pysam
    counts = Counter()
    sites = hashlib.sha256()
    # One main thread and up to three independent HTSlib file handles.
    helpers = max(0, (threads - 1) // 3)
    with pysam.VariantFile(str(rna), threads=1+helpers) as left, \
            pysam.VariantFile(str(atac), threads=1+helpers) as right:
        if not left.is_bcf or not right.is_bcf:
            raise ValueError("Both published SNP inputs must be BCF")
        header = merged_header(left.header, right.header)
        donors = list(header.samples)
        # Indexed BCF stores the contig index from its header. Both source
        # dictionaries were compared above, including order and lengths.
        contigs = [(c + "\t").encode() for c in header.contigs]
        with pysam.VariantFile(str(target), "wb", header=header, threads=1+helpers) as dest:
            rstream, astream = records(left, "rna", counts), records(right, "atac", counts)
            r, a = next(rstream, None), next(astream, None)
            while r is not None or a is not None:
                advance_r = a is None or r is not None and r[0] <= a[0]
                advance_a = r is None or a is not None and a[0] <= r[0]
                if advance_r and advance_a:
                    compare_records(r[1], a[1])
                    kind, current = "shared", r[1]
                elif advance_r:
                    kind, current = "rna_only", r[1]
                else:
                    kind, current = "atac_only", a[1]
                # Shared loci use RNA selection INFO. Donor FORMAT and the QUAL
                # used in CellBouncer's SNP filter were verified above.
                rid, start = current.rid, current.start
                ref, alt = current.alleles
                sites.update(contigs[rid] + f"{start+1}\t{ref}\t{alt}\n".encode())
                current.translate(dest.header)
                dest.write(current)
                counts[kind] += 1
                if advance_r:
                    r = next(rstream, None)
                if advance_a:
                    a = next(astream, None)
    for k in ("shared","rna_only","atac_only"):
        counts.setdefault(k, 0)
    counts["rna"] = counts["rna_only"] + counts["shared"]
    counts["atac"] = counts["atac_only"] + counts["shared"]
    counts["union"] = counts["rna"] + counts["atac_only"]
    verify_counts(counts)
    return counts, donors, sites.hexdigest()


def site_digest(panel):
    digest = hashlib.sha256()
    with subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\n", str(panel)],
                          stdout=subprocess.PIPE) as proc:
        with closing(proc.stdout) as stream:
            while block := stream.read(2**20):
                digest.update(block)
        if proc.wait() != 0:
            raise ValueError(f"Could not verify ordered site keys in {panel}")
    return digest.hexdigest()


def build(rna, atac, directory, threads):
    rna, atac = Path(rna).resolve(strict=True), Path(atac).resolve(strict=True)
    directory = Path(directory).resolve()
    if threads < 1 or rna.samefile(atac):
        raise ValueError("Choose a positive thread count and distinct RNA and ATAC source panels")
    directory.parent.mkdir(parents=True, exist_ok=True)
    with directory.with_suffix(directory.suffix + ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if directory.exists():
            return validate_union(directory / PANEL, rna, atac)
        source_paths = {"rna": rna, "atac": atac}
        inputs = {k: stamp(p) for k,p in source_paths.items()}
        indexes = {k: stamp(index_path(p)) for k,p in source_paths.items()}
        indexed = {k: index_count(p) for k,p in source_paths.items()}
        tmp = Path(tempfile.mkdtemp(prefix=f".{directory.name}.", dir=directory.parent))
        try:
            panel = tmp / PANEL
            counts, samples, expected_digest = merge_files(rna, atac, panel, threads)
            for k,n in indexed.items():
                if counts[k + "_records"] != n:
                    raise ValueError(f"{k.upper()} source CSI count {n} differs from {counts[k+'_records']} observed records")
            subprocess.run(["bcftools", "index", "--csi", "--threads", str(max(0,threads-1)), str(panel)], check=True)
            if index_count(panel) != counts["union"] or site_digest(panel) != expected_digest:
                raise ValueError("Indexed union disagrees with expected exact ordered CHROM,POS,REF,ALT membership")
            for k,p in source_paths.items():
                if inputs[k] != stamp(p) or indexes[k] != stamp(index_path(p)):
                    raise ValueError(f"{k.upper()} parent panel or index changed during union construction")
            published = directory / PANEL
            result = dict(schema=SCHEMA, status="complete", samples=samples, counts=dict(counts),
                          inputs=inputs, input_indexes=indexes, output=stamp(panel, published),
                          output_index=stamp(index_path(panel), index_path(published)),
                          ordered_site_sha256=expected_digest,
                          shared_record_policy="identical donor FORMAT, QUAL, FILTER and alleles; RNA selection INFO retained")
            (tmp / "union.json").write_text(json.dumps(result, indent=2) + "\n")
            # mkdtemp directories default to private even when shared group access is requested.
            os.chmod(tmp, directory.parent.stat().st_mode & 0o0777)
            os.rename(tmp, directory)
        finally:
            if tmp.exists():
                shutil.rmtree(tmp)
        return validate_union(directory / PANEL, rna, atac)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rna", type=Path)
    p.add_argument("--atac", type=Path)
    p.add_argument("--from-run-parameters", type=Path, help="Use the original full-run profile to select both source panels")
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--threads", type=int, default=8)
    a = p.parse_args()
    if a.from_run_parameters and (a.rna or a.atac):
        p.error("Use --from-run-parameters by itself or provide both --rna and --atac")
    if not a.from_run_parameters and not (a.rna and a.atac):
        p.error("Both --rna and --atac or --from-run-parameters are required")
    try:
        if a.from_run_parameters:
            profile = json.loads(a.from_run_parameters.read_bytes())["project"]
            a.rna = Path(profile["NOMITO_PANEL_DIR"]) / "tet.vars.downsampled_20M.bcf"
            a.atac = Path(profile["DEFAULT_JOINT_DOUBLET_ATAC_VCF"])
        receipt = build(a.rna, a.atac, a.output_dir, a.threads)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        p.exit(1, f"Interindividual SNP union failed: {error}\n")
    print(json.dumps(dict(panel=receipt["output"]["path"], counts=receipt["counts"]), indent=2))


if __name__ == "__main__":
    main()
