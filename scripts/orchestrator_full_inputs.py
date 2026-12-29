"""Check the effective mapping inputs and donor menus for a full reconciliation."""
import csv
import gzip
import re
from pathlib import Path

from atac_mate_inputs import coordinate_index
import orchestrate_atac_rna_cb_split as split
from swap_audit_lib import canonical_identity


def _required(path, label):
    if not path or not Path(path).is_file() or not Path(path).stat().st_size:
        raise ValueError(f"Missing or empty {label}: {path}")
    return Path(path)


def _called_barcodes(path):
    barcodes = {}
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as handle:
        for row, line in enumerate(handle, 1):
            barcode = line.rstrip("\r\n")
            if not re.fullmatch(r"[ACGT]{16}(?:-[1-9][0-9]*)?", barcode):
                raise ValueError(f"{path}:{row}: invalid RNA-called barcode {barcode!r}")
            if barcode[:16] in barcodes:
                raise ValueError(f"{path}:{row}: duplicate 16-base RNA-called barcode {barcode[:16]}")
            barcodes[barcode[:16]] = barcode.removesuffix("-1")
    if not barcodes:
        raise ValueError(f"Empty called-cell list: {path}")
    return barcodes


def _check_mapping(core, args, lib, seen):
    rna = _required(core.get_bam_path(lib), "RNA BAM")
    atac = _required(core.get_identity_atac_bam(lib, args), "ATAC BAM")
    demux_atac = _required(core.get_atac_demux_bam(lib, args), "ATAC demux BAM")
    if not demux_atac.samefile(atac):
        raise ValueError(f"ATAC demux and reconciliation select different BAMs: {demux_atac}, {atac}")
    namesort = _required(atac.with_name("atac_namesort.bam"), "name-sorted ATAC BAM")
    whitelist = _required(core.get_atac_demux_whitelist(lib, args), "ATAC called-cell list")
    split.check_capture(atac, whitelist, namesort)
    split.check_capture(atac, rna, namesort)
    partitions = {split.MATCH, split.REST, split.SCORE, split.FULL_SCORE,
                  split.MATCH_NAME, split.REST_NAME, split.BACKGROUND}
    for path in (atac, namesort):
        if split.partition_source(path).name in partitions:
            raise ValueError(f"Expected the full ATAC input, found a split or derived BAM: {path}")
    for label, path in (("RNA", rna), ("coordinate ATAC", atac), ("name-sorted ATAC", namesort)):
        info = path.stat()
        identity = (info.st_dev, info.st_ino)
        if identity in seen:
            raise ValueError(f"{label} BAM also used as {seen[identity]}: {path}")
        seen[identity] = f"lib{lib} {label}"
    for path in (rna, atac):
        _required(coordinate_index(path), f"BAI/CSI for {path}")
    rna_cells = _required(core.get_filtered_barcodes(lib), "RNA called-cell list")
    cells = _called_barcodes(rna_cells)
    if not whitelist.samefile(rna_cells) and _called_barcodes(whitelist) != cells:
        raise ValueError(f"Different RNA-called cells selected for RNA and ATAC: {rna_cells}, {whitelist}")


def _read_pools(path):
    pools = {}
    with open(path, encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not {"library_id", "cell_identities"}.issubset(rows.fieldnames or ()):
            raise ValueError(f"{path}: expected library_id and cell_identities columns")
        for row in rows:
            raw_lib = (row["library_id"] or "").strip()
            if not re.fullmatch(r"[1-9][0-9]*", raw_lib):
                raise ValueError(f"{path}:{rows.line_num}: invalid library roster row")
            lib = int(raw_lib)
            labels = [label.strip() for label in (row["cell_identities"] or "").split(",")]
            if any(not re.fullmatch(r"[A-Za-z0-9_.-]+(?:\+[A-Za-z0-9_.-]+)?", x) for x in labels):
                raise ValueError(f"{path}:{rows.line_num}: invalid identity in library {lib}")
            identities = {canonical_identity(x) for x in labels}
            if lib in pools or len(identities) != len(labels):
                raise ValueError(f"{path}:{rows.line_num}: duplicate library or genotype for library {lib}")
            pools[lib] = identities
    return pools


def _require_menu(label, expected, actual):
    if actual != expected:
        raise ValueError(f"{label} disagrees with pool_combinations.tsv: "
                         f"missing {sorted(expected - actual)}, additional {sorted(actual - expected)}")


def _check_rosters(core, args, libraries):
    import pandas as pd

    pools = _read_pools(core.get_expected_pool_metadata())
    if set(pools) != set(libraries):
        raise ValueError(f"Expected pool coverage differs from the selected libraries: "
                         f"missing {sorted(set(libraries) - set(pools))}, "
                         f"additional {sorted(set(pools) - set(libraries))}")
    physical = pd.read_excel(core.IDENTITY_LIBRARY_CONVERSIONS_XLSX, sheet_name="LibUID",
                             usecols=["LibNum", "WGS_Key"]).dropna(how="all")
    problems = []
    for lib in libraries:
        try:
            expected = pools[lib]
            membership = physical.loc[physical["LibNum"] == lib, "WGS_Key"]
            _require_menu("LibUID", expected, {canonical_identity(str(row)) for row in membership})
            lines = _required(core.get_expected_lines(lib, create=False), "generated RNA expected lines")
            _require_menu(str(lines), expected, {canonical_identity(x) for x in lines.read_text().splitlines()})
            donors = {donor for genotype in expected for donor in genotype.split("+")}
            default = _required(core.get_individual_ambient_candidates(lib, create=False),
                                "generated RNA ambient donor list")
            files = {default}
            if args.atac_ambient_source_file:
                files.add(_required(core._identity_expand_path(args.atac_ambient_source_file, lib),
                                    "configured ATAC ambient donor list"))
            for path in files:
                _require_menu(str(path), donors, set(path.read_text().splitlines()))
        except (ValueError, OSError) as error:
            problems.append(f"lib{lib}: {error}")
    return problems


def validate_full_inputs(core, args, libraries):
    """Use the same file selectors as the native jobs, without scanning alignments."""
    problems = []
    seen = {}
    for lib in libraries:
        try:
            _check_mapping(core, args, lib, seen)
        except (OSError, EOFError, ValueError, RuntimeError) as error:
            problems.append(f"lib{lib}: {error}")
    if args.identity_require_mt:
        for path in (args.mt_panel, args.mt_site_manifest, args.mt_haplotype_groups, args.mt_haplotype_pairwise):
            if not core.check_file_exists(path):
                problems.append(f"Required mitochondrial identity input missing or empty: {path}")
        if not any(core.check_file_exists(str(args.mt_panel) + suffix) for suffix in (".csi", ".tbi")):
            problems.append(f"Index for mitochondrial identity panel missing or empty: {args.mt_panel}")
    try:
        problems.extend(_check_rosters(core, args, libraries))
    except (ImportError, KeyError, OSError, ValueError) as error:
        problems.append(f"Full-run donor rosters: {error}")
    return problems
