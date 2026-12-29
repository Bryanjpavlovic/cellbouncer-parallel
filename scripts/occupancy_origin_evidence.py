"""Read shared fluoro Gene Expression UMIs and the matched barcode's RNA depth."""
import gzip
from io import BufferedReader, BytesIO
from pathlib import Path
import re

from occupancy_population import capture_barcode_key


SHARED_CASSETTE_ID = "fluoro"
MARKER_FIELDS = ("marker_assay_status", "marker_source", "marker_shared_cassette_umis",
                 "marker_shared_cassette_status", "marker_cell_total_gene_umis")


def _library(value):
    match = re.fullmatch(r"(?:lib|Tet_2025_Multiome-RNA_)?([1-9]\d*)", str(value).strip(), re.I)
    return "lib" + match[1] if match else ""


def _barcode(value, lib):
    # Resolve a qualified barcode only inside its reported capture. Never strip
    # unknown GEM-well or library suffixes, which could merge different cells.
    stem, group = capture_barcode_key(str(value).strip(), lib)
    if group is None:
        return ""
    return stem if group == 1 else f"{stem}-{group}"


def _mex_file(folder, name):
    for path in (folder / (name + ".gz"), folder / name):
        if path.is_file():
            return path
    return None


def _open(path, mode):
    return gzip.open(path, mode) if path.suffix == ".gz" else path.open(mode)


def _marker_rows(path):
    index = None
    status = "FEATURE_NOT_FOUND"
    non_gene_rows = set()
    typed = True
    n = 0
    with _open(path, "rt") as source:
        for n, line in enumerate(source, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 2 or not fields[0]:
                raise ValueError(f"Incomplete MEX feature at row {n}")
            feature_id, name = fields[:2]
            kind = fields[2] if len(fields) > 2 else ""
            if not kind:
                typed = False
            elif kind.casefold() != "gene expression":
                non_gene_rows.add(n)
            if feature_id == SHARED_CASSETTE_ID:
                if index is not None:
                    raise ValueError(f"Repeated fluoro feature at row {n}")
                index = n
                status = "FEATURE_PRESENT" if kind == "Gene Expression" else "FEATURE_TYPE_MISMATCH"
            elif status == "FEATURE_NOT_FOUND" and SHARED_CASSETTE_ID in (name.casefold(), feature_id.casefold()):
                status = "FEATURE_ID_MISMATCH"
    if not n:
        raise ValueError("Empty MEX feature table")
    return n, index if status == "FEATURE_PRESENT" else None, status, non_gene_rows if typed else None


def _barcode_columns(path, lib, wanted):
    columns = {}
    seen = set()
    with _open(path, "rt") as f:
        for col, line in enumerate(f, 1):
            barcode = _barcode(line, lib)
            if not barcode or barcode in seen:
                raise ValueError(f"Invalid or repeated MEX barcode at column {col}")
            seen.add(barcode)
            if barcode in wanted:
                columns[col] = barcode
    if not seen:
        raise ValueError("Empty MEX barcode table")
    return len(seen), columns


_MEX_BLOCK_BYTES = 1 << 20
_VECTOR_MIN_ENTRIES = 100_000


def _numeric_counts(stream, np, rows, cols, entries, marker_index, columns, excluded_from_depth):
    """Bounded, exact integer reductions for ordinary unsigned-decimal MEX records.

    Return None for alternate syntax or out-of-range values. The caller then
    restarts the stream with the original per-record parser and its diagnostics.
    """
    wanted = np.zeros(cols + 1, dtype=bool)
    wanted[list(columns)] = True
    results = dict.fromkeys(columns.values(), 0)
    totals = None
    if excluded_from_depth is not None:
        totals = np.zeros(cols + 1, dtype=np.int64)
    gex = None
    if excluded_from_depth:
        gex = np.ones(rows + 1, dtype=bool)
        gex[list(map(int, excluded_from_depth))] = False
    # Bounds the sum even if every entry belongs to a single barcode.
    max_count = np.iinfo(np.int64).max // max(1, entries)
    scanned = 0
    while block := stream.read(_MEX_BLOCK_BYTES):
        if not block.endswith(b"\n"):
            block += stream.readline()
        if block.translate(None, b"0123456789 \t\r\n"):
            return None
        if any(prefix in block for prefix in (b" 0", b"\n0", b"\t0", b"\r0")) and re.search(
                rb"[ \t\r\n]0[0-9]", block):
            return None
        if not block.strip():
            continue
        try:
            triplets = np.loadtxt(BytesIO(block), dtype=np.int64, ndmin=2, comments=None)
        except (ValueError, OverflowError):
            return None
        if triplets.shape[1] != 3:
            return None
        features, cells, counts = triplets.T
        if (features.min() < 1 or features.max() > rows or cells.min() < 1 or cells.max() > cols
                or counts.min() < 0 or counts.max() > max_count):
            return None
        scanned += len(triplets)
        if scanned > entries:
            return None
        selected = wanted[cells]
        for _, cell, value in triplets[selected & (features == marker_index)].tolist():
            results[columns[cell]] += value
        if totals is not None:
            keep = selected if gex is None else selected & gex[features]
            np.add.at(totals, cells[keep], counts[keep])
    if scanned != entries:
        raise ValueError(f"MEX declares {entries} entries but contains {scanned}")
    return results, {bc: int(totals[c]) for c, bc in columns.items()} if totals is not None else {}


def _counts(path, n_rows, n_cols, marker_index, columns, excluded_from_depth):
    """Stream marker counts and RNA depths without loading a capture's sparse matrix."""
    with _open(path, "rb") as source, BufferedReader(source, buffer_size=_MEX_BLOCK_BYTES) as f:
        if f.readline().strip().lower() != b"%%matrixmarket matrix coordinate integer general":
            raise ValueError("Expected an integer coordinate MEX count matrix")
        dimension = next((line for line in f if line.strip() and not line.startswith(b"%")), b"")
        rows, cols, entries = map(int, dimension.split())
        if (rows, cols) != (n_rows, n_cols) or entries < 0:
            raise ValueError("MEX dimensions disagree with feature/barcode tables")
        if entries >= _VECTOR_MIN_ENTRIES:
            try:
                import numpy as np
            except ImportError:
                pass
            else:
                start = f.tell()
                numeric = _numeric_counts(f, np, rows, cols, entries, marker_index, columns, excluded_from_depth)
                if numeric is not None:
                    return numeric
                f.seek(start)
        results = dict.fromkeys(columns.values(), 0)
        totals = dict.fromkeys(columns.values(), 0) if excluded_from_depth is not None else {}
        i = 0
        for line in f:
            if not line.strip() or line.startswith(b"%"):
                continue
            i += 1
            feature_row, cell_column, count = map(int, line.split())
            if not 1 <= feature_row <= rows or not 1 <= cell_column <= cols or count < 0:
                raise ValueError("Invalid coordinate or count in MEX")
            barcode = columns.get(cell_column)
            if barcode is None:
                continue
            if excluded_from_depth is not None and feature_row not in excluded_from_depth:
                totals[barcode] += count
            if feature_row == marker_index:
                results[barcode] += count
        if i != entries:
            raise ValueError(f"MEX declares {entries} entries but contains {i}")
    return results, totals


def read_marker_evidence(mapping_root, library, barcodes):
    """Return shared-cassette counts, with measured zeros distinct from unavailable measurements."""
    lib = _library(library)
    if not lib:
        raise ValueError(f"Invalid library: {library}")
    out = {str(bc): dict.fromkeys(MARKER_FIELDS, "NA") for bc in barcodes}
    if not out:
        return out
    folder = Path(mapping_root) / f"Tet_2025_Multiome-RNA_{lib[3:]}" / "filtered" if mapping_root else None
    features = _mex_file(folder, "features.tsv") if folder else None

    def unavailable(status, source, assay=None):
        for row in out.values():
            row.update(marker_assay_status=assay or status, marker_source=str(source or "NA"),
                       marker_shared_cassette_status=status)
        return out

    if not features:
        return unavailable("MISSING_FILTERED_FEATURES", folder)
    source = features
    try:
        n_rows, index, status, excluded_from_depth = _marker_rows(features)
        if index is None:
            return unavailable(status, features, "NO_ANNOTATED_MARKER_FEATURES")
        matrix = _mex_file(folder, "matrix.mtx")
        barcode_file = _mex_file(folder, "barcodes.tsv")
        if not matrix or not barcode_file:
            return unavailable("MISSING_FILTERED_MATRIX_OR_BARCODES", folder)
        source = matrix
        wanted = {_barcode(k, lib) for k in out}
        n_cols, columns = _barcode_columns(barcode_file, lib, wanted)
        counts, totals = _counts(matrix, n_rows, n_cols, index, columns, excluded_from_depth) if columns else ({}, {})
    except (OSError, EOFError, UnicodeError, ValueError, IndexError) as error:
        return unavailable("INVALID_FILTERED_MEX: " + str(error), source)
    for key, row in out.items():
        bc = _barcode(key, lib)
        row["marker_source"] = str(matrix)
        if bc not in counts:
            row["marker_assay_status"] = row["marker_shared_cassette_status"] = "BARCODE_ABSENT_FROM_FILTERED_CAPTURE"
            continue
        row.update(marker_assay_status="SHARED_CASSETTE_ONLY", marker_shared_cassette_umis=counts[bc],
                   marker_shared_cassette_status="DETECTED" if counts[bc] else "MEASURED_ZERO",
                   marker_cell_total_gene_umis=totals.get(bc, "NA"))
    return out
