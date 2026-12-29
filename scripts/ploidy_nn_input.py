"""Read one full-depth raw-count H5AD for ploidy NN training and inference."""
import hashlib
import json
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse


INPUT_METHOD = "full_gene_raw_counts_log1p_cp10k_v1"
QC_COLUMNS = (
    "n_genes_by_counts", "pct_counts_mt", "pct_counts_ribo",
    "total_counts", "total_counts_mt", "total_counts_ribo",
)
_BARCODE = re.compile(r"([ACGT]{16})(?:-([1-9][0-9]*))?(?:[-_](?:lib|Tet_2025_Multiome-RNA_)([1-9][0-9]*))?", re.I)
_LIBRARY = re.compile(r"(?:lib|Tet_2025_Multiome-RNA_)?([1-9][0-9]*)", re.I)


QC_MIN_GENES = 200
QC_MAX_PCT_MT = 20.0
QC_MAX_PCT_RIBO = 20.0
QC_MAD_THRESHOLD = 5.0  # for total_counts, total_counts_mt, total_counts_ribo

PLOIDY_EVIDENCE_POLICY = "supportive_tetraploid_only_v1"


def ploidy_qc_pass(obs):
    """Apply the full-cohort ploidy QC rule used during cluster inference."""
    mask = ((obs["n_genes_by_counts"] >= QC_MIN_GENES)
            & (obs["pct_counts_mt"] < QC_MAX_PCT_MT)
            & (obs["pct_counts_ribo"] < QC_MAX_PCT_RIBO))
    mask &= np.isfinite(obs[list(QC_COLUMNS)].to_numpy(dtype=float)).all(axis=1)

    for metric in ("total_counts", "total_counts_mt", "total_counts_ribo"):
        values = obs[metric].to_numpy(dtype=float)
        measured = values[np.isfinite(values)]
        if measured.size:
            median = np.median(measured)
            mad = np.median(np.abs(measured - median))
            mask &= np.abs(values - median) <= QC_MAD_THRESHOLD * mad

    return mask.astype(np.int8)


BINDING_NAME = "ploidy_nn_inputs.json"


def _new_checkpoint(weights):
    # torch.save stores its metadata in one small pickle member, separately from
    # tensor storage. Recognize our explicit tag without importing torch or
    # executing pickle on the orchestration host.
    try:
        with zipfile.ZipFile(weights) as z:
            member = next((n for n in z.namelist() if n.endswith("/data.pkl")), None)
            return bool(member and INPUT_METHOD.encode() in z.read(member))
    except (FileNotFoundError, zipfile.BadZipFile):
        return False


def file_stamp(path):
    s = path.stat()
    return [s.st_size, s.st_mtime_ns, s.st_ino]


def scoring_inputs(h5ad, weights, qc_only):
    weights = Path(weights)
    scaler = weights.with_name(weights.stem + "_scaler.npz")
    return {
        "model_sha256": hashlib.sha256(weights.read_bytes()).hexdigest(),
        "scaler_sha256": hashlib.sha256(scaler.read_bytes()).hexdigest(),
        "h5ad": [str(Path(h5ad).resolve()), *file_stamp(Path(h5ad))],
        "qc_only": bool(qc_only),
        "evidence_policy": PLOIDY_EVIDENCE_POLICY,
    }


def full_depth_outputs_current(h5ad, weights, output_dir, libs, qc_only=False):
    """Return None for historical inference; check modern output ownership and completeness."""
    directory = Path(output_dir)
    receipt = directory / BINDING_NAME
    new_model = _new_checkpoint(weights)
    if not receipt.exists():
        if not new_model or not any(directory.glob("*.ploidy_calls_nn.tsv")):
            return False if new_model else None
        if not receipt.exists():  # A concurrent first publisher always installs its binding first.
            raise ValueError(f"Existing calls in {directory} have no full-depth model binding. "
                             "Use a new --ploidy-calls-root or IDENTITY_PLOIDY_REFRESH.")
    info = json.loads(receipt.read_text())
    if not new_model or info["inputs"] != scoring_inputs(h5ad, weights, qc_only):
        raise ValueError(f"{directory} belongs to another model, scaler, H5AD or QC selection. "
                         "Use a new --ploidy-calls-root or IDENTITY_PLOIDY_REFRESH.")
    names = ["all_libs.ploidy_calls_nn.tsv", *(f"lib{lib}.ploidy_calls_nn.tsv" for lib in libs)]
    return all((directory / name).is_file()
               and info.get("files", {}).get(name) == file_stamp(directory / name) for name in names)


def library_number(label):
    match = _LIBRARY.fullmatch(str(label).strip())
    if not match:
        raise ValueError(f"Unrecognized library label {label!r}")
    return int(match[1])


def capture_identity(raw, obs_name, library):
    """Normalize bare/GEM1 aliases and retain other GEM groups and library IDs."""
    source = str(raw) if pd.notna(raw) else str(obs_name)
    barcode = _BARCODE.fullmatch(source)
    index = _BARCODE.fullmatch(str(obs_name))
    if not barcode or any(m and m[3] and int(m[3]) != library for m in (index, barcode)):
        raise ValueError(f"Invalid capture identity in lib{library}: {source!r}, {obs_name!r}")
    if index and (barcode[1].upper() != index[1].upper()
                  or (index[2] and barcode[2] and index[2] != barcode[2])):
        raise ValueError(f"Conflicting capture identity in lib{library}: {source!r}, {obs_name!r}")
    group = barcode[2] or (index[2] if index else None) or "1"
    return f"{barcode[1].upper()}-{group}"


def _axis_index(group):
    key = group.attrs["_index"]
    return group[key.decode() if isinstance(key, bytes) else key].asstr()[:]


def _read_obs_column(group):
    # AnnData on disk stores each observation column independently, including
    # categorical and nullable arrays. Read only columns used by this method.
    try:
        from anndata.io import read_elem
    except ImportError:  # Older deployed AnnData
        from anndata._io.specs import read_elem
    return read_elem(group)


def _validated_totals(counts):
    values = counts.data if sparse.issparse(counts) else np.asarray(counts)
    if (values.dtype.kind not in "iuf" or not np.isfinite(values).all()
            or np.any(values < 0)
            or (values.dtype.kind == "f" and not np.equal(values, np.floor(values)).all())):
        raise ValueError("layers/counts must contain finite nonnegative integer RNA counts")
    totals = np.asarray(counts.sum(axis=1, dtype=np.float64)).ravel()
    if np.any(totals <= 0):
        raise ValueError("A selected cell has zero total raw RNA counts")
    return totals


def normalized_hvgs(counts, columns):
    totals = _validated_totals(counts)
    selected = counts[:, columns]
    if sparse.issparse(selected):
        selected = selected.toarray()
    return np.log1p(np.asarray(selected, dtype=np.float64) * (10000.0 / totals[:, None])).astype(np.float32)


def scale_features(matrix, mean, scale):
    """Match StandardScaler's two in-place operations on float32 input."""
    out = np.array(matrix, dtype=np.float32, copy=True)
    out -= np.asarray(mean, dtype=np.float32)
    out /= np.asarray(scale, dtype=np.float32)
    return out


class CountsH5AD:
    """Use with a context manager. iter_features yields positions in *file* order."""
    def __init__(self, path, genes):
        self.path = path
        self.genes = list(genes)

    def __enter__(self):
        import h5py
        self.file = h5py.File(self.path, "r")
        try:
            self._open()
        except BaseException:
            self.file.close()
            raise
        return self

    def __exit__(self, *exc):
        self.file.close()

    def _open(self):
        f = self.file
        if "layers/counts" not in f:
            raise ValueError(f"{self.path}: missing layers/counts from the full-depth H5AD")
        self.var_names = pd.Index(_axis_index(f["var"]))
        if not self.var_names.is_unique or not self.var_names.size:
            raise ValueError("Expected unique H5AD feature names")
        features = pd.Index(self.genes)
        if not len(features) or not features.is_unique:
            raise ValueError("Expected a nonempty ordered list of unique checkpoint features")
        self.columns = self.var_names.get_indexer(features)
        if np.any(self.columns < 0):
            raise ValueError(f"Missing checkpoint genes: {features[self.columns < 0][:10].tolist()}")
        gene_bytes = json.dumps(sorted(self.var_names), ensure_ascii=False, separators=(",", ":")).encode("utf-8")
        self.gene_digest = hashlib.sha256(gene_bytes).hexdigest()

        og = f["obs"]
        obs = pd.DataFrame(index=pd.Index(_axis_index(og)))
        for name in ("library", "barcode", "batch", *QC_COLUMNS, "occupancy_doublet_method", "occupancy_doublet_score"):
            if name in og:
                obs[name] = _read_obs_column(og[name])
        if "library" not in obs:
            raise ValueError("Missing H5AD obs/library")
        obs["lib_num"] = [library_number(s) for s in obs["library"]]
        obs["capture_barcode"] = [
            capture_identity(raw, index, lib)
            for raw, index, lib in zip(obs.get("barcode", obs.index), obs.index, obs["lib_num"])
        ]
        duplicates = obs.duplicated(["lib_num", "capture_barcode"])
        if duplicates.any():
            raise ValueError(f"Duplicate (library, capture_barcode): {obs.loc[duplicates, ['lib_num', 'capture_barcode']].iloc[0].to_dict()}")
        self.obs = obs
        digest = hashlib.sha256()
        for library, barcode in obs.sort_values(["lib_num", "capture_barcode"])[["lib_num", "capture_barcode"]].itertuples(index=False, name=None):
            digest.update(f"{library}\t{barcode}\n".encode("ascii"))
        self.cell_digest = digest.hexdigest()
        self.counts = f["layers/counts"]
        self.indptr = None
        if hasattr(self.counts, "keys"):
            kind = self.counts.attrs.get("encoding-type", "")
            if kind not in ("csr_matrix", b"csr_matrix"):
                raise ValueError(f"Expected a CSR or dense layers/counts matrix, found {kind!r}")
            shape = tuple(self.counts.attrs["shape"])
            self.indptr = self.counts["indptr"][:]
        else:
            shape = self.counts.shape
        if shape != (len(obs), len(self.var_names)):
            raise ValueError(f"layers/counts shape {shape} differs from observation/feature axes")
        if self.indptr is not None:
            if (len(self.indptr) != shape[0] + 1 or self.indptr[0] != 0
                    or np.any(self.indptr[1:] < self.indptr[:-1])
                    or self.indptr[-1] != len(self.counts["data"])
                    or self.indptr[-1] != len(self.counts["indices"])):
                raise ValueError("Invalid layers/counts CSR row pointers")

    def _read_rows(self, start, end):
        if self.indptr is None:
            block = self.counts[start:end]
        else:
            offsets = self.indptr[start:end+1]
            first, last = offsets[0], offsets[-1]
            cols = self.counts["indices"][first:last]
            if len(cols) and (cols.min() < 0 or cols.max() >= len(self.var_names)):
                raise ValueError(f"Invalid layers/counts feature index at rows {start}:{end}")
            block = sparse.csr_matrix(
                (self.counts["data"][first:last], cols, offsets-first),
                shape=(end - start, len(self.var_names)),
            )
        return block

    def witnesses(self, libraries=None):
        """One exact raw-count vector per library binds the staged input to training."""
        witnesses = {}
        selected = None if libraries is None else set(libraries)
        column_order = self.var_names.argsort()
        for lib, positions in self.obs.groupby("lib_num", sort=True).indices.items():
            if selected is not None and lib not in selected:
                continue
            captures = self.obs["capture_barcode"].to_numpy()[positions]
            row = int(positions[np.argmin(captures)])
            block = self._read_rows(row, row + 1)
            _validated_totals(block)
            dense = block.toarray() if sparse.issparse(block) else block
            raw = np.asarray(dense[0, column_order], dtype="<u8")
            witnesses[int(lib)] = {"barcode": self.obs["capture_barcode"].iat[row],
                                   "raw_counts_sha256": hashlib.sha256(raw.tobytes()).hexdigest()}
        return witnesses

    def iter_features(self, batch_size=1024, row_indices=None):
        """Read contiguous raw blocks, normalizing only requested observations."""
        n = len(self.obs)
        if batch_size < 1:
            raise ValueError("batch_size must be positive")
        if row_indices is None:
            indices = np.arange(n, dtype=np.int64)
        else:
            indices = np.asarray(row_indices)
            if indices.ndim != 1 or indices.dtype.kind not in "iu":
                raise ValueError("row_indices must be a vector of integer positions")
            indices = np.sort(indices)
            if len(indices) and (indices[0] < 0 or indices[-1] >= n or np.any(indices[:-1] == indices[1:])):
                raise ValueError("Repeated or out-of-range observation position")
        for start in range(0, n, batch_size):
            end = min(start + batch_size, n)
            p, q = np.searchsorted(indices, (start, end))
            rows = indices[p:q]
            if not len(rows):
                continue
            block = self._read_rows(start, end)
            if len(rows) != end - start:
                block = block[rows - start]
            yield rows, normalized_hvgs(block, self.columns)
