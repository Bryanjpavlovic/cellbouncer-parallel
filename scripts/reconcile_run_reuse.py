"""Reuse published capture decisions only while their source and product generations agree."""
from collections import Counter
import hashlib
import json
import os
from pathlib import Path

from evidence_files import atomic_text, persistent_stamp
from identity_reconciliation_common import (DEFAULT_IDENTITY_POLICY_SHA256, DONOR_IDENTITY_POLICY_VERSION,
                                            POLICY_VERSION, SCHEMA_VERSION)


# Each input consumed by the reconciliation worker is listed here, including
# optional files. A previously missing input becoming available invalidates reuse.
def _stamp(path):
    path = Path(path)
    try:
        return persistent_stamp(path)
    except (NotADirectoryError, FileNotFoundError):
        return [str(path.absolute()), None]


def _digest(value, *, sort=True):
    return hashlib.sha256(json.dumps(value, separators=(",", ":"), sort_keys=sort).encode()).hexdigest()


def _source_stamps(paths):
    return {str(Path(p).absolute()): _stamp(p) for p in paths}


def require_decision_sources(decisions):
    manifest = json.loads((Path(decisions) / "reconciliation_manifest.json").read_text())
    records = manifest.get("input_generations")
    if not records or not records.get("measurements"):
        raise ValueError("This decision generation predates input tracking. Rerun IDENTITY_RECONCILE_ONLY.")
    if manifest.get("schema_version") != SCHEMA_VERSION or manifest.get("policy_version") != POLICY_VERSION:
        raise ValueError("Incompatible decision schema or identity policy. Rerun IDENTITY_RECONCILE_ONLY.")
    measurements = records["measurements"]
    # Earlier manifests included the MT inspection tool among measured files.
    # Identify that entry from the unchanged capture proof, not its install path.
    inspectors = set()
    if "software" in records:
        for name, recorded in measurements.items():
            if name.endswith(".mt_identity_scores.tsv.gz.capture_keys.json") and recorded[-1] is not None:
                if _stamp(name) != recorded:
                    raise ValueError(f"Decision evidence changed at {name}. Rerun IDENTITY_RECONCILE_ONLY.")
                stamps = json.loads(Path(name).read_text())["stamps"]
                if len(stamps) == 8 and stamps[-1][0] not in {stamp[0] for stamp in stamps[:7]}:
                    inspectors.add(stamps[-1][0])
    for name, recorded in measurements.items():
        if name not in inspectors and _stamp(name) != recorded:
            raise ValueError(f"Decision evidence changed at {name}. Rerun IDENTITY_RECONCILE_ONLY.")
    return records


def _inputs(args, libs, main_script=None):
    root = Path(args.metadata_root)
    manifest = root / "metadata_manifest.json"
    common_files = [root / f for f in ("library_expected_genotypes.tsv", "global_biological_lines.tsv",
                                       "global_donors.tsv", "metadata_manifest.json")]
    common_files.extend(Path(p) for p in (args.identity_policy, args.panel_metadata, args.panel_distinguishability,
                                          args.culture_workbook) if p)
    try:
        provenance = json.loads(manifest.read_text())
    except (OSError, ValueError):
        provenance = {}
    recorded = provenance.get("workbook") if isinstance(provenance, dict) else None
    if isinstance(recorded, str) and Path(recorded).is_absolute():
        common_files.append(Path(recorded))
    # Native output provenance includes the configured paths, even for two
    # aliases resolving to the same underlying input.
    execution_only = {"workers", "rebuild", "libraries", "output_root", "reports_root"}
    settings = {key: os.fspath(value) if isinstance(value, os.PathLike) else value
                for key, value in vars(args).items() if key not in execution_only}
    common = _source_stamps(common_files)
    measurements = dict(common)
    global_key = _digest([SCHEMA_VERSION, POLICY_VERSION, DONOR_IDENTITY_POLICY_VERSION,
                          DEFAULT_IDENTITY_POLICY_SHA256, libs, settings, common])
    keys = {}
    for n in libs:
        lib = f"lib{n}"
        capture = f"Tet_2025_Multiome-RNA_{n}"
        files = [Path(args.demux_root) / capture / "demux_nomito" / f"{lib}_demuxed.assignments",
                 Path(args.demux_root) / capture / "demux_nomito" / f"{lib}_demuxed.diagnostics.gz",
                 Path(args.candidate_root) / f"{lib}.identity_candidates.tsv.gz",
                 Path(args.candidate_root) / f"{lib}.technical_multiplet_candidates.tsv.gz",
                 Path(args.nuclear_root) / f"{lib}.identity_hypothesis_scores.tsv.gz",
                 Path(args.nuclear_root) / f"{lib}.ambient_candidate_fits.tsv",
                 Path(args.nuclear_root) / f"{lib}.identity_site_fold_scores.tsv.gz",
                 Path(args.mt_root) / f"{lib}.mt_identity_scores.tsv.gz",
                 Path(args.nn_root) / f"{lib}.ploidy_calls_nn.tsv",
                 Path(args.audit_root) / lib / f"{lib}.call_qc.tsv.gz"]
        if getattr(args, "saved_marker_decisions", None):
            files.append(Path(args.saved_marker_decisions) / f"{lib}.reconciled_cells.tsv.gz")
        if args.refined_root:
            files.append(Path(args.refined_root) / lib / f"{lib}.refined_assignments")
        if args.evidence_mode == "rna-atac" and args.atac_root:
            files.append(Path(args.atac_root) / f"{lib}.atac_identity_scores.tsv.gz")
        if args.doublet_context_root:
            files.extend(Path(args.doublet_context_root) / f"{lib}.doublet_dragon_{suffix}.tsv"
                         for suffix in ("summary", "pairs"))
        if args.mapping_input_root:
            mex = Path(args.mapping_input_root) / capture / "filtered"
            files.extend(mex / (f + ext) for f in ("features.tsv", "barcodes.tsv", "matrix.mtx")
                         for ext in ("", ".gz"))
        if getattr(args, "require_mt", False):
            from mt_pairwise_contract import capture_policy_sources
            candidate = Path(args.candidate_root) / f"{lib}.identity_candidates.tsv.gz"
            mt_score = Path(args.mt_root) / f"{lib}.mt_identity_scores.tsv.gz"
            try:
                files.extend(capture_policy_sources(candidate, mt_score))
            except (OSError, ValueError, KeyError, TypeError, EOFError, IndexError):
                # The required score guard rejects missing/invalid proof before
                # publishing. Include its name so a stale decision cannot survive.
                files.append(mt_score.with_name(mt_score.name + ".capture_keys.json"))
        stamps = _source_stamps(files)
        measurements.update(stamps)
        keys[n] = _digest([global_key, stamps])
    return keys, {"measurements": measurements}


def _capture_tables(lib, write_assignments):
    names = [f"{lib}.{name}.tsv.gz" for name in ("reconciled_cells", "changed_cells", "technical_multiplets", "review_queue")]
    if write_assignments:
        names.append(f"{lib}.reconciled_single_cell.assignments")
    return names


_COHORT_TABLES = ["all_libraries.reconciled_cells.tsv.gz", "all_libraries.changed_cells.tsv.gz",
                  "all_libraries.identity_events.tsv", "all_libraries.library_exchange_events.tsv",
                  "all_libraries.library_exchange_donor_evidence.tsv", "all_libraries.metadata_amendments_proposed.tsv",
                  "diploid_origin_summary.tsv", "fusion_culture_composition.tsv", "reconciliation_manifest.json"]


class PublishedCaptureReuse:
    def __init__(self, args, libs, main_script):
        self.args, self.libs, self.main_script = args, libs, main_script
        self.decisions, self.reports = Path(args.output_root), Path(args.reports_root)
        self.path = self.decisions / ".capture_reuse.json"
        self.inputs, self.sources = _inputs(args, libs, main_script)
        self.prior = {}
        if not getattr(args, "rebuild", False):
            try:
                envelope = json.loads(self.path.read_text())
                if envelope["schema"] == 1 and _digest(envelope["data"], sort=False) == envelope["sha256"]:
                    self.prior = envelope["data"]
            except (OSError, ValueError, KeyError, TypeError):
                pass
        prior_records = self.prior.get("captures", {})
        self.hits = {}
        for n in libs:
            r = prior_records.get(str(n), {})
            if r.get("reusable") and r.get("input") == self.inputs[n] and r.get("products") == self.capture_stamps(n):
                self.hits[n] = r
        self.next_records = {}

    def capture_stamps(self, n):
        lib = f"lib{n}"
        paths = [self.decisions / f for f in _capture_tables(lib, self.args.write_reconciled_assignments)]
        return [_stamp(p) for p in [*paths, self.reports / f"{lib}.md"]]

    def cohort_stamps(self):
        return [_stamp(self.decisions / f) for f in _COHORT_TABLES] + [_stamp(self.reports / "summary.md")]

    def unchanged(self):
        return len(self.hits) == len(self.libs) and self.cohort_stamps() == self.prior.get("cohort")

    def record(self, n, recurrence, component, lines, result, reports, reusable):
        lib, count, changed, genotypes, events, updates, origins, cultures = result
        self.next_records[str(n)] = {
            "input": self.inputs[n], "component": component, "line": lines, "recurrence": recurrence, "reusable": reusable,
            "report": (reports / f"{lib}.md").read_text(),
            "result": [lib, count, changed, list(genotypes.items()), events, updates, origins, cultures],
        }

    def restore(self, n, reports):
        record = self.hits[n]
        result = list(record["result"])
        result[3] = Counter({tuple(k): v for k, v in result[3]})
        (reports / f"lib{n}.md").write_text(record["report"])
        self.next_records[str(n)] = dict(record)
        return result

    def verify_inputs(self):
        if (self.inputs, self.sources) != _inputs(self.args, self.libs, self.main_script):
            raise RuntimeError("Reconciliation inputs changed during the run; retry with stable inputs")
        for n in self.hits:
            if self.capture_stamps(n) != self.hits[n]["products"]:
                raise RuntimeError(f"Published lib{n} decisions changed during reconciliation")

    def publish(self):
        cohort = self.cohort_stamps()
        for n in self.libs:
            products = self.capture_stamps(n)
            if any(stamp[-1] is None for stamp in products):
                raise RuntimeError(f"Cannot record incomplete published decisions for lib{n}")
            self.next_records[str(n)]["products"] = products
        if any(stamp[-1] is None for stamp in cohort):
            raise RuntimeError("Cannot record incomplete published cohort decisions")
        data = {"cohort": cohort, "captures": self.next_records}
        # Bind the insertion order of output fields too: a partial merge must
        # reproduce the original cell- and donor-summary headers.
        atomic_text(self.path, json.dumps({"schema": 1, "sha256": _digest(data, sort=False), "data": data}, separators=(",", ":")))


def recurrence_signature(components, lines):
    # Decisions currently use only whether recurrence exceeds one capture.
    # Binding the entire cohort membership also invalidates future stricter uses.
    return _digest([{k: sorted(v) for k, v in group.items()} for group in (components, lines)])
