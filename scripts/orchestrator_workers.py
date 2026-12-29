#!/usr/bin/env python3
"""GEX computation and result-maintenance workers.

Implementation module for orchestrate_tetraploid_swap.py. The public orchestrator
owns live run configuration and preserves the established command interface.
"""
import argparse
import atexit
import csv
import gzip
import json
import math
import os
import re
import shlex
import stat
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from identity_release_receipts import (_audited_file_stamp, audited_identity_stage_current,
                                       bind_repaired_mt_score, record_audited_identity_stage,
                                       require_audited_identity_stage, require_mt_repairable_audit)
from mt_pairwise_contract import mt_scores_cover_candidates
from identity_reconciliation_common import identity_scores_cover_candidates

# Bound once by the public entry point. Reading that live module avoids stale
# copies of paths changed by configure_runtime_roots() and run().
core = None


def bind_context(context):
    global core
    core = context


def reusable_native_mt(library, candidate, score, inputs, index, binary, *, record=False):
    """Require candidate coverage, source freshness and equivalent barcode semantics."""
    from mt_pairwise_contract import capture_policy_sources, inspect_legacy_mt, known_mt_input_changed
    inputs = list(map(Path, inputs))
    if not mt_scores_cover_candidates(candidate, score, [p for p in inputs if p.is_file()],
                                      require_native=True, record=record):
        return False
    if known_mt_input_changed(candidate, score, inputs):
        return False
    try:
        provenance = capture_policy_sources(candidate, score)
    except (OSError, EOFError, ValueError, KeyError, TypeError, IndexError, csv.Error):
        provenance = None
    if provenance is not None:
        if not provenance:
            return True
        bam, panel, sites, pairwise = inputs
        if provenance[1:] == [p.absolute() for p in (bam, Path(index), panel, sites, pairwise)]:
            return True
    # An old exact-key scorer may have silently missed known group-1 reads.
    # Only a read-only inspection of the original indexed MT inputs can
    # distinguish those cases from true zero depth. Never reinterpret group 2.
    if not all(p.is_file() for p in [*inputs, Path(index), Path(binary)]):
        return False
    return inspect_legacy_mt(library, candidate, score, inputs, index, binary, record=record)


def same_reduced_table(left, right):
    """Compare small generated tables without gzip header/time differences."""
    opener = gzip.open if str(left).endswith('.gz') else open
    try:
        with opener(left, 'rb') as first, opener(right, 'rb') as second:
            while True:
                a, b = first.read(1024 * 1024), second.read(1024 * 1024)
                if a != b:
                    return False
                if not a:
                    return True
    except (OSError, EOFError):
        return False


def _cleanup_nonempty_file(path):
    try:
        return path.is_file() and path.stat().st_size > 0
    except OSError:
        return False


def _cleanup_profile_rank(generation):
    """Return (completion rank, newest marker mtime) for a swap generation."""
    diagnostics = sorted(
        (generation / "fixed_profile").glob("*.diagnostics.tsv"))
    valid_profile = False
    marker_mtime = generation.stat().st_mtime_ns
    for path in diagnostics:
        if not core._cleanup_nonempty_file(path):
            continue
        metrics = {}
        try:
            with path.open("r", encoding="utf-8", errors="replace") as handle:
                for row in csv.reader(handle, delimiter="\t"):
                    if len(row) >= 2 and row[0] != "metric":
                        metrics[row[0]] = row[1]
            valid_profile = (
                int(float(metrics.get("profile_starts_successful", "0"))) >=
                core.AMBIENT_VALIDATION_PROFILE_MIN_SUCCESSFUL_STARTS and
                metrics.get("bulk_log_likelihood_valid", "").lower() ==
                "true")
        except (OSError, TypeError, ValueError):
            valid_profile = False
        if valid_profile:
            marker_mtime = max(marker_mtime, path.stat().st_mtime_ns)
            break
    if not valid_profile:
        return 0, marker_mtime

    arm_names = set()
    for contract in generation.glob(
            "conditions/*/*/*.ambient_swap_test_arm.tsv"):
        if not core._cleanup_nonempty_file(contract):
            continue
        arm_names.add(contract.parent.name)
        marker_mtime = max(marker_mtime, contract.stat().st_mtime_ns)
    required = set(core.AMBIENT_SWAP_TEST_ARMS)
    return (2 if required.issubset(arm_names) else 1), marker_mtime


def cleanup_results_worker(spec_path):
    """Remove obsolete generated results while preserving canonical state.

    The cleanup target set is deliberately constructed from known result
    contracts.  It never recursively treats the aggregate root as disposable.
    Every directory deletion is first atomically renamed inside its existing
    parent, so an interrupted cleanup cannot leave a partially visible result.
    """
    import shutil

    with open(spec_path, "r", encoding="utf-8") as handle:
        spec = json.load(handle)

    aggregate_root = Path(spec["aggregate_root"]).resolve()
    mapping_root = Path(spec["mapping_root"]).resolve()
    ambient_root = Path(spec["ambient_root"]).resolve()
    figure_root = Path(spec["figure_root"])
    log_root = Path(spec["log_root"]).resolve()
    script_root = Path(spec["script_root"]).resolve()
    libraries = sorted({int(value) for value in spec["libraries"]})
    job_id = str(os.environ.get("SLURM_JOB_ID", os.getpid()))
    records = []
    kept = []

    if (aggregate_root == mapping_root or
            mapping_root in aggregate_root.parents or
            aggregate_root in mapping_root.parents):
        raise RuntimeError(
            f"unsafe aggregate cleanup root: {aggregate_root}")
    expected_names = {
        "ambient_rna", "gex_ambient", "condition_index", "condf", "figures", "hybrid",
        "identity_reconciliation", "logs", "mitochondrial", "ploidy",
        "posthoc", "slurm_scripts", "tetra_refine", "vcf_daemon_state",
    }
    if aggregate_root.name != "aggregate_library_analysis":
        raise RuntimeError(
            f"cleanup root has unexpected basename: {aggregate_root}")

    # Refuse to race any other active job from this orchestrator.  Unrelated
    # mapping workflows are allowed to continue.
    relevant_job = re.compile(
        r"^(?:amb|gex|qc_|condf|demux|empty|identity|mt_|tetra|posthoc|hybrid|"
        r"ploidy|ucnn|vcfD)", re.IGNORECASE)
    try:
        result = subprocess.run(
            ["squeue", "-h", "-u", os.environ.get("USER", ""),
             "-o", "%A|%j|%T"],
            check=False, capture_output=True, text=True)
    except OSError as exc:
        raise RuntimeError(f"cannot verify active SLURM jobs: {exc}") from exc
    if result.returncode != 0:
        raise RuntimeError(
            "cannot verify active SLURM jobs: "
            + (result.stderr.strip() or f"squeue exit {result.returncode}"))
    conflicts = []
    for line in result.stdout.splitlines():
        fields = line.split("|", 2)
        if len(fields) != 3:
            continue
        active_id, active_name, active_state = fields
        if active_id == job_id:
            continue
        if relevant_job.match(active_name):
            conflicts.append(
                f"{active_id} {active_name} {active_state}")
    if conflicts:
        raise RuntimeError(
            "refusing result cleanup while relevant jobs are active: "
            + "; ".join(conflicts[:20]))

    def is_within(path, root):
        try:
            path.resolve().relative_to(root.resolve())
            return True
        except (OSError, ValueError):
            return False

    def remove_file(path, scope, reason):
        path = Path(path)
        if path.is_symlink() or not path.is_file():
            return
        # Per-library fixed-profile files live under mapping_root; callers only
        # pass explicit current-plan sibling candidates from fixed_profile/.
        allowed = (ambient_root, log_root, script_root, mapping_root)
        if not any(is_within(path, root) for root in allowed):
            raise RuntimeError(f"file cleanup escaped allowlist: {path}")
        path.unlink()
        records.append((scope, "removed_file", str(path), reason))

    def remove_tree(path, allowed_root, scope, reason):
        path = Path(path)
        allowed_root = Path(allowed_root).resolve()
        if path.is_symlink() or not path.is_dir():
            return
        if path.resolve() == allowed_root or not is_within(path, allowed_root):
            raise RuntimeError(f"directory cleanup escaped allowlist: {path}")
        tombstone = path.with_name(
            f".cleanup_delete_{job_id}_{path.name}")
        suffix = 0
        while tombstone.exists() or tombstone.is_symlink():
            suffix += 1
            tombstone = path.with_name(
                f".cleanup_delete_{job_id}_{suffix}_{path.name}")
        os.replace(path, tombstone)
        shutil.rmtree(tombstone)
        records.append((scope, "removed_tree", str(path), reason))

    def newest(items):
        return max(items, key=lambda item: (item[0], str(item[1]))) if items else None

    # ---- Aggregate figure/result generations ----
    plot_candidates = []
    validation_candidates = []
    swap_candidates = []
    top_children = []
    if ambient_root.is_dir() and not ambient_root.is_symlink():
        top_children = sorted(
            child for child in ambient_root.iterdir()
            if child.is_dir() and not child.is_symlink())
        for top in top_children:
            plot_marker = top / "data" / "plot_manifest.tsv"
            if core._cleanup_nonempty_file(plot_marker):
                plot_candidates.append((plot_marker.stat().st_mtime_ns, top))
            validation_marker = (
                top / "fixed_profile_validation" /
                "fixed_profile_validation_summary.json")
            if core._cleanup_nonempty_file(validation_marker):
                validation_candidates.append(
                    (validation_marker.stat().st_mtime_ns, top))
            for generation in sorted(top.glob("auto_*")):
                if generation.is_symlink() or not generation.is_dir():
                    continue
                summary = (generation / "identity_reconciliation_figures" /
                           "ambient_swap_figure_summary.json")
                manifest = (generation / "identity_reconciliation_figures" /
                            "data" / "ambient_swap_figure_manifest.tsv")
                if (core._cleanup_nonempty_file(summary) and
                        core._cleanup_nonempty_file(manifest)):
                    swap_candidates.append((
                        max(summary.stat().st_mtime_ns,
                            manifest.stat().st_mtime_ns),
                        generation, top))

    latest_plot = newest(plot_candidates)
    latest_validation = newest(validation_candidates)
    latest_swap = max(
        swap_candidates,
        key=lambda item: (item[0], str(item[1])),
        default=None)
    keep_tops = set()
    if latest_plot:
        keep_tops.add(latest_plot[1].resolve())
        kept.append(("AMBIENT_PLOTS", str(latest_plot[1])))
    if latest_validation:
        keep_tops.add(latest_validation[1].resolve())
        kept.append(("AMBIENT_VALIDATE", str(latest_validation[1])))
    keep_swap_generation = None
    if latest_swap:
        keep_swap_generation = latest_swap[1].resolve()
        keep_tops.add(latest_swap[2].resolve())
        kept.append(("AMBIENT_SWAP_TEST", str(latest_swap[1])))

    recognized_names = tuple(
        sorted(set(spec.get("condition_names", ())), key=len, reverse=True))

    def recognized_ambient_root(top):
        return (
            core._cleanup_nonempty_file(
                top / "data" / "ambient_plot_worker_spec.json") or
            (top / "fixed_profile_validation").exists() or
            (top / "contam_r").exists() or
            (top / "kde").exists() or
            "ambient-swap-test" in top.name or
            top.name.startswith("selected_") or
            any(top.name.startswith(name) for name in recognized_names)
        )

    # Scientific dispatches can point at any retained generation, including a
    # subset that never requested figures. Report completion is independent.
    protected_science = set()
    for top in top_children:
        for selection in (top, *top.glob("auto_*")):
            if any(p.is_dir() for p in selection.glob("identity_evidence*")):
                protected_science.add(selection.resolve())
                keep_tops.add(top.resolve())
                kept.append(("IDENTITY_EVIDENCE", str(selection)))

    if top_children and not (latest_plot or latest_validation or latest_swap or protected_science):
        raise RuntimeError(
            "ambient_rna contains directories but no completed result marker; "
            "refusing to delete any aggregate result")

    for top in top_children:
        if not recognized_ambient_root(top):
            kept.append(("UNRECOGNIZED", str(top)))
            continue
        if top.resolve() not in keep_tops:
            remove_tree(
                top, ambient_root, "aggregate_results",
                "older aggregate result generation")
            continue
        if keep_swap_generation is not None:
            for generation in sorted(top.glob("auto_*")):
                if (generation.is_dir() and not generation.is_symlink() and
                        generation.resolve() != keep_swap_generation and
                        generation.resolve() not in protected_science):
                    remove_tree(
                        generation, ambient_root, "aggregate_results",
                        "older AMBIENT_SWAP_TEST generation")

    # Remove stale PDF/PNG files from the retained AMBIENT_PLOTS tree.  The
    # current Python and contam.R manifests define the complete allowed set.
    if latest_plot and latest_plot[1].is_dir():
        current_plot = latest_plot[1]
        allowed_figures = set()

        def current_plot_path(value):
            """Resolve current or frozen pre-migration plot-manifest paths."""
            raw = Path(str(value).strip())
            candidates = [raw if raw.is_absolute() else current_plot / raw]
            if raw.is_absolute() and not is_within(raw, current_plot):
                # Completed manifests retain their original absolute prefix.
                # Anchor the unchanged suffix on this physical plot-generation
                # directory without rewriting historical evidence files.
                matching = [
                    index for index, part in enumerate(raw.parts)
                    if part == current_plot.name
                ]
                for index in reversed(matching):
                    candidates.append(
                        current_plot.joinpath(*raw.parts[index + 1:]))
            for candidate in candidates:
                if is_within(candidate, current_plot):
                    return candidate.resolve()
            return None

        manifest = current_plot / "data" / "plot_manifest.tsv"
        try:
            with manifest.open("r", encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    value = str(row.get("path", "")).strip()
                    if not value:
                        continue
                    path = current_plot_path(value)
                    if path is not None:
                        allowed_figures.add(path)
        except OSError:
            pass
        task_manifest = current_plot / "data" / "contam_r_tasks.tsv"
        if core._cleanup_nonempty_file(task_manifest):
            with task_manifest.open(
                    "r", encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    prefix = str(row.get("output_prefix", "")).strip()
                    if not prefix:
                        continue
                    for suffix in (".contam.pdf", ".contam.png"):
                        path = current_plot_path(prefix + suffix)
                        if path is not None:
                            allowed_figures.add(path)
        for root_text, dirnames, filenames in os.walk(current_plot):
            dirnames[:] = [
                name for name in dirnames
                if not Path(root_text, name).is_symlink() and not name.startswith("identity_evidence")]
            for filename in filenames:
                if not filename.lower().endswith((".pdf", ".png")):
                    continue
                path = Path(root_text, filename)
                if path.resolve() not in allowed_figures:
                    remove_file(
                        path, "aggregate_figures",
                        "not present in newest plot manifests")

    # Abandoned staging/backup directories are generated only by figure jobs.
    if ambient_root.is_dir():
        stale_dirs = []
        for root_text, dirnames, _ in os.walk(ambient_root):
            dirnames[:] = [name for name in dirnames if not name.startswith("identity_evidence")]
            for name in list(dirnames):
                if (name == ".staging" or ".staging." in name or
                        ".previous." in name or
                        name.startswith(".cleanup_delete_")):
                    path = Path(root_text, name)
                    if not path.is_symlink():
                        stale_dirs.append(path)
        for path in sorted(stale_dirs, key=lambda item: len(item.parts), reverse=True):
            if path.exists():
                remove_tree(
                    path, ambient_root, "aggregate_staging",
                    "abandoned staging or backup directory")

    # Figure jobs now write physically beneath the centralized figure root.
    # Validate those locations without creating compatibility symlinks.
    figure_root.mkdir(parents=True, exist_ok=True)
    if figure_root.is_symlink() or not figure_root.is_dir():
        raise RuntimeError(f"unsafe central figure root: {figure_root}")
    figure_targets = {
        "ambient_plots": latest_plot[1] if latest_plot else None,
        "ambient_validation": (
            latest_validation[1] / "fixed_profile_validation" / "figures"
            if latest_validation else None),
        "ambient_swap_test": (
            latest_swap[1] / "identity_reconciliation_figures"
            if latest_swap else None),
    }
    for name, target in figure_targets.items():
        if target is None or not target.is_dir():
            continue
        target = target.resolve()
        if not is_within(target, figure_root.resolve()):
            raise RuntimeError(
                f"physical figure target escaped central figure root: {target}")
        kept.append((f"FIGURE_DIRECTORY:{name}", str(target)))

    # ---- Per-library generated profiles and versioned swap results ----
    for lib_num in libraries:
        demux = (mapping_root / f"{spec['library_prefix']}{lib_num}" /
                 spec["demux_subdir"])
        swap_root = demux / core.AMBIENT_SWAP_TEST_DIRNAME
        if swap_root.is_dir() and not swap_root.is_symlink():
            generations = [
                path for path in swap_root.glob("auto_*")
                if path.is_dir() and not path.is_symlink()]
            ranked = [(core._cleanup_profile_rank(path), path) for path in generations]
            keep_generation = max(
                ranked,
                key=lambda item: (
                    item[0][0], item[0][1], str(item[1])),
                default=None)
            if keep_generation:
                kept.append((
                    f"lib{lib_num}:AMBIENT_SWAP_TEST",
                    str(keep_generation[1])))
                for _, path in ranked:
                    if path.resolve() != keep_generation[1].resolve():
                        remove_tree(
                            path, swap_root,
                            f"lib{lib_num}_swap_results",
                            "older per-library swap-test generation")

        for candidate_set in ("applied", "exploratory", "supported"):
            validation_root = (
                demux / core.IDENTITY_AMBIENT_DIRNAME / candidate_set /
                core.AMBIENT_VALIDATION_DIRNAME)
            fixed_dir = validation_root / "fixed_profile"
            plan_dir = validation_root / "plan"
            if not fixed_dir.is_dir() or fixed_dir.is_symlink():
                continue
            protected = set()
            for plan_path in sorted(plan_dir.glob("*.json")):
                try:
                    with plan_path.open("r", encoding="utf-8") as handle:
                        plan = json.load(handle)
                except (OSError, json.JSONDecodeError):
                    continue
                for key in ("fixed_profile", "fixed_diagnostics"):
                    value = str(plan.get(key, "")).strip()
                    if value:
                        path = Path(value)
                        if is_within(path, fixed_dir):
                            protected.add(path.resolve())
            if not protected:
                continue
            for path in sorted(fixed_dir.iterdir()):
                if (path.is_file() and not path.is_symlink() and
                        path.suffix in {".contam_prof", ".tsv"} and
                        path.resolve() not in protected):
                    remove_file(
                        path, f"lib{lib_num}_fixed_profiles",
                        "not referenced by the current validation plan")

    # ---- All-stage logs: retain newest attempt per logical job/task ----
    if log_root.is_dir() and not log_root.is_symlink():
        attempts = {}
        one_job = re.compile(r"^(.*)_(\d+)$")
        array_job = re.compile(r"^(.*)_(\d+)_(\d+)$")
        for root_text, dirnames, filenames in os.walk(log_root):
            dirnames[:] = [
                name for name in dirnames
                if not Path(root_text, name).is_symlink() and not name.startswith("identity_evidence")]
            relative_root = str(Path(root_text).resolve().relative_to(log_root))
            for filename in filenames:
                extension = Path(filename).suffix.lower()
                if extension not in {".out", ".err"}:
                    continue
                stem = filename[:-len(extension)]
                match = array_job.match(stem)
                if match:
                    logical = (relative_root, match.group(1), match.group(3))
                    attempt = match.group(2)
                else:
                    match = one_job.match(stem)
                    if not match:
                        continue
                    logical = (relative_root, match.group(1), "")
                    attempt = match.group(2)
                path = Path(root_text, filename)
                key = (logical, attempt)
                attempts.setdefault(key, []).append(path)
        by_logical = {}
        for (logical, attempt), paths in attempts.items():
            score = max(path.stat().st_mtime_ns for path in paths)
            by_logical.setdefault(logical, []).append(
                (score, int(attempt), paths))
        for logical, candidates in by_logical.items():
            winner = max(candidates, key=lambda item: (item[0], item[1]))
            for candidate in candidates:
                if candidate is winner:
                    continue
                for path in candidate[2]:
                    remove_file(
                        path, "logs",
                        "older attempt for logical job " + "/".join(logical))

    # ---- Generated orchestration artifacts: retain newest hashed variant ----
    if script_root.is_dir() and not script_root.is_symlink():
        grouped = {}
        hash_token = re.compile(r"(?<![0-9A-Fa-f])[0-9A-Fa-f]{8,64}(?![0-9A-Fa-f])")
        for path in sorted(script_root.iterdir()):
            if path.is_symlink() or not path.is_file():
                continue
            if ".tmp." in path.name:
                remove_file(
                    path, "slurm_scripts", "abandoned temporary artifact")
                continue
            if path.suffix.lower() not in {".sbatch", ".json", ".tsv"}:
                continue
            normalized = hash_token.sub("HASH", path.name)
            grouped.setdefault(normalized, []).append(path)
        for normalized, paths in grouped.items():
            if len(paths) < 2:
                continue
            winner = max(
                paths, key=lambda path: (path.stat().st_mtime_ns, path.name))
            for path in paths:
                if path != winner:
                    remove_file(
                        path, "slurm_scripts",
                        f"older generated artifact family {normalized}")

    protected_roots = sorted(expected_names & {
        child.name for child in aggregate_root.iterdir()
        if child.exists() or child.is_symlink()})
    summary_path = aggregate_root / "cleanup_results_summary.tsv"
    tmp_summary = summary_path.with_name(
        f".{summary_path.name}.tmp.{job_id}")
    with tmp_summary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("scope", "action", "path", "reason"))
        for row in records:
            writer.writerow(row)
        for scope, path in kept:
            writer.writerow((scope, "kept", path, "newest completed result"))
    os.replace(tmp_summary, summary_path)

    state = {
        "schema_version": 1,
        "orchestrator_release": core.ORCHESTRATOR_RELEASE,
        "completed_at": datetime.now().astimezone().isoformat(),
        "removed_count": len(records),
        "kept_results": [
            {"scope": scope, "path": path} for scope, path in kept],
        "protected_aggregate_roots": protected_roots,
        "summary": str(summary_path),
    }
    state_path = aggregate_root / "cleanup_results_state.json"
    tmp_state = state_path.with_name(f".{state_path.name}.tmp.{job_id}")
    with tmp_state.open("w", encoding="utf-8") as handle:
        json.dump(state, handle, indent=2, sort_keys=True)
        handle.write("\n")
    os.replace(tmp_state, state_path)
    print(f"CLEANUP_RESULTS removed {len(records)} obsolete item(s)")
    print(f"Cleanup ledger: {summary_path}")
    print("Canonical in-place stage outputs and shared inputs were preserved")


def _gex_extract_library_number(value):
    text = str(value).strip()
    if text.lower().startswith("lib"):
        text = text[3:]
    else:
        text = text.split("_")[-1]
    return int(text)


def _gex_canonical_barcode(value):
    """Match the barcode convention already used by PLOIDY_NN output."""
    return str(value).strip().split("-", 1)[0]


def gex_run_auto_cluster_worker(spec_path):
    """Create RNA-only numbered nuisance clusters or reuse an H5AD column."""
    import gzip
    import numpy as np

    try:
        import scipy.io
        import scipy.sparse
        from sklearn.decomposition import TruncatedSVD
        from sklearn.metrics import adjusted_rand_score, silhouette_score
        from sklearn.neighbors import KNeighborsClassifier, NearestNeighbors
    except ImportError as exc:
        raise RuntimeError(
            "GEX automatic clustering requires scipy and scikit-learn "
            "from the configured genomics-base environment") from exc

    with open(spec_path, "r", encoding="utf-8") as handle:
        spec = json.load(handle)
    h5ad_path = spec["h5ad"]
    lib_num = int(spec["library"])
    source_mode = str(spec["source_mode"])
    n_components = int(spec["pca_components"])
    seed = int(spec["random_seed"])
    output = Path(spec["output"])
    qc_output = Path(spec["qc_output"])
    contract_output = Path(spec["contract_output"])

    with gzip.open(spec["mex_barcodes"], "rt", encoding="utf-8",
                   errors="replace") as handle:
        mex_barcode_list = [
            core._gex_canonical_barcode(line) for line in handle if line.strip()]
    if not mex_barcode_list:
        raise RuntimeError(f"filtered MEX barcode file is empty: {spec['mex_barcodes']}")
    if len(set(mex_barcode_list)) != len(mex_barcode_list):
        raise RuntimeError(
            f"lib{lib_num}: filtered MEX contains duplicate canonical barcodes")
    mex_index = {barcode: idx for idx, barcode in enumerate(mex_barcode_list)}
    mex_barcodes = set(mex_barcode_list)

    adata = None
    libraries = np.asarray([], dtype=int)
    if source_mode == "auto":
        # The per-library filtered MEX is authoritative. Do not inherit prior
        # notebook or NN-H5AD cell filtering in automatic mode.
        selected = np.arange(len(mex_barcode_list), dtype=int)
        selected_barcodes = np.asarray(mex_barcode_list, dtype=object)
        mex_columns = selected.copy()
        n_h5ad_library_cells = 0
    elif source_mode == "h5ad":
        try:
            import anndata as ad
        except ImportError as exc:
            raise RuntimeError(
                "--gex-cluster-source h5ad requires anndata from the configured "
                "genomics-base environment") from exc
        adata = ad.read_h5ad(h5ad_path, backed="r")
        if "library" not in adata.obs.columns:
            raise RuntimeError(f"NN H5AD has no obs['library'] column: {h5ad_path}")
        libraries = np.asarray([
            core._gex_extract_library_number(value)
            for value in adata.obs["library"].astype(str).values], dtype=int)
        obs_names = np.asarray(adata.obs_names.astype(str))
        canonical = np.asarray([
            core._gex_canonical_barcode(value) for value in obs_names], dtype=object)
        selected = np.flatnonzero(
            (libraries == lib_num) & np.isin(canonical, list(mex_barcodes)))
        if selected.size < max(2, int(spec["minimum_cells"])):
            raise RuntimeError(
                f"lib{lib_num}: only {selected.size} NN-H5AD cells overlap the "
                f"filtered MEX; minimum is {spec['minimum_cells']}")
        selected_barcodes = canonical[selected]
        if len(set(selected_barcodes.tolist())) != selected.size:
            raise RuntimeError(
                f"lib{lib_num}: NN H5AD contains duplicate canonical barcodes")
        mex_columns = np.asarray(
            [mex_index[barcode] for barcode in selected_barcodes], dtype=int)
        n_h5ad_library_cells = int((libraries == lib_num).sum())
    else:
        raise RuntimeError(f"unknown GEX cluster source mode: {source_mode}")

    def read_features():
        rows = []
        opener = gzip.open if str(spec["mex_features"]).endswith(".gz") else open
        with opener(spec["mex_features"], "rt", encoding="utf-8",
                    errors="replace") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 2:
                    continue
                rows.append((fields[1], fields[2] if len(fields) > 2 else ""))
        return rows

    def load_expression():
        feature_rows = read_features()
        matrix_opener = (
            gzip.open if str(spec["mex_matrix"]).endswith(".gz") else open)
        with matrix_opener(spec["mex_matrix"], "rb") as handle:
            matrix = scipy.io.mmread(handle)
        matrix = scipy.sparse.csr_matrix(matrix)
        if matrix.shape[0] != len(feature_rows):
            raise RuntimeError(
                f"lib{lib_num}: MEX feature rows ({len(feature_rows)}) do not "
                f"match matrix rows ({matrix.shape[0]})")
        if matrix.shape[1] != len(mex_barcode_list):
            raise RuntimeError(
                f"lib{lib_num}: MEX barcode rows ({len(mex_barcode_list)}) do "
                f"not match matrix columns ({matrix.shape[1]})")
        gex_rows = [
            idx for idx, (_, feature_type) in enumerate(feature_rows)
            if not feature_type or feature_type == spec["feature_type"]]
        if not gex_rows:
            raise RuntimeError(
                f"lib{lib_num}: no {spec['feature_type']!r} features in MEX")
        genes = np.asarray([feature_rows[idx][0] for idx in gex_rows],
                           dtype=object)
        expression = matrix[gex_rows, :][:, mex_columns].T.tocsr()
        expression.sum_duplicates()
        expression.eliminate_zeros()
        return expression, genes

    def load_marker_genes():
        path = spec.get("marker_genes")
        if not path:
            return set()
        markers = set()
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                line = line.strip()
                if line and not line.startswith("#"):
                    markers.add(re.split(r"[\t, ]+", line, maxsplit=1)[0])
        return markers

    def make_embedding(expression, genes, anchor_mask):
        anchor_expression = expression[anchor_mask, :].tocsr()
        detected = np.diff(anchor_expression.tocsc().indptr)
        min_detected = max(3, int(math.ceil(anchor_expression.shape[0] * 0.001)))
        technical = np.asarray([
            bool(re.search(spec["clustering_exclude_regex"], str(gene)))
            if spec["clustering_exclude_regex"] else False
            for gene in genes], dtype=bool)
        eligible = (detected >= min_detected) & ~technical
        eligible_idx = np.flatnonzero(eligible)
        if eligible_idx.size < 2:
            raise RuntimeError(
                f"lib{lib_num}: fewer than two nontechnical expressed genes "
                "remain for automatic clustering")

        # Poisson deviance ranks departures from constant relative expression
        # directly on raw UMI counts.  Unlike dispersion-HVG selection it has no
        # log-normalization/pseudocount-dependent mean-variance fit.
        cell_totals = np.asarray(anchor_expression.sum(axis=1)).ravel()
        gene_totals = np.asarray(anchor_expression.sum(axis=0)).ravel()
        grand_total = float(gene_totals.sum())
        if grand_total <= 0 or np.any(cell_totals <= 0):
            raise RuntimeError(
                f"lib{lib_num}: zero-count anchor encountered in raw MEX")
        deviance = np.full(expression.shape[1], -np.inf, dtype=np.float64)
        anchor_csc = anchor_expression[:, eligible_idx].tocsc()
        for local_idx, gene_idx in enumerate(eligible_idx):
            start, end = anchor_csc.indptr[local_idx:local_idx + 2]
            rows = anchor_csc.indices[start:end]
            values = anchor_csc.data[start:end].astype(np.float64, copy=False)
            proportion = gene_totals[gene_idx] / grand_total
            expected = cell_totals[rows] * proportion
            good = (values > 0) & (expected > 0)
            if np.any(good):
                deviance[gene_idx] = 2.0 * np.sum(
                    values[good] * np.log(values[good] / expected[good]))

        data_feature_count = int(spec["data_features"])
        if data_feature_count <= 0 or data_feature_count >= eligible_idx.size:
            chosen = set(eligible_idx.tolist())
            feature_selection = "all_detected_nontechnical_genes"
        else:
            ranked = eligible_idx[np.argsort(deviance[eligible_idx])[::-1]]
            chosen = set(ranked[:data_feature_count].tolist())
            feature_selection = "poisson_deviance"

        markers = load_marker_genes()
        markers_present = set()
        if markers:
            for idx, gene in enumerate(genes):
                if str(gene) in markers and detected[idx] > 0 and not technical[idx]:
                    chosen.add(idx)
                    markers_present.add(str(gene))
        feature_idx = np.asarray(sorted(chosen), dtype=int)
        if feature_idx.size < 2:
            raise RuntimeError(f"lib{lib_num}: too few clustering features")

        cell_totals_all = np.asarray(expression.sum(axis=1)).ravel()
        normalized = expression[:, feature_idx].astype(np.float32, copy=True)
        normalized = scipy.sparse.diags(
            10000.0 / np.maximum(cell_totals_all, 1.0)) @ normalized
        normalized = normalized.tocsr()
        normalized.data = np.log1p(normalized.data)
        max_components = min(
            n_components, int(anchor_mask.sum()) - 1, feature_idx.size - 1)
        if max_components < 2:
            raise RuntimeError(f"lib{lib_num}: too few dimensions for clustering")
        reducer = TruncatedSVD(n_components=max_components, random_state=seed)
        reducer.fit(normalized[anchor_mask, :])
        result = np.asarray(reducer.transform(normalized), dtype=np.float32)
        return result, feature_selection, feature_idx, markers, markers_present

    expression = None
    genes = None
    embedding = None
    embedding_source = "not_required"
    feature_selection = "not_required"
    feature_idx = np.asarray([], dtype=int)
    markers_requested = set()
    markers_present = set()
    cell_gene_counts = None

    raw_labels = None
    if source_mode == "h5ad":
        column = str(spec["h5ad_cluster_column"])
        if column not in adata.obs.columns:
            raise RuntimeError(
                f"NN H5AD has no obs[{column!r}] column: {h5ad_path}")
        raw_labels = np.asarray(adata.obs[column].astype(object).values[selected],
                                dtype=object)
        label_present = np.asarray([
            value is not None and str(value).strip() not in {"", "nan", "None", "<NA>"}
            for value in raw_labels], dtype=bool)
        if not np.any(label_present):
            raise RuntimeError(
                f"lib{lib_num}: H5AD column {column!r} has no usable labels")
        label_names = sorted({str(value) for value in raw_labels[label_present]})
        label_to_int = {name: idx for idx, name in enumerate(label_names)}
        labels = np.full(selected.size, -1, dtype=int)
        labels[label_present] = [
            label_to_int[str(value)] for value in raw_labels[label_present]]
        anchor_mask = label_present
        candidate_metrics = []
        chosen_resolution = None
        chosen_stability = None
        chosen_silhouette = None
        chosen_modularity = None
        if not np.all(label_present):
            expression, genes = load_expression()
            cell_gene_counts = np.diff(expression.indptr)
            embedding, feature_selection, feature_idx, markers_requested, markers_present = (
                make_embedding(expression, genes, anchor_mask))
            embedding_source = "raw_mex_log1p_truncated_svd_for_label_transfer"
            classifier = KNeighborsClassifier(
                n_neighbors=min(15, int(anchor_mask.sum())), weights="distance")
            classifier.fit(embedding[anchor_mask], labels[anchor_mask])
            labels[~anchor_mask] = classifier.predict(embedding[~anchor_mask])
            confidence = np.ones(selected.size, dtype=float)
            confidence[~anchor_mask] = np.max(
                classifier.predict_proba(embedding[~anchor_mask]), axis=1)
        else:
            confidence = np.ones(selected.size, dtype=float)
    elif source_mode == "auto":
        expression, genes = load_expression()
        cell_gene_counts = np.diff(expression.indptr)
        anchor_mask = cell_gene_counts >= int(spec["minimum_genes"])
        if anchor_mask.sum() < max(2, int(spec["minimum_cells"]) * 2):
            raise RuntimeError(
                f"lib{lib_num}: only {int(anchor_mask.sum())} cells meet the "
                f"permissive {spec['minimum_genes']}-gene anchor floor")
        embedding, feature_selection, feature_idx, markers_requested, markers_present = (
            make_embedding(expression, genes, anchor_mask))
        embedding_source = "raw_mex_poisson_deviance_log1p_truncated_svd"
        if (embedding.ndim != 2 or embedding.shape[0] != selected.size or
                embedding.shape[1] < 2 or not np.isfinite(embedding).all()):
            raise RuntimeError(
                f"lib{lib_num}: invalid clustering embedding shape {embedding.shape}")

        try:
            import igraph as ig
            import leidenalg
        except ImportError as exc:
            raise RuntimeError(
                "automatic GEX clustering requires python-igraph and leidenalg "
                "from the configured genomics-base environment") from exc

        anchor_embedding = embedding[anchor_mask]
        n_neighbors = min(
            int(spec["neighbors"]), anchor_embedding.shape[0] - 1)
        if n_neighbors < 2:
            raise RuntimeError(f"lib{lib_num}: too few anchor cells for neighbors")
        neighbor_model = NearestNeighbors(
            n_neighbors=n_neighbors + 1, metric="euclidean", n_jobs=-1)
        neighbor_model.fit(anchor_embedding)
        distances, neighbors = neighbor_model.kneighbors(anchor_embedding)
        edge_weights = {}
        for row in range(anchor_embedding.shape[0]):
            for distance, col in zip(distances[row, 1:], neighbors[row, 1:]):
                left, right = sorted((int(row), int(col)))
                if left == right:
                    continue
                weight = 1.0 / (1.0 + float(distance))
                edge_weights[(left, right)] = max(
                    weight, edge_weights.get((left, right), 0.0))
        graph = ig.Graph(
            n=anchor_embedding.shape[0], edges=list(edge_weights), directed=False)
        graph.es["weight"] = list(edge_weights.values())

        resolutions = [
            float(value) for value in str(spec["resolution_grid"]).split(",")
            if value.strip()]
        repeats = int(spec["stability_repeats"])
        candidate_metrics = []
        candidate_labels = {}
        rng = np.random.default_rng(seed)
        silhouette_indices = np.arange(anchor_embedding.shape[0])
        if silhouette_indices.size > 5000:
            silhouette_indices = np.sort(rng.choice(
                silhouette_indices, size=5000, replace=False))
        for resolution in resolutions:
            repeat_labels = []
            for repeat in range(repeats):
                partition = leidenalg.find_partition(
                    graph, leidenalg.RBConfigurationVertexPartition,
                    weights="weight", resolution_parameter=resolution,
                    seed=seed + repeat, n_iterations=-1)
                repeat_labels.append(np.asarray(partition.membership, dtype=int))
            first = repeat_labels[0]
            cluster_counts = np.bincount(first)
            n_clusters = int(cluster_counts.size)
            stability_pairs = [
                adjusted_rand_score(repeat_labels[left], repeat_labels[right])
                for left in range(repeats)
                for right in range(left + 1, repeats)]
            stability = float(np.mean(stability_pairs)) if stability_pairs else 1.0
            silhouette = float("nan")
            if 1 < n_clusters < silhouette_indices.size:
                silhouette = float(silhouette_score(
                    anchor_embedding[silhouette_indices],
                    first[silhouette_indices], metric="euclidean"))
            modularity = float(graph.modularity(first.tolist(), weights="weight"))
            metric = {
                "resolution": resolution, "clusters": n_clusters,
                "minimum_cluster_cells": int(cluster_counts.min()),
                "stability_ari": stability, "silhouette": silhouette,
                "modularity": modularity,
            }
            candidate_metrics.append(metric)
            candidate_labels[resolution] = first

        valid = [
            item for item in candidate_metrics
            if item["clusters"] >= 2 and
            item["minimum_cluster_cells"] >= int(spec["minimum_cells"]) and
            math.isfinite(item["silhouette"])]
        if not valid:
            raise RuntimeError(
                f"lib{lib_num}: no Leiden resolution produced at least two "
                f"clusters with >= {spec['minimum_cells']} anchor cells each; "
                "inspect the cluster QC or expand --gex-auto-resolution-grid")
        best_stability = max(item["stability_ari"] for item in valid)
        stable = [
            item for item in valid
            if item["stability_ari"] >= best_stability - 0.05]
        chosen = max(
            stable,
            key=lambda item: (
                item["silhouette"], item["modularity"],
                -item["clusters"], -item["resolution"]))
        chosen_resolution = float(chosen["resolution"])
        chosen_stability = float(chosen["stability_ari"])
        chosen_silhouette = float(chosen["silhouette"])
        chosen_modularity = float(chosen["modularity"])
        anchor_labels = candidate_labels[chosen_resolution]
        labels = np.full(selected.size, -1, dtype=int)
        labels[anchor_mask] = anchor_labels
        confidence = np.ones(selected.size, dtype=float)
        if np.any(~anchor_mask):
            classifier = KNeighborsClassifier(
                n_neighbors=min(15, int(anchor_mask.sum())), weights="distance")
            classifier.fit(anchor_embedding, anchor_labels)
            labels[~anchor_mask] = classifier.predict(embedding[~anchor_mask])
            confidence[~anchor_mask] = np.max(
                classifier.predict_proba(embedding[~anchor_mask]), axis=1)
    else:
        raise RuntimeError(f"unknown GEX cluster source mode: {source_mode}")

    if np.any(labels < 0):
        raise RuntimeError(f"lib{lib_num}: not every selected cell received a cluster")
    n_clusters = len(set(labels.tolist()))
    if n_clusters < 2:
        raise RuntimeError(f"lib{lib_num}: clustering produced fewer than two groups")

    # Deterministic arbitrary numbering.  H5AD-column labels are ordered by
    # their source names; automatic Leiden labels are ordered by centroids.
    if source_mode == "auto":
        centroids = []
        for label in sorted(set(labels.tolist())):
            members = embedding[labels == label]
            centroids.append((tuple(np.mean(members, axis=0).tolist()), label))
        label_order = [old for _, old in sorted(centroids)]
    else:
        label_order = sorted(set(labels.tolist()))
    old_to_new = {old: new for new, old in enumerate(label_order)}
    labels = np.asarray([old_to_new[int(label)] for label in labels], dtype=int)
    n_clusters = len(old_to_new)

    output.parent.mkdir(parents=True, exist_ok=True)
    cluster_tmp = output.with_name(output.name + f".tmp.{os.getpid()}")
    with cluster_tmp.open("w", encoding="utf-8") as handle:
        for barcode, label in sorted(zip(selected_barcodes, labels)):
            handle.write(f"{barcode}\t{label}\n")
    os.replace(cluster_tmp, output)

    counts = {int(label): int((labels == label).sum())
              for label in sorted(set(labels.tolist()))}
    core._gex_atomic_tsv(
        qc_output,
        ["library", "cluster", "n_cells", "n_anchor_cells",
         "n_transferred_cells", "median_assignment_confidence",
         "minimum_assignment_confidence", "n_h5ad_library_cells",
         "n_mex_barcodes", "n_overlap_cells", "source_mode",
         "embedding_source", "embedding_dimensions", "feature_selection",
         "selected_features", "marker_genes_requested",
         "marker_genes_present", "realized_clusters", "chosen_resolution",
         "stability_ari", "silhouette", "modularity", "random_seed"],
        ({
            "library": lib_num, "cluster": label, "n_cells": count,
            "n_anchor_cells": int(((labels == label) & anchor_mask).sum()),
            "n_transferred_cells": int(((labels == label) & ~anchor_mask).sum()),
            "median_assignment_confidence": float(np.median(confidence[labels == label])),
            "minimum_assignment_confidence": float(np.min(confidence[labels == label])),
            "n_h5ad_library_cells": n_h5ad_library_cells,
            "n_mex_barcodes": len(mex_barcode_list),
            "n_overlap_cells": int(selected.size),
            "source_mode": source_mode, "embedding_source": embedding_source,
            "embedding_dimensions": int(embedding.shape[1]) if embedding is not None else 0,
            "feature_selection": feature_selection,
            "selected_features": int(feature_idx.size),
            "marker_genes_requested": len(markers_requested),
            "marker_genes_present": len(markers_present),
            "realized_clusters": n_clusters,
            "chosen_resolution": chosen_resolution,
            "stability_ari": chosen_stability,
            "silhouette": chosen_silhouette,
            "modularity": chosen_modularity, "random_seed": seed,
        } for label, count in counts.items()))
    contract = dict(spec)
    contract.update({
        "schema_version": 2, "source_mode": source_mode,
        "embedding_source": embedding_source,
        "embedding_dimensions": int(embedding.shape[1]) if embedding is not None else 0,
        "feature_selection": feature_selection,
        "selected_features": int(feature_idx.size),
        "marker_genes_requested": sorted(markers_requested),
        "marker_genes_present": sorted(markers_present),
        "n_h5ad_library_cells": n_h5ad_library_cells,
        "n_mex_barcodes": len(mex_barcode_list),
        "n_overlap_cells": int(selected.size), "realized_clusters": n_clusters,
        "n_anchor_cells": int(anchor_mask.sum()),
        "n_transferred_cells": int((~anchor_mask).sum()),
        "candidate_metrics": candidate_metrics,
        "chosen_resolution": chosen_resolution,
        "cluster_labels_are_semantic": False,
    })
    core._ambient_write_json(contract_output, contract)
    print(
        f"GEX_AMBIENT {source_mode} clusters: lib{lib_num}, {selected.size} "
        f"cells, {n_clusters} numbered groups -> {output}")


def gex_run_cluster_intersection_worker(spec_path):
    """Write the exact cluster/MEX/valid-contamination intersection for a fit."""
    import gzip

    with open(spec_path, "r", encoding="utf-8") as handle:
        spec = json.load(handle)

    def canonical(value):
        return core._gex_canonical_barcode(value)

    mex_barcode_list = []
    opener = gzip.open if str(spec["mex_barcodes"]).endswith(".gz") else open
    with opener(spec["mex_barcodes"], "rt", encoding="utf-8",
                errors="replace") as handle:
        for line in handle:
            if line.strip():
                mex_barcode_list.append(canonical(line))
    if len(set(mex_barcode_list)) != len(mex_barcode_list):
        raise RuntimeError(
            "filtered MEX has duplicate canonical barcodes; cohort subsetting "
            "would be ambiguous")
    mex_barcodes = set(mex_barcode_list)

    valid_rates = set()
    seen_rate_barcodes = set()
    boundary_rate_rows = 0
    invalid_rate_rows = 0
    duplicate_rate_rows = 0
    with open(spec["contam_rate"], "r", encoding="utf-8",
              errors="replace") as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 2:
                if fields:
                    invalid_rate_rows += 1
                continue
            try:
                rate = float(fields[1])
            except ValueError:
                invalid_rate_rows += 1
                continue
            if not math.isfinite(rate) or not 0.0 <= rate <= 1.0:
                invalid_rate_rows += 1
                continue
            barcode = canonical(fields[0])
            if barcode in seen_rate_barcodes:
                duplicate_rate_rows += 1
                continue
            seen_rate_barcodes.add(barcode)
            if rate == 1.0:
                # A supported upper-boundary contamination fit has no
                # endogenous RNA contribution. It is valid estimator output,
                # but cannot inform cluster-specific expression. Exclude the
                # cell from the exact GEX MEX subset and retain the exclusion
                # count in input QC rather than aborting the whole library.
                boundary_rate_rows += 1
                continue
            valid_rates.add(barcode)

    source_clusters = {}
    duplicate_cluster_rows = 0
    malformed_cluster_rows = 0
    with open(spec["source_clusters"], "r", encoding="utf-8",
              errors="replace") as handle:
        for line in handle:
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            if len(fields) != 2:
                malformed_cluster_rows += 1
                continue
            barcode = canonical(fields[0])
            label = fields[1]
            if barcode in source_clusters:
                duplicate_cluster_rows += 1
                continue
            source_clusters[barcode] = label

    if malformed_cluster_rows or duplicate_cluster_rows:
        raise RuntimeError(
            "cluster source must be headerless unique-barcode two-column text; "
            f"malformed={malformed_cluster_rows}, duplicates={duplicate_cluster_rows}")
    if invalid_rate_rows or duplicate_rate_rows:
        raise RuntimeError(
            "contamination-rate input must contain unique barcodes and finite "
            f"rates in [0,1]; invalid={invalid_rate_rows}, "
            f"duplicates={duplicate_rate_rows}")

    eligible = {
        barcode: label for barcode, label in source_clusters.items()
        if barcode in mex_barcodes and barcode in valid_rates}
    labels = sorted(set(eligible.values()))
    minimum = int(spec["minimum_cells"])
    if len(eligible) < minimum:
        raise RuntimeError(
            f"only {len(eligible)} clustered cells have expression and a valid "
            f"contamination rate; minimum is {minimum}")
    if len(labels) < 2:
        raise RuntimeError(
            "fewer than two clusters remain after intersecting expression and "
            "valid contamination-rate cells")

    label_counts = {
        label: sum(value == label for value in eligible.values())
        for label in labels}
    undersized = {
        label: count for label, count in label_counts.items()
        if count < minimum}
    if undersized:
        detail = ", ".join(
            f"{label}={count}" for label, count in sorted(undersized.items()))
        raise RuntimeError(
            "clusters below --gex-min-cluster-cells after intersecting "
            f"expression and valid contamination rates: {detail}; "
            f"minimum per cluster is {minimum}")

    output = Path(spec["output"])
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_name(output.name + f".tmp.{os.getpid()}")
    with tmp.open("w", encoding="utf-8") as handle:
        for barcode in sorted(eligible):
            handle.write(f"{barcode}\t{eligible[barcode]}\n")
    os.replace(tmp, output)

    # ambient_rna_gex iterates every matrix barcode and uses operator[] for
    # contamination rates, so a missing rate otherwise becomes an implicit
    # zero even when that barcode is absent from the cluster file.  Build the
    # exact eligible-column MEX passed to C++ to make that impossible.
    eligible_columns = {}
    eligible_order = []
    for old_column, barcode in enumerate(mex_barcode_list, start=1):
        if barcode in eligible:
            eligible_order.append(barcode)
            eligible_columns[old_column] = len(eligible_order)

    subset_barcodes = Path(spec["subset_barcodes"])
    subset_matrix = Path(spec["subset_matrix"])
    subset_barcodes.parent.mkdir(parents=True, exist_ok=True)
    barcode_tmp = subset_barcodes.with_name(
        subset_barcodes.name + f".tmp.{os.getpid()}")
    with gzip.open(barcode_tmp, "wt", encoding="utf-8") as handle:
        for barcode in eligible_order:
            handle.write(barcode + "\n")
    os.replace(barcode_tmp, subset_barcodes)

    matrix_opener = (
        gzip.open if str(spec["mex_matrix"]).endswith(".gz") else open)

    def read_matrix_header(handle):
        banner = handle.readline()
        if not banner.startswith("%%MatrixMarket matrix coordinate"):
            raise RuntimeError(
                f"unsupported MatrixMarket banner in {spec['mex_matrix']}: "
                f"{banner.strip()!r}")
        comments = []
        while True:
            line = handle.readline()
            if not line:
                raise RuntimeError("MatrixMarket file ends before dimensions")
            if line.startswith("%"):
                comments.append(line)
                continue
            fields = line.split()
            if len(fields) != 3:
                raise RuntimeError(
                    f"invalid MatrixMarket dimensions: {line.strip()!r}")
            try:
                dimensions = tuple(int(value) for value in fields)
            except ValueError as exc:
                raise RuntimeError(
                    f"invalid MatrixMarket dimensions: {line.strip()!r}") from exc
            return banner, comments, dimensions

    retained_nnz = 0
    with matrix_opener(spec["mex_matrix"], "rt", encoding="utf-8",
                       errors="strict") as handle:
        _, _, (n_rows, n_columns, declared_nnz) = read_matrix_header(handle)
        if n_columns != len(mex_barcode_list):
            raise RuntimeError(
                f"MEX matrix has {n_columns} columns but barcodes file has "
                f"{len(mex_barcode_list)} rows")
        observed_nnz = 0
        for line in handle:
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) < 3:
                raise RuntimeError(
                    f"malformed MatrixMarket coordinate: {line.strip()!r}")
            try:
                old_column = int(fields[1])
            except ValueError as exc:
                raise RuntimeError(
                    f"invalid MatrixMarket column: {line.strip()!r}") from exc
            observed_nnz += 1
            retained_nnz += int(old_column in eligible_columns)
        if observed_nnz != declared_nnz:
            raise RuntimeError(
                f"MatrixMarket declares {declared_nnz} entries but contains "
                f"{observed_nnz}")

    matrix_tmp = subset_matrix.with_name(
        subset_matrix.name + f".tmp.{os.getpid()}")
    with matrix_opener(spec["mex_matrix"], "rt", encoding="utf-8",
                       errors="strict") as source, gzip.open(
                           matrix_tmp, "wt", encoding="utf-8") as destination:
        banner, comments, _ = read_matrix_header(source)
        destination.write(banner if banner.endswith("\n") else banner + "\n")
        for comment in comments:
            destination.write(
                comment if comment.endswith("\n") else comment + "\n")
        destination.write(f"{n_rows} {len(eligible_order)} {retained_nnz}\n")
        written_nnz = 0
        for line in source:
            if not line.strip():
                continue
            fields = line.split()
            old_column = int(fields[1])
            new_column = eligible_columns.get(old_column)
            if new_column is not None:
                destination.write(
                    " ".join([fields[0], str(new_column), *fields[2:]]) + "\n")
                written_nnz += 1
        if written_nnz != retained_nnz:
            raise RuntimeError(
                f"eligible MatrixMarket write mismatch: expected {retained_nnz}, "
                f"wrote {written_nnz}")
    os.replace(matrix_tmp, subset_matrix)

    core._gex_atomic_tsv(
        spec["qc_output"],
        ["metric", "value"],
        [
            {"metric": "source_cluster_barcodes", "value": len(source_clusters)},
            {"metric": "mex_barcodes", "value": len(mex_barcodes)},
            {"metric": "valid_contam_rate_barcodes", "value": len(valid_rates)},
            {"metric": "eligible_cluster_barcodes", "value": len(eligible)},
            {"metric": "eligible_clusters", "value": len(labels)},
            {"metric": "eligible_matrix_nonzero_entries", "value": retained_nnz},
            {"metric": "source_clusters_missing_mex",
             "value": sum(barcode not in mex_barcodes for barcode in source_clusters)},
            {"metric": "source_clusters_missing_valid_contam_rate",
             "value": sum(barcode not in valid_rates for barcode in source_clusters)},
            {"metric": "boundary_contam_rate_rows_excluded",
             "value": boundary_rate_rows},
            {"metric": "invalid_contam_rate_rows", "value": invalid_rate_rows},
            {"metric": "duplicate_contam_rate_rows", "value": duplicate_rate_rows},
        ] + [
            {"metric": f"eligible_cluster_{label}_cells", "value": count}
            for label, count in label_counts.items()
        ])
    print(
        f"GEX_AMBIENT eligible cohort: {len(eligible)} cells across "
        f"{len(labels)} clusters -> {output}")


def _gex_atomic_tsv(path, fieldnames, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(tmp, path)


def _gex_rank(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    start = 0
    while start < len(order):
        end = start + 1
        while end < len(order) and values[order[end]] == values[order[start]]:
            end += 1
        rank = (start + end - 1) / 2.0 + 1.0
        for pos in range(start, end):
            ranks[order[pos]] = rank
        start = end
    return ranks


def _gex_correlation(x, y):
    if len(x) < 2 or len(x) != len(y):
        return math.nan
    mx = sum(x) / len(x)
    my = sum(y) / len(y)
    dx = [v - mx for v in x]
    dy = [v - my for v in y]
    denom = math.sqrt(sum(v * v for v in dx) * sum(v * v for v in dy))
    return sum(a * b for a, b in zip(dx, dy)) / denom if denom else math.nan


def gex_run_summary_worker(spec_path):
    """Summarize ambient mass concentration without SNP ascertainment filters."""
    with open(spec_path, "r", encoding="utf-8") as handle:
        spec = json.load(handle)
    out_dir = Path(spec["summary_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    metrics = []
    top_rows = []
    profiles = {}
    metadata = {}
    thresholds = (0.50, 0.80, 0.90, 0.95, 0.99)

    for run in spec["runs"]:
        path = Path(run["profile"])
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"missing GEX ambient profile: {path}")
        values = {}
        with path.open("r", encoding="utf-8", errors="replace", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not reader.fieldnames or "gene" not in reader.fieldnames or "ambient" not in reader.fieldnames:
                raise RuntimeError(f"invalid GEX profile schema: {path}")
            for row in reader:
                gene = str(row.get("gene", "")).strip()
                try:
                    value = float(row.get("ambient", "nan"))
                except (TypeError, ValueError):
                    value = math.nan
                if gene and math.isfinite(value) and value >= 0:
                    values[gene] = values.get(gene, 0.0) + value
        total = sum(values.values())
        if total <= 0:
            raise RuntimeError(f"GEX ambient profile has no positive mass: {path}")
        values = {gene: value / total for gene, value in values.items()}
        ordered = sorted(values.items(), key=lambda item: (-item[1], item[0]))
        cumulative = 0.0
        n_at = {}
        for rank, (gene, mass) in enumerate(ordered, start=1):
            cumulative += mass
            for threshold in thresholds:
                if threshold not in n_at and cumulative >= threshold:
                    n_at[threshold] = rank
            if rank <= int(spec.get("top_n", 200)):
                top_rows.append({
                    **run, "rank": rank, "gene": gene, "ambient_mass": mass,
                    "cumulative_mass": cumulative,
                    "gene_class": ("mitochondrial" if re.search(r"^MT-", gene, re.I)
                                   else "ribosomal_protein" if re.search(r"^RP[SL]", gene, re.I)
                                   else "other"),
                })
        all_masses = sorted(values.values())
        positive = [value for value in all_masses if value > 0]
        n_pos = len(positive)
        n_total = len(all_masses)
        gini = (sum((2 * i - n_total - 1) * value
                    for i, value in enumerate(all_masses, start=1)) /
                (n_total * sum(all_masses))) if n_total else math.nan
        entropy = -sum(value * math.log(value) for value in positive)
        row = {
            **run,
            "n_genes": len(values),
            "n_genes_nonzero": n_pos,
            "gini": gini,
            "shannon_effective_genes": math.exp(entropy),
            "simpson_effective_genes": 1.0 / sum(value * value for value in positive),
            "top10_mass": sum(value for _, value in ordered[:10]),
            "top25_mass": sum(value for _, value in ordered[:25]),
            "top50_mass": sum(value for _, value in ordered[:50]),
            "top100_mass": sum(value for _, value in ordered[:100]),
            "mitochondrial_mass": sum(value for gene, value in values.items()
                                      if re.search(r"^MT-", gene, re.I)),
            "ribosomal_protein_mass": sum(value for gene, value in values.items()
                                           if re.search(r"^RP[SL]", gene, re.I)),
        }
        for threshold in thresholds:
            row[f"n_genes_{int(threshold * 100)}pct"] = n_at.get(threshold, n_pos)
        metrics.append(row)
        key = run["run_key"]
        profiles[key] = values
        metadata[key] = run

    similarity = []
    keys = sorted(profiles)
    for i, key_a in enumerate(keys):
        for key_b in keys[i + 1:]:
            genes = sorted(set(profiles[key_a]) | set(profiles[key_b]))
            p = [profiles[key_a].get(gene, 0.0) for gene in genes]
            q = [profiles[key_b].get(gene, 0.0) for gene in genes]
            midpoint = [(a + b) / 2.0 for a, b in zip(p, q)]
            def kl_div(a, b):
                return sum(x * math.log(x / y) for x, y in zip(a, b)
                           if x > 0 and y > 0)
            denom = math.sqrt(sum(x * x for x in p) * sum(x * x for x in q))
            similarity.append({
                "run_a": key_a, "run_b": key_b,
                "library_a": metadata[key_a]["library"],
                "library_b": metadata[key_b]["library"],
                "condition_a": metadata[key_a]["condition"],
                "condition_b": metadata[key_b]["condition"],
                "assignment_source_a": metadata[key_a]["assignment_source"],
                "assignment_source_b": metadata[key_b]["assignment_source"],
                "cosine_similarity": (sum(a * b for a, b in zip(p, q)) / denom
                                      if denom else math.nan),
                "spearman_correlation": core._gex_correlation(core._gex_rank(p), core._gex_rank(q)),
                "jensen_shannon_divergence": 0.5 * kl_div(p, midpoint) + 0.5 * kl_div(q, midpoint),
                "l1_distance": sum(abs(a - b) for a, b in zip(p, q)),
            })

    metric_fields = [
        "run_key", "library", "condition", "assignment_source", "profile",
        "cluster_source", "clusters", "n_genes", "n_genes_nonzero", "gini",
        "shannon_effective_genes", "simpson_effective_genes",
        "top10_mass", "top25_mass", "top50_mass", "top100_mass",
        "n_genes_50pct", "n_genes_80pct", "n_genes_90pct",
        "n_genes_95pct", "n_genes_99pct", "mitochondrial_mass",
        "ribosomal_protein_mass",
    ]
    core._gex_atomic_tsv(out_dir / "gex_ambient_profile_metrics.tsv", metric_fields, metrics)
    core._gex_atomic_tsv(
        out_dir / "gex_ambient_top_genes.tsv",
        ["run_key", "library", "condition", "assignment_source", "profile",
         "cluster_source", "clusters", "rank", "gene", "ambient_mass", "cumulative_mass",
         "gene_class"], top_rows)
    core._gex_atomic_tsv(
        out_dir / "gex_ambient_profile_similarity.tsv",
        ["run_a", "run_b", "library_a", "library_b", "condition_a",
         "condition_b", "assignment_source_a", "assignment_source_b",
         "cosine_similarity", "spearman_correlation",
         "jensen_shannon_divergence", "l1_distance"], similarity)
    core._ambient_write_json(out_dir / "gex_ambient_summary_contract.json", spec)
    print(f"GEX_AMBIENT summarized {len(metrics)} profiles under {out_dir}")
