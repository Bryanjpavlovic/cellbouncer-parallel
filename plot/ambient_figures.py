#!/usr/bin/env python3
"""Ambient reports: ordinary CK, A–D comparisons and E/F validation.

Implementation module for orchestrate_tetraploid_swap.py. The public orchestrator
owns live run configuration and preserves the established command interface.
"""
import argparse
import fcntl
import shutil
from uuid import uuid4
import csv
import json
import math
import os
import sys
from pathlib import Path

# Bound once by the public entry point. Reading that live module avoids stale
# copies of paths changed by configure_runtime_roots() and run().
core = None


def bind_context(context):
    global core, _NUMERIC_OUTPUTS, _NUMERIC_RECEIPT, verify_published_sources
    from ambient_fit_receipt import _NUMERIC_OUTPUTS, _NUMERIC_RECEIPT, verify_published_sources
    core = context


def _ambient_validation_read_two_column(path):
    result = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            parts = raw.split()
            if len(parts) < 2 or parts[0].lower() in {"barcode", "cell"}:
                continue
            try:
                value = float(parts[1])
            except ValueError:
                continue
            if math.isfinite(value):
                result[parts[0]] = value
    return result


def ambient_validation_worker(spec_path, *, figure_only_dir=None):
    """Aggregate fixed-profile E/F assignment contrasts across libraries."""
    if figure_only_dir is None:
        with open(spec_path, "r", encoding="utf-8") as handle:
            spec = json.load(handle)
    else:
        spec = spec_path
    import numpy as np

    if figure_only_dir is None:
        output_root = Path(spec["output_root"])
        data_dir = output_root / "data"
        figure_dir = output_root / "figures"
        data_dir.mkdir(parents=True, exist_ok=True)
    else:
        figure_dir = Path(figure_only_dir)
    figure_dir.mkdir(parents=True, exist_ok=True)
    contrast_rows = []
    scatter_payload = []

    for library_spec in spec["libraries"]:
        library = int(library_spec["library"])
        with open(library_spec["scrutiny_cells"], "r", encoding="utf-8") as handle:
            scrutiny = {
                row["barcode"]: row["stratum"]
                for row in csv.DictReader(handle, delimiter="\t")}
        for condition, paths in library_spec["conditions"].items():
            left = core._ambient_validation_read_two_column(paths["E"])
            right = core._ambient_validation_read_two_column(paths["F"])
            common = sorted(set(left) & set(right))
            if not common:
                raise RuntimeError(
                    f"lib{library} {condition}: E/F have no paired cells")
            for stratum in (
                    "changed_target", "scrutinized_other", "background", "all"):
                cells = [
                    barcode for barcode in common
                    if stratum == "all" or
                    scrutiny.get(barcode, "background") == stratum]
                if not cells:
                    continue
                lv = np.asarray([left[cell] for cell in cells], dtype=float)
                rv = np.asarray([right[cell] for cell in cells], dtype=float)
                delta = rv - lv
                contrast_rows.append({
                    "library": f"lib{library}", "condition": condition,
                    "comparison": "fixed_profile_E_to_F", "stratum": stratum,
                    "n_paired": len(cells),
                    "median_demux_c": float(np.median(lv)),
                    "median_reconciled_c": float(np.median(rv)),
                    "median_delta_c": float(np.median(delta)),
                    "q25_delta_c": float(np.quantile(delta, 0.25)),
                    "q75_delta_c": float(np.quantile(delta, 0.75)),
                    "fraction_reconciled_lower": float(np.mean(delta < 0)),
                    "fraction_equal": float(np.mean(delta == 0)),
                })
                if stratum != "all" and not spec.get("defer_figures"):
                    scatter_payload.extend((
                        f"lib{library}", condition, stratum,
                        float(left[cell]), float(right[cell])) for cell in cells)

    def write_tsv(path, rows, fields=None):
        fields = list(fields or (list(rows[0]) if rows else ()))
        if not fields:
            raise RuntimeError(f"no TSV schema available for {path}")
        with open(path, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                    lineterminator="\n")
            writer.writeheader(); writer.writerows(rows)

    if figure_only_dir is None:
        write_tsv(
            data_dir / "fixed_profile_assignment_contrasts.tsv", contrast_rows,
            ("library", "condition", "comparison", "stratum", "n_paired",
             "median_demux_c", "median_reconciled_c", "median_delta_c",
             "q25_delta_c", "q75_delta_c", "fraction_reconciled_lower",
             "fraction_equal"))

        applicability_rows = list(spec.get("applicability", ()))
        if applicability_rows:
            write_tsv(
                data_dir / "library_applicability.tsv", applicability_rows,
                ("library", "applicable", "targets", "reason", "fixed_profile",
                 "plan_fingerprint"))

    if not spec.get("defer_figures"):
        _draw_fixed_validation(figure_dir, contrast_rows, scatter_payload)
    if figure_only_dir is not None:
        return

    summary = {
        "schema_version": 1,
        "plan_version": core.AMBIENT_VALIDATION_PLAN_VERSION,
        "applicable_libraries": sum(
            row.get("applicable") == "yes"
            for row in spec.get("applicability", ())),
        "not_applicable_libraries": sum(
            row.get("applicable") != "yes"
            for row in spec.get("applicability", ())),
        "contrast_rows": len(contrast_rows),
        "interpretation": (
            "E-to-F holds one production-roster empty-drop profile fixed. "
            "A lower F contamination fraction therefore supports the reconciled "
            "assignment without confounding from profile refitting. Changed target "
            "cells are the primary evidence; scrutinized-other and background cells "
            "are negative-control strata."),
    }
    core._ambient_write_json(
        output_root / "fixed_profile_validation_summary.json", summary)
    print(f"AMBIENT_VALIDATE wrote results under {output_root}")


def _draw_fixed_validation(figure_dir, contrast_rows, scatter_payload):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if scatter_payload:
        fig, ax = plt.subplots(figsize=(7, 6.5))
        palette = {"changed_target": "#CC6677", "scrutinized_other": "#4477AA", "background": "#BBBBBB"}
        for stratum in ("background", "scrutinized_other", "changed_target"):
            rows = [row for row in scatter_payload if row[2] == stratum]
            if not rows:
                continue
            ax.scatter([row[3] for row in rows], [row[4] for row in rows],
                       s=7 if stratum == "background" else 16,
                       alpha=0.20 if stratum == "background" else 0.60,
                       color=palette[stratum], label=stratum.replace("_", " "))
        limits = ax.get_xlim(); upper = max(limits[1], ax.get_ylim()[1])
        ax.plot([0, upper], [0, upper], color="#333333", linewidth=0.8,
                linestyle="--")
        ax.set_xlim(0, upper); ax.set_ylim(0, upper)
        ax.set_xlabel("E: demux assignments, frozen empty-drop profile (c)")
        ax.set_ylabel("F: reconciled assignments, same frozen profile (c)")
        ax.set_title("All applicable libraries: fixed-profile assignment contrast")
        ax.legend(frameon=False)
        fig.tight_layout()
        for suffix in ("pdf", "png"):
            fig.savefig(figure_dir / f"fixed_profile_assignment_scatter.{suffix}",
                        dpi=220, bbox_inches="tight")
        plt.close(fig)

        def kde_curve(values, grid):
            values = np.asarray(values, dtype=float)
            values = values[np.isfinite(values)]
            if values.size == 0:
                return np.zeros_like(grid)
            spread = (
                float(np.std(values, ddof=1)) if values.size > 1 else 0.0)
            bandwidth = max(
                0.005, 1.06 * spread * values.size ** (-0.2))
            density = np.zeros_like(grid)
            normalizer = bandwidth * math.sqrt(2.0 * math.pi) * values.size
            for start in range(0, values.size, 2000):
                chunk = values[start:start + 2000]
                scaled = (grid[:, None] - chunk[None, :]) / bandwidth
                density += np.exp(-0.5 * scaled * scaled).sum(axis=1)
            return density / normalizer

        library_conditions = sorted({
            (row[0], row[1]) for row in scatter_payload})
        for library_name, condition in library_conditions:
            strata = [
                stratum for stratum in (
                    "changed_target", "scrutinized_other", "background")
                if any(row[0] == library_name and row[1] == condition and
                       row[2] == stratum for row in scatter_payload)]
            if not strata:
                continue
            values_all = [
                value for row in scatter_payload
                if row[0] == library_name and row[1] == condition
                for value in (row[3], row[4])]
            upper = min(1.0, max(0.10, float(np.quantile(values_all, 0.995)) * 1.10))
            grid = np.linspace(0.0, upper, 320)
            fig, axes = plt.subplots(
                len(strata), 1, figsize=(8.5, 2.55 * len(strata) + 1.3),
                sharex=True, squeeze=False)
            for ax, stratum in zip(axes.ravel(), strata):
                rows = [
                    row for row in scatter_payload
                    if row[0] == library_name and row[1] == condition and
                    row[2] == stratum]
                left = [row[3] for row in rows]
                right = [row[4] for row in rows]
                ax.plot(grid, kde_curve(left, grid), color="#4477AA",
                        linewidth=1.8, label="E demux / fixed empty")
                ax.plot(grid, kde_curve(right, grid), color="#CC6677",
                        linewidth=1.8, label="F reconciled / same profile")
                ax.set_ylabel("Density")
                ax.set_title(
                    f"{stratum.replace('_', ' ')} (n={len(rows):,})",
                    fontsize=10, loc="left")
                ax.grid(alpha=0.18)
            axes[0, 0].legend(frameon=False, fontsize=8, ncol=2)
            axes[-1, 0].set_xlabel("Estimated contamination fraction (c)")
            fig.suptitle(
                f"{library_name}: assignment-only fixed-profile KDE\n{condition}",
                fontsize=12, y=0.995)
            fig.tight_layout(rect=(0, 0, 1, 0.95))
            safe_condition = core._ambient_condition_slug(condition)
            for suffix in ("pdf", "png"):
                fig.savefig(
                    figure_dir /
                    f"{library_name}_{safe_condition}_fixed_profile_kde_by_stratum.{suffix}",
                    dpi=220, bbox_inches="tight")
            plt.close(fig)

    for condition in sorted({row["condition"] for row in contrast_rows}):
        condition_rows = [
            row for row in contrast_rows
            if row["condition"] == condition and row["stratum"] != "all"]
        libraries = sorted(
            {row["library"] for row in condition_rows},
            key=lambda value: int(value.removeprefix("lib")))
        if not libraries:
            continue
        y = np.arange(len(libraries))
        fig, ax = plt.subplots(
            figsize=(9.5, max(5.0, 0.34 * len(libraries) + 2.0)))
        palette = {
            "changed_target": "#CC6677",
            "scrutinized_other": "#4477AA",
            "background": "#999999",
        }
        labels = {
            "changed_target": "changed target cells",
            "scrutinized_other": "scrutinized unchanged cells",
            "background": "background cells",
        }
        for stratum in (
                "background", "scrutinized_other", "changed_target"):
            x = []
            yy = []
            for index, library_name in enumerate(libraries):
                row = next((
                    item for item in condition_rows
                    if item["library"] == library_name and
                    item["stratum"] == stratum), None)
                if row is not None:
                    x.append(row["median_delta_c"])
                    yy.append(index)
            if x:
                ax.scatter(x, yy, s=38, color=palette[stratum],
                           label=labels[stratum], zorder=3)
        ax.axvline(0, color="#333333", linewidth=0.9, linestyle="--")
        ax.set_yticks(y)
        ax.set_yticklabels(libraries)
        ax.invert_yaxis()
        ax.set_xlabel("Median paired Δc (reconciled − demux)")
        ax.set_title(f"Fixed-profile assignment effect across libraries\n{condition}")
        ax.grid(axis="x", alpha=0.18)
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        safe_condition = core._ambient_condition_slug(condition)
        for suffix in ("pdf", "png"):
            fig.savefig(
                figure_dir /
                f"all_libraries_{safe_condition}_fixed_profile_delta.{suffix}",
                dpi=220, bbox_inches="tight")
        plt.close(fig)


def render_completed_comparisons(core, args, libraries, conditions, branches, staging_dir, *, stamps=None):
    """Redraw completed fixed-profile and donor-swap reports from their fitted products."""
    from copy import copy
    from controlled_ambient_evidence import CELL, RECEIPT
    from importlib.util import module_from_spec, spec_from_file_location

    def scope(rows):
        return {int(row["library"].removeprefix("lib")) for row in rows}

    def tsv(path):
        with path.open(newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    import matplotlib as mpl

    requested = set(map(int, libraries))

    def output_scope(directory, available):
        if available <= requested:
            return directory
        return directory / ("subset_" + "_".join(f"lib{n}" for n in sorted(available & requested)))

    cond_list = [{"abbrev": c} for c in conditions]
    staged = Path(staging_dir)
    published = []
    fixed = copy(args)
    fixed.contam_assignment_source = core.IDENTITY_AMBIENT_SELECTOR
    fixed.reconciliation_candidate_set = "applied"
    fixed_root = Path(core.get_ambient_plot_run_dir(fixed, cond_list)) / "fixed_profile_validation"
    if (fixed_root / "fixed_profile_validation_summary.json").is_file():
        rows = tsv(fixed_root / "data/library_applicability.tsv")
        entries = []
        for row in rows:
            n = int(row["library"].removeprefix("lib"))
            if n not in requested or row["applicable"] != "yes":
                continue
            base = Path(core.get_ambient_validation_root(n))
            plan = json.loads((base / "plan" / f"lib{n}.fixed_profile_validation_plan.json").read_bytes())
            if plan["plan_fingerprint"] != row["plan_fingerprint"]:
                raise ValueError(f"Fixed-profile validation inputs have changed for lib{n}: {fixed_root}")
            pairs = {c: {arm: core.get_ambient_validation_fixed_prefix(n, c, key) + ".contam_rate"
                         for arm, key in (("E", "demux_fixed_empty"), ("F", "reconciled_fixed_empty"))}
                     for c in conditions}
            entries.append(dict(library=n, scrutiny_cells=plan["scrutiny_cells"], conditions=pairs))
        if entries:
            out = staged / "fixed_profile_validation"
            print(f"Drawing fixed-profile validation for {len(entries)} applicable libraries", flush=True)
            with mpl.rc_context(rc=mpl.rcParamsDefault):
                ambient_validation_worker(dict(libraries=entries, applicability=rows), figure_only_dir=out)
            public_dir = output_scope(fixed_root / "figures", scope(rows))
            published.extend((image, public_dir / image.name)
                             for image in sorted(out.iterdir()) if image.suffix in {".png", ".pdf"})

    # An explicitly requested G/H/J/K analysis owns a combined table/figure
    # report. Run its existing publisher here once, after every fit has finished.
    report_job = getattr(args, "_ambient_swap_report", None)
    if report_job:
        import subprocess
        report = Path(report_job["output_root"])
        spec = json.loads(Path(report_job["spec"]).read_bytes())
        if (Path(spec["output_root"]) != report or not report.is_relative_to(Path(args.ambient_plot_root))
                or scope(spec["applicability"]) != requested):
            raise ValueError(f"Wrong swap report scheduled for this PLOTS job: {report}")
        print(f"Drawing the requested controlled swap report in {report}", flush=True)
        subprocess.run(["bash", report_job["script"]], check=True)
        summary = json.loads((report / "ambient_swap_figure_summary.json").read_bytes())
        files = tsv(report / "data/ambient_swap_figure_manifest.tsv")
        if summary["discovery_id"] != spec["discovery_id"] or len(files) != summary["figure_files"]:
            raise ValueError(f"Swap report manifest differs from the completed render: {report}")
        images = report / "figures"
        for row in files:
            image = Path(row["path"])
            relative = image.resolve(strict=True).relative_to(images.resolve(strict=True))
            if row["format"] not in {"png", "pdf"} or image.suffix != "." + row["format"]:
                raise ValueError(f"Unexpected swap plot manifest entry: {image}")
            copy_to = staged / "ambient_swap" / relative
            copy_to.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(image, copy_to)
            published.append((copy_to, image))
        return published

    # Prefer the exact G/H/J/K measurements used by this canonical release.
    pinned = {Path(p).name: Path(p) for p in (branches or {}).get("controlled", {})}
    if pinned:
        from identity_release_receipts import _verify_files
        source = pinned[CELL]
        marker = pinned[RECEIPT]
        _verify_files({str(p): branches["controlled"][str(p)] for p in (marker, source)},
                      marker, stamps)
        spec = json.loads(marker.read_bytes())["inputs"]["spec"]
        discovery_id = spec["discovery_id"]
        available = scope(spec["applicability"])
        if not available & requested or not any(set(item["conditions"]) & set(conditions)
                                                for item in spec["libraries"]):
            print("Skipping controlled ambient comparison for a different library or condition selection.", flush=True)
            return published
        run = Path(core.get_ambient_swap_test_output_root(args, cond_list, discovery_id))
    else:
        # Standalone AMBIENT_SWAP_TEST saved the matched contrast table directly.
        events = Path(core.get_identity_event_path(args))
        manifest = Path(core.get_identity_reconciliation_manifest_path(args))
        if not events.is_file() or not manifest.is_file():
            return published
        discovery_id = core.ambient_swap_discovery_id(dict(manifest=json.loads(manifest.read_bytes()),
                                                          event_record=core._identity_ambient_file_record(events)))
        run = Path(core.get_ambient_swap_test_output_root(args, cond_list, discovery_id))
        report = run / "identity_reconciliation_figures"
        if not (report / "ambient_swap_figure_summary.json").is_file():
            return published
        summary = json.loads((report / "ambient_swap_figure_summary.json").read_bytes())
        if summary["discovery_id"] != discovery_id:
            raise ValueError(f"Controlled comparison differs from current event generation: {report}")
        available = scope(tsv(report / "data/ambient_swap_library_applicability.tsv"))
        if not available & requested or not set(summary["conditions"]) & set(conditions):
            print("Skipping controlled ambient report for a different library or condition selection.", flush=True)
            return published
        source = report / "data" / CELL

    import pandas as pd
    loader = spec_from_file_location("cellbouncer_swap_figures", core.IDENTITY_RECONCILIATION_FIGURES)
    figures = module_from_spec(loader)
    print(f"Drawing controlled ambient comparisons from {source}", flush=True)
    frame = pd.read_csv(source, sep="\t", keep_default_na=False, dtype={"barcode": str})
    for col in ("fixed_original_c", "fixed_proposed_c", "joint_original_c", "joint_proposed_c",
                "fixed_delta_c", "joint_delta_c"):
        frame[col] = pd.to_numeric(frame[col], errors="coerce")
    frame = frame[frame["library_num"].isin(requested) & frame["condition"].isin(conditions)]
    dest = output_scope(run / "identity_reconciliation_figures/figures", available)
    out = staged / "ambient_swap"
    with mpl.rc_context(rc=mpl.rcParamsDefault):
        loader.loader.exec_module(figures)
        written, *_ = figures.draw_ambient_swap_records(frame, out, core.AMBIENT_CONDITION_SHORT_NAMES, 200)
    published.extend((Path(name), dest / Path(name).relative_to(out)) for name in written)
    return published


def _ambient_atomic_tsv(path, fieldnames, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    os.replace(tmp, path)


def _ambient_load_profile_details(path):
    """Return raw and normalized ambient-profile values without hiding scale.

    The plotting code historically normalized column two of ``.contam_prof``
    to one.  That remains the display convention, but the four-arm diagnostic
    report also retains the pre-normalization sum and optional concentration
    column so an apparent donor-fraction change cannot be mistaken for an
    increase in absolute ambient burden.
    """
    profile = {}
    concentrations = {}
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return {
            "raw": {}, "normalized": {}, "concentration": {},
            "raw_total": 0.0,
        }
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            try:
                value = float(parts[1])
            except ValueError:
                continue
            if math.isfinite(value) and value >= 0:
                profile[parts[0]] = value
                if len(parts) >= 3:
                    try:
                        concentration = float(parts[2])
                    except ValueError:
                        concentration = math.nan
                    if math.isfinite(concentration):
                        concentrations[parts[0]] = concentration
    total = sum(profile.values())
    normalized = (
        {key: value / total for key, value in profile.items()}
        if total > 0 else {}
    )
    return {
        "raw": profile,
        "normalized": normalized,
        "concentration": concentrations,
        "raw_total": total,
    }


def _ambient_load_two_column_profile(path):
    """Load the normalized second column used by legacy profile figures."""
    return core._ambient_load_profile_details(path)["normalized"]


def _ambient_species_code(identity):
    identity = str(identity)
    for rule in core.AMBIENT_SPECIES_RULES:
        prefix = rule['prefix']
        if identity.startswith(prefix) and (
                not rule.get('digits_only', False)
                or identity[len(prefix):].isdigit()):
            return rule['species']
    if identity in core.AMBIENT_SPECIES_LABELS:
        return identity
    return None


def _ambient_profile_to_species(profile):
    out = {}
    for identity, value in (profile or {}).items():
        species = core._ambient_species_code(identity)
        if species in core.AMBIENT_SPECIES_MIXTURES:
            for target, weight in core.AMBIENT_SPECIES_MIXTURES[species]:
                out[target] = out.get(target, 0.0) + weight * value
        elif species:
            out[species] = out.get(species, 0.0) + value
    total = sum(out.values())
    return {key: value / total for key, value in out.items()} if total > 0 else {}


def _ambient_load_assignments(prefix, demux_fallback):
    candidates = [
        f"{prefix}.decontam.assignments",
        f"{prefix}.assignments",
    ]
    if demux_fallback:
        candidates.append(str(demux_fallback))
    for candidate in candidates:
        path = Path(candidate)
        if not path.is_file() or path.stat().st_size == 0:
            continue
        assignments = {}
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    assignments[parts[0]] = parts[1]
        if assignments:
            return assignments, str(path)
    return {}, ""


def _ambient_load_assignment_file(path):
    """Load one exact assignment file without decontamination fallbacks."""
    path = Path(path)
    assignments = {}
    if not path.is_file() or path.stat().st_size == 0:
        return assignments
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                assignments[parts[0]] = parts[1]
    return assignments


def _ambient_load_assignment_scores(path):
    """Load barcode -> finite column-4 LLR from one exact assignment file."""
    path = Path(path)
    scores = {}
    malformed = 0
    if not path.is_file() or path.stat().st_size == 0:
        return scores, 0
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4 or not parts[0]:
                malformed += 1
                continue
            try:
                score = float(parts[3])
            except ValueError:
                malformed += 1
                continue
            if not math.isfinite(score):
                malformed += 1
                continue
            scores[parts[0]] = score
    return scores, malformed


def _ambient_assignment_profile(assignments, equal_identities):
    weights = {}
    identities = (
        sorted(set(assignments.values())) if equal_identities
        else list(assignments.values())
    )
    for identity in identities:
        parts = [part for part in str(identity).split("+") if part]
        if not parts:
            continue
        weight = 1.0 / len(parts)
        for part in parts:
            weights[part] = weights.get(part, 0.0) + weight
    total = sum(weights.values())
    return {key: value / total for key, value in weights.items()} if total > 0 else {}


def _ambient_profile_l1(left, right):
    if not left or not right:
        return math.nan
    keys = set(left) | set(right)
    return sum(abs(left.get(key, 0.0) - right.get(key, 0.0)) for key in keys)


def _ambient_expand_species_profile(species_profile, model_b):
    by_species = {}
    for identity, value in (model_b or {}).items():
        species = core._ambient_species_code(identity)
        if species in core.AMBIENT_SPECIES_MIXTURES:
            for target, weight in core.AMBIENT_SPECIES_MIXTURES[species]:
                by_species.setdefault(target, {})[identity] = (
                    by_species.setdefault(target, {}).get(identity, 0.0)
                    + weight * value
                )
        elif species:
            by_species.setdefault(species, {})[identity] = (
                by_species.setdefault(species, {}).get(identity, 0.0) + value
            )
    for species, values in by_species.items():
        total = sum(values.values())
        if total > 0:
            by_species[species] = {key: value / total for key, value in values.items()}
    expanded = {}
    for species, fraction in (species_profile or {}).items():
        targets = core.AMBIENT_SPECIES_MIXTURES.get(species, ((species, 1.0),))
        for target, split in targets:
            for identity, within_weight in by_species.get(target, {}).items():
                expanded[identity] = expanded.get(identity, 0.0) + fraction * split * within_weight
    total = sum(expanded.values())
    return {key: value / total for key, value in expanded.items()} if total > 0 else {}


def _ambient_resolve_prefix(spec, library, condition, assignment_source):
    candidates = core.ambient_condition_prefix_candidates(
        spec["mapping_root"],
        library,
        condition,
        assignment_source=assignment_source,
        library_prefix=spec.get("library_prefix", core.LIB_PREFIX),
        demux_subdir=spec.get("demux_subdir", core.DEMUX_SUBDIR),
        contamination_subdir=spec.get(
            "contamination_subdir", core.AMBIENT_CONTAMINATION_SUBDIR
        ),
        identity_ambient_candidate_set=spec.get(
            "identity_ambient_candidate_set",
            core.IDENTITY_AMBIENT_CANDIDATE_SET),
    )
    for prefix in candidates:
        rate_path = Path(f"{prefix}.contam_rate")
        if rate_path.is_file() and rate_path.stat().st_size > 0:
            return prefix
    return candidates[0]


def _ambient_read_gate_summary(prefix):
    audit_candidates = [
        Path(f"{prefix}.geometry_gate_audit.tsv"),
        Path(f"{prefix}.contam_diagnostics.tsv"),
    ]
    for path in audit_candidates:
        if not path.is_file() or path.stat().st_size == 0:
            continue
        with path.open("r", encoding="utf-8", errors="replace", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = set(reader.fieldnames or [])
            if "geometry_gate_triggered" not in fields:
                continue
            rows = list(reader)
        if not rows:
            continue
        triggered = 0
        movements = []
        triggered_movements = []
        for row in rows:
            trigger_text = str(row.get("geometry_gate_triggered", "")).strip().lower()
            is_triggered = trigger_text in {"1", "1.0", "true"}
            triggered += int(is_triggered)
            def finite(name):
                try:
                    value = float(row.get(name, "nan"))
                except (TypeError, ValueError):
                    return math.nan
                return value if math.isfinite(value) else math.nan
            base = finite("base_c_selected")
            selected = finite("selected_c")
            if not math.isfinite(selected):
                endpoint = str(row.get("selected_endpoint", "")).lower()
                if endpoint == "fallback" or is_triggered:
                    selected = finite("fallback_c_selected")
                else:
                    selected = base
            if math.isfinite(base) and math.isfinite(selected):
                movement = selected - base
                movements.append(movement)
                if is_triggered:
                    triggered_movements.append(movement)
        return {
            "n_rows": len(rows),
            "n_triggered": triggered,
            "fraction_triggered": triggered / len(rows),
            "mean_selected_minus_base_c": (
                sum(movements) / len(movements) if movements else math.nan
            ),
            "mean_selected_minus_base_c_triggered": (
                sum(triggered_movements) / len(triggered_movements)
                if triggered_movements else math.nan
            ),
            "audit_path": str(path),
        }
    return None


def _numeric_spec(spec):
    if isinstance(spec, dict):
        return spec
    return json.loads(Path(spec).read_text())


def numeric_current_generation(spec, **kwargs):
    from four_arm_evidence import numeric_current_generation as current
    return current(spec, **kwargs)


def numeric_outputs_current(spec, **kwargs):
    return numeric_current_generation(spec, **kwargs) is not None


def ambient_run_numeric_worker(spec_path, **kwargs):
    from four_arm_evidence import ambient_run_numeric_worker as run
    return run(spec_path, **kwargs)


def pin_numeric_generation(view_root, generation):
    from four_arm_evidence import pin_numeric_generation as pin
    return pin(view_root, generation)


def report_view(spec):
    spec = _numeric_spec(spec)
    scope = {k: spec.get(k) for k in ("libraries", "series", "conditions", "plot_formats",
                                       "reference_condition", "identity_ambient_candidate_set")}
    tag = core.ambient_fit_receipt.fingerprint(scope)
    return Path(spec["plot_root"]) / "reports" / tag / "current"


def _report_inputs(spec, scientific=None):
    if scientific is None:
        scientific = numeric_current_generation(spec)
    if scientific is None:
        raise ValueError("the four-arm report requires a verified numerical generation")
    status_dir = Path(spec["plot_root"]) / "contam_r" / "status"
    statuses = {}
    for item in spec["series"]:
        for lib in spec["libraries"]:
            path = status_dir / f"{core._ambient_condition_slug(item['key'])}.lib{lib}.tsv"
            statuses[str(path)] = core.ambient_fit_receipt.digest(path) if path.is_file() else None
            fit = spec["identity_arm_fit_specs"][str(lib)].get(item["key"])
            if fit:
                prefix = fit["outputs"][".contam_rate"].removesuffix(".contam_rate")
                for suffix in (".species_prof", ".geometry_gate_audit.tsv", ".contam_diagnostics.tsv"):
                    path = Path(prefix + suffix)
                    statuses[str(path)] = core.ambient_fit_receipt.digest(path) if path.is_file() and path.stat().st_size else None
    return dict(method="four_arm_report_v2", renderer=core.ambient_fit_receipt.digest(__file__), spec=core.ambient_fit_receipt.fingerprint(spec),
                inputs=core.ambient_fit_receipt.digest(scientific / _NUMERIC_RECEIPT), statuses=statuses)


def report_current(spec):
    try:
        spec = _numeric_spec(spec)
        if spec.get("comparison_mode") != core.IDENTITY_AMBIENT_SELECTOR:
            return None
        folder = report_view(spec).resolve(strict=True)
        receipt = json.loads((folder / "report_receipt.json").read_text())
        if receipt["inputs"] != _report_inputs(spec):
            return None
        files = [p for p in folder.rglob("*") if p.is_file() and p.name != "report_receipt.json"]
        digests = {str(p.relative_to(folder)): core.ambient_fit_receipt.digest(p) for p in files}
        if digests != receipt["outputs"] or not (folder / "data/plot_manifest.tsv").is_file():
            return None
        return folder
    except (OSError, ValueError, KeyError, TypeError):
        return None


def _publish_report(spec, folder):
    root = Path(spec["plot_root"])
    from evidence_files import replace_link
    view = report_view(spec)
    with (root / ".report-publish.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        # Legacy callers open individual figure/table names. Route them all
        # through one pointer, without touching job manifests or R products.
        for path in folder.rglob("*"):
            if path.is_file() and path.name != "report_receipt.json":
                rel = path.relative_to(folder)
                target = root / rel
                replace_link(root / "current_report" / rel, target)
        replace_link(folder, view)
        replace_link(folder, root / "current_report")


def ambient_run_python_plot_worker(spec_path, *, numeric_data_dir=None, pinned_generation=None):
    spec = _numeric_spec(spec_path)
    if numeric_data_dir is not None or spec.get("comparison_mode") != core.IDENTITY_AMBIENT_SELECTOR:
        return _build_ambient_outputs(spec_path, numeric_data_dir=numeric_data_dir)
    numeric = pinned_generation
    if numeric is None:
        ambient_run_numeric_worker(spec_path)
        cached = report_current(spec)
        if cached:
            _publish_report(spec, cached)
            return
        numeric = numeric_current_generation(spec)
    before = _report_inputs(spec, numeric)
    folder = report_view(spec).parent / ("generation-" + uuid4().hex)
    folder.mkdir(parents=True)
    try:
        _build_ambient_outputs(spec_path, report_root=folder, pinned_data=numeric)
        for name in _NUMERIC_OUTPUTS:
            shutil.copyfile(numeric / name, folder / "data" / name)
        if _report_inputs(spec, pinned_generation) != before:
            raise ValueError("fit, reconciliation or requested report inputs changed during rendering")
        hashes = {str(p.relative_to(folder)): core.ambient_fit_receipt.digest(p)
                  for p in folder.rglob("*") if p.is_file()}
        (folder / "report_receipt.json").write_text(json.dumps(
            dict(inputs=before, outputs=hashes), sort_keys=True, indent=2))
    except BaseException:
        shutil.rmtree(folder)
        raise
    _publish_report(spec, folder)


def _build_ambient_outputs(spec_path, *, numeric_data_dir=None, report_root=None, pinned_data=None):
    """Render optional reports, using the verified four-arm numerical tables."""
    if numeric_data_dir is not None:
        from four_arm_evidence import reduce_capture
        Path(numeric_data_dir).mkdir(parents=True, exist_ok=True)
        return reduce_capture(_numeric_spec(spec_path), numeric_data_dir)
    import numpy as np
    # Heavy dependencies remain worker-only by design.
    # Matplotlib otherwise tries to write below $HOME on some compute nodes.
    if not os.environ.get("MPLCONFIGDIR"):
        matplotlib_config = Path(
            os.environ.get("SLURM_TMPDIR", "/tmp")
        ) / f"matplotlib-{os.getpid()}"
        matplotlib_config.mkdir(parents=True, exist_ok=True)
        os.environ["MPLCONFIGDIR"] = str(matplotlib_config)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from scipy.stats import gaussian_kde

    spec_path = os.path.abspath(spec_path)
    with open(spec_path, "r", encoding="utf-8") as handle:
        spec = json.load(handle)
    libraries = core._ambient_unique(int(x) for x in spec["libraries"])
    series = spec.get("series") or [
        {
            "key": str(condition),
            "label": str(condition),
            "condition": str(condition),
            "assignment_source": "demux",
        }
        for condition in spec["conditions"]
    ]
    conditions = core._ambient_unique(str(item["key"]) for item in series)
    series_by_key = {str(item["key"]): item for item in series}
    four_arm_mode = (
        spec.get("comparison_mode") == core.IDENTITY_AMBIENT_SELECTOR)
    identity_ambient_candidate_set = core._identity_ambient_candidate_set(
        spec.get("identity_ambient_candidate_set"))
    if not libraries or not conditions:
        raise ValueError("ambient plot worker spec has no libraries or conditions")
    max_plotted_series = 32 if four_arm_mode else 16
    if len(libraries) > 40 or len(conditions) > max_plotted_series:
        raise ValueError(
            "ambient plot worker supports at most 40 libraries and "
            f"{max_plotted_series} plotted series in this comparison mode"
        )
    slugs = [core._ambient_condition_slug(condition) for condition in conditions]
    if len(slugs) != len(set(slugs)):
        raise ValueError("ambient plot worker condition slugs are not unique")

    plot_root = report_root or Path(spec.get("plot_root") or (
        Path(spec["aggregate_root"]) / core.AMBIENT_PLOT_DIRNAME
    ))
    data_dir = plot_root / "data"
    overview_dir = plot_root / "overview"
    kde_dir = plot_root / "kde"
    per_condition_dir = kde_dir / "by_condition"
    profile_dir = plot_root / "profiles"
    for directory in (data_dir, overview_dir, kde_dir, per_condition_dir, profile_dir):
        directory.mkdir(parents=True, exist_ok=True)

    requested_formats = {
        str(x).lower() for x in spec.get("plot_formats", ["pdf", "png"])
    }
    formats = [x for x in ("pdf", "png") if x in requested_formats]
    if not formats:
        formats = ["pdf"]
    generated = []
    plot_decisions = []

    plt.rcParams.update({
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "bold",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })

    def save_figure(fig, stem, dpi=160):
        stem = Path(stem)
        stem.parent.mkdir(parents=True, exist_ok=True)
        for suffix in formats:
            target = stem.with_suffix(f".{suffix}")
            tmp = target.with_name(f".{target.stem}.tmp.{os.getpid()}.{suffix}")
            kwargs = {"bbox_inches": "tight"}
            if suffix == "png":
                kwargs["dpi"] = dpi
            fig.savefig(tmp, format=suffix, **kwargs)
            if not tmp.is_file() or tmp.stat().st_size == 0:
                raise RuntimeError(f"empty plot output: {tmp}")
            os.replace(tmp, target)
            generated.append(str(target))
        plt.close(fig)
        plot_decisions.append({
            "figure": str(stem),
            "status": "GENERATED",
            "reason": "",
        })

    def skip_figure(stem, reason):
        """Record a deliberate omission and remove stale generated copies."""
        stem = Path(stem)
        for suffix in ("pdf", "png"):
            target = stem.with_suffix(f".{suffix}")
            if target.is_file() or target.is_symlink():
                target.unlink()
        plot_decisions.append({
            "figure": str(stem),
            "status": "SKIPPED",
            "reason": str(reason),
        })

    short_map = {
        "IND_CK_RF_SX0_RFREE_PFIT": "IR0",
        "IND_CK_RF_SX0_GATED_RFREE_PFIT": "SX0 gated",
        "IND_CK_RF_SX025_RFREE_PFIT": "IR25",
        "IND_CK_RF_SX025_GATED_RFREE_PFIT": "IRG25",
        "IND_CK_RF_SX050_RFREE_PFIT": "IR50",
        "IND_CK_RF_SX075_RFREE_PFIT": "IR75",
        "IND_CK_RF_SX1_RFREE_PFIT": "IR100",
    }
    biological_conditions = core._ambient_unique(
        str(item["condition"]) for item in series
    )
    assignment_sources = core._ambient_unique(
        str(item["assignment_source"]) for item in series
    )
    source_labels = {
        "demux": "Original demux identities",
        "reconciled": "Identity-reconciled identities",
    }
    source_short_labels = {
        "demux": "demux",
        "reconciled": "reconciled",
    }
    biological_labels = {
        condition: short_map.get(condition, condition[:24])
        for condition in biological_conditions
    }
    condition_labels = {}
    for condition in conditions:
        item = series_by_key[condition]
        base = biological_labels[item["condition"]]
        if four_arm_mode:
            label = core.IDENTITY_AMBIENT_ARMS[
                item["assignment_source"]]["short_label"]
            if len(biological_conditions) > 1:
                label = f"{base} — {label}"
        elif len(biological_conditions) == 1 and len(assignment_sources) > 1:
            label = source_labels.get(
                item["assignment_source"], item["assignment_source"])
        elif len(assignment_sources) > 1:
            source = source_short_labels.get(
                item["assignment_source"], item["assignment_source"])
            label = f"{base} — {source}"
        else:
            label = base
        condition_labels[condition] = label

    stable_colors = [
        "#4477AA", "#EE6677", "#228833", "#CCBB44",
        "#66CCEE", "#AA3377", "#BBBBBB", "#000000",
    ]
    biological_colors = {
        condition: stable_colors[index % len(stable_colors)]
        for index, condition in enumerate(biological_conditions)
    }
    source_colors = {
        "demux": "#4477AA",
        "reconciled": "#EE7733",
    }
    condition_colors = {}
    condition_linestyles = {}
    for condition in conditions:
        item = series_by_key[condition]
        if four_arm_mode:
            condition_colors[condition] = source_colors.get(
                item["assignment_basis"], "#666666")
        elif len(biological_conditions) == 1 and len(assignment_sources) > 1:
            condition_colors[condition] = source_colors.get(
                item["assignment_source"], "#666666")
        else:
            condition_colors[condition] = biological_colors[item["condition"]]
        if four_arm_mode:
            condition_linestyles[condition] = {
                "original": "-", "augmented": "--", "replacement": ":",
            }.get(item["roster_basis"], "-")
        else:
            condition_linestyles[condition] = (
                "--" if item["assignment_source"] == "reconciled" else "-"
            )

    rates = {}
    ses = {}
    assignments = {}
    input_assignments = {}
    final_assignments = {}
    individual_profiles = {}
    profile_details = {}
    species_profiles = {}
    prefixes = {}
    arm_contracts = {}
    scrutiny_by_library = {}
    input_rows = []
    metrics_rows = []
    gate_rows = []

    def read_tsv_records(path):
        path = Path(path)
        if not path.is_file() or path.stat().st_size == 0:
            return [], []
        with path.open(
                "r", encoding="utf-8", errors="replace", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            return list(reader), list(reader.fieldnames or [])

    def read_identity_roster(path):
        path = Path(path)
        if not path.is_file() or path.stat().st_size == 0:
            return []
        values = []
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            for raw in handle:
                value = raw.strip()
                if value and not value.startswith("#"):
                    values.append(value)
        return values

    identity_arm_applicability = spec.get("identity_arm_applicability", {})
    for library in libraries:
        demux_dir = (
            Path(spec["mapping_root"])
            / f"{spec.get('library_prefix', core.LIB_PREFIX)}{library}"
            / spec.get("demux_subdir", core.DEMUX_SUBDIR)
        )
        demux_assignment = demux_dir / f"lib{library}_demuxed.assignments"
        for condition in conditions:
            item = series_by_key[condition]
            if (four_arm_mode and
                    item["assignment_source"] == "reconciled_replacement" and
                    not identity_arm_applicability[str(library)][
                        "replacement_arm_eligible"]):
                input_rows.append({
                    "library": library,
                    "condition": condition,
                    "status": "NOT_APPLICABLE",
                    "reason": identity_arm_applicability[str(library)].get(
                        "replacement_arm_skip_reason") or
                        "replacement_arm_not_eligible_in_current_plan",
                    "prefix": "",
                    "n_cells": 0,
                    "assignment_path": "",
                    "profile_kind": "none",
                })
                continue
            prefix = core._ambient_resolve_prefix(
                spec, library, item["condition"],
                item["assignment_source"])
            prefixes[(condition, library)] = prefix
            rate_path = Path(f"{prefix}.contam_rate")
            if not rate_path.is_file() or rate_path.stat().st_size == 0:
                input_rows.append({
                    "library": library,
                    "condition": condition,
                    "status": "MISSING",
                    "reason": "missing_contam_rate",
                    "prefix": prefix,
                    "n_cells": 0,
                    "assignment_path": "",
                    "profile_kind": "none",
                })
                continue
            barcode_values = {}
            barcode_ses = {}
            with rate_path.open("r", encoding="utf-8", errors="replace") as handle:
                for line in handle:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 2 or not parts[0]:
                        continue
                    barcode = parts[0]
                    try:
                        value = float(parts[1])
                    except ValueError:
                        continue
                    if not math.isfinite(value):
                        continue
                    barcode_values[barcode] = value
                    try:
                        se_value = float(parts[2]) if len(parts) >= 3 else math.nan
                    except ValueError:
                        se_value = math.nan
                    barcode_ses[barcode] = (
                        se_value if math.isfinite(se_value) else math.nan)
            if not barcode_values and not four_arm_mode:
                input_rows.append({
                    "library": library,
                    "condition": condition,
                    "status": "MISSING",
                    "reason": "no_finite_rates",
                    "prefix": prefix,
                    "n_cells": 0,
                    "assignment_path": "",
                    "profile_kind": "none",
                })
                continue
            rates[(condition, library)] = barcode_values
            ses[(condition, library)] = barcode_ses
            if four_arm_mode:
                input_map = {bc: row[0] for bc,row in core.ambient_fit_receipt._table(f"{prefix}.assignments", 4).items()}
                final_map = {bc: row[0] for bc,row in core.ambient_fit_receipt._table(f"{prefix}.decontam.assignments", 4).items()}
                assignment_map = input_map
                assignment_path = f"{prefix}.assignments" if input_map else ""
                input_assignments[(condition, library)] = input_map
                final_assignments[(condition, library)] = final_map
            else:
                assignment_map, assignment_path = core._ambient_load_assignments(
                    prefix, demux_fallback=demux_assignment
                )
            assignments[(condition, library)] = assignment_map

            details = core._ambient_load_profile_details(f"{prefix}.contam_prof")
            profile_details[(condition, library)] = details
            contam_profile = details["normalized"]
            native_species_profile = core._ambient_load_two_column_profile(f"{prefix}.species_prof")
            species_keys = {"H", "C", "B", "O", "Hy"}
            profile_kind = "none"
            if contam_profile:
                if set(contam_profile).issubset(species_keys | {"other_species"}):
                    species_profiles[(condition, library)] = {
                        key: value for key, value in contam_profile.items()
                        if key in species_keys
                    }
                    profile_kind = "species_in_contam_prof"
                else:
                    individual_profiles[(condition, library)] = contam_profile
                    profile_kind = "individual"
            if native_species_profile:
                species_profiles[(condition, library)] = native_species_profile
                profile_kind = (
                    "individual_and_species" if profile_kind == "individual" else "species"
                )

            if four_arm_mode:
                # The pinned numerical generation verified these annotations and
                # barcode bindings before rendering.
                contract = spec["identity_arm_fit_specs"][str(library)][condition]["annotation"]
                arm_contracts[(condition, library)] = contract
                if library not in scrutiny_by_library:
                    records, _ = read_tsv_records(contract["scrutiny_cells"])
                    scrutiny_by_library[library] = {row["barcode"]: row for row in records}
                if not barcode_values:
                    input_rows.append(dict(library=library, condition=condition, status="UNAVAILABLE",
                                           reason="all_cell_fits_unavailable", prefix=prefix, n_cells=0,
                                           assignment_path=assignment_path, profile_kind=profile_kind))
                    continue

            values = np.asarray(list(barcode_values.values()), dtype=float)
            se_values = np.asarray(list(barcode_ses.values()), dtype=float)
            q25, q75 = np.percentile(values, [25, 75])
            finite_se = np.isfinite(se_values)
            positive_se = finite_se & (se_values > 0)
            metrics_rows.append({
                "condition": condition,
                "library": library,
                "n_cells": len(values),
                "mean": float(np.mean(values)),
                "median": float(np.median(values)),
                "q25": float(q25),
                "q75": float(q75),
                "iqr": float(q75 - q25),
                "frac_boundary": float(np.mean((values < 0.02) | (values > 0.90))),
                "frac_plausible": float(np.mean((values >= 0.05) & (values <= 0.50))),
                "frac_se_finite": float(np.mean(finite_se)),
                "frac_se_nonzero": (
                    float(np.mean(se_values[finite_se] > 0)) if np.any(finite_se) else math.nan
                ),
                "frac_se_zero": (
                    float(np.mean(se_values[finite_se] == 0)) if np.any(finite_se) else math.nan
                ),
                "median_se_nonzero": (
                    float(np.median(se_values[positive_se])) if np.any(positive_se) else math.nan
                ),
                "mean_se_nonzero": (
                    float(np.mean(se_values[positive_se])) if np.any(positive_se) else math.nan
                ),
            })
            input_rows.append({
                "library": library,
                "condition": condition,
                "status": "READY",
                "reason": "",
                "prefix": prefix,
                "n_cells": len(values),
                "assignment_path": assignment_path,
                "profile_kind": profile_kind,
            })
            gate = core._ambient_read_gate_summary(prefix)
            if gate:
                gate_rows.append({"condition": condition, "library": library, **gate})

    if not rates:
        core._ambient_atomic_tsv(
            data_dir / "input_status.tsv",
            ["library", "condition", "status", "reason", "prefix", "n_cells", "assignment_path", "profile_kind"],
            input_rows,
        )
        raise RuntimeError("AMBIENT_PLOTS found no finite contamination-rate data")

    metric_fields = [
        "condition", "library", "n_cells", "mean", "median", "q25", "q75", "iqr",
        "frac_boundary", "frac_plausible", "frac_se_finite",
        "frac_se_nonzero", "frac_se_zero", "median_se_nonzero",
        "mean_se_nonzero",
    ]
    core._ambient_atomic_tsv(data_dir / "ambient_rate_metrics.tsv", metric_fields, metrics_rows)
    core._ambient_atomic_tsv(
        data_dir / "input_status.tsv",
        ["library", "condition", "status", "reason", "prefix", "n_cells", "assignment_path", "profile_kind"],
        input_rows,
    )

    four_arm_common = {}
    reconciliation_rate_rows = []
    receiver_identity_rows = []
    profile_component_rows = []
    switch_summary_rows = []
    contract_rows = []

    def finite_number(value):
        try:
            result = float(value)
        except (TypeError, ValueError):
            return math.nan
        return result if math.isfinite(result) else math.nan

    def describe_values(values):
        array = np.asarray(list(values), dtype=float)
        array = array[np.isfinite(array)]
        if not len(array):
            return {
                "n_cells": 0, "mean": math.nan, "median": math.nan,
                "q25": math.nan, "q75": math.nan, "iqr": math.nan,
            }
        q25, q75 = np.percentile(array, [25, 75])
        return {
            "n_cells": int(len(array)),
            "mean": float(np.mean(array)),
            "median": float(np.median(array)),
            "q25": float(q25),
            "q75": float(q75),
            "iqr": float(q75 - q25),
        }

    if four_arm_mode:
        arm_series = {
            (str(item["condition"]), str(item["assignment_source"])):
                str(item["key"])
            for item in series
        }
        if pinned_data is None:
            raise ValueError("A four-arm report requires a published numerical generation")
        contrast_rows, _ = read_tsv_records(pinned_data / "reconciliation_planned_contrasts.tsv")
        donor_burden_rows, _ = read_tsv_records(pinned_data / "reconciliation_exact_donor_burden.tsv")
        contrast_rows = [r for r in contrast_rows if int(r["library"]) in libraries]
        donor_burden_rows = [r for r in donor_burden_rows if int(r["library"]) in libraries]
        for biological_condition in biological_conditions:
            for library in libraries:
                available = [item for item in series if item["condition"] == biological_condition
                             and (item["key"], library) in rates]
                common = set.intersection(*(set(rates[(item["key"], library)]) for item in available))
                four_arm_common[(biological_condition, library)] = common
                scrutiny = scrutiny_by_library[library]
                groups = {"full_library": sorted(common)}
                for stratum in ("changed_target", "scrutinized_other", "background"):
                    groups[stratum] = [bc for bc in groups["full_library"] if scrutiny[bc]["stratum"] == stratum]
                for item in available:
                    key = (item["key"], library)
                    meta = dict(library=library, condition=biological_condition,
                                series_key=item["key"], arm=item["arm"], arm_key=item["arm_key"],
                                assignment_basis=item["assignment_basis"], roster_basis=item["roster_basis"])
                    profile = profile_details[key]
                    contract = arm_contracts[key]
                    fields = ("candidate_set", "plan_fingerprint", "assignment_path", "receiver_lines",
                              "ambient_candidates", "scrutiny_cells", "context_path", "assignment_update_mode",
                              "assignment_score_basis")
                    contract_rows.append(dict(meta, **{f: contract[f] for f in fields},
                                         n_expected_sources=len(read_identity_roster(contract["ambient_candidates"])),
                                         n_observed_sources=len(profile["raw"]), missing_sources="NA",
                                         unexpected_sources="NA", profile_raw_total=profile["raw_total"]))
                    for label, value in sorted(profile["raw"].items()):
                        profile_component_rows.append(dict(meta, source_label=label, raw_profile_value=value,
                            normalized_profile_fraction=profile["normalized"][label],
                            profile_concentration=profile["concentration"].get(label, math.nan),
                            raw_profile_total=profile["raw_total"]))
                    input_map, final_map = input_assignments[key], final_assignments[key]
                    switch_summary_rows.append(dict(
                        **{k: v for k,v in meta.items() if k != "roster_basis"}, n_input=len(input_map),
                        n_final=len(final_map), n_union=len(set(input_map) | set(final_map)),
                        n_input_vs_planned_mismatch=0, n_missing_planned_identity=0,
                        n_final_vs_input_switch=0, frozen_assignment_invariant="PASS"))
                    for name, cells in groups.items():
                        reconciliation_rate_rows.append(dict(meta, population=name,
                            population_kind="full_library" if name=="full_library" else "scrutiny_stratum",
                            **describe_values(rates[key][bc] for bc in cells)))
                    receivers = {}
                    for bc in sorted(common):
                        receivers.setdefault(input_map[bc], []).append(rates[key][bc])
                    for identity, values in sorted(receivers.items()):
                        receiver_identity_rows.append(dict(meta, receiver_identity=identity, **describe_values(values)))

        def iter_assignment_switch_audit():
            """Regenerate cell rows lazily to keep 40-library memory bounded."""
            for biological_condition in biological_conditions:
                for library in libraries:
                    scrutiny = scrutiny_by_library.get(library, {})
                    for arm_key in core.IDENTITY_AMBIENT_ARM_ORDER:
                        key = arm_series.get((biological_condition, arm_key))
                        input_map = input_assignments.get((key, library), {})
                        final_map = final_assignments.get((key, library), {})
                        if not input_map and not final_map:
                            continue
                        item = series_by_key[key]
                        for barcode in sorted(set(input_map) | set(final_map)):
                            input_identity = input_map.get(barcode, "")
                            final_identity = final_map.get(barcode, "")
                            scrutiny_row = scrutiny.get(barcode, {})
                            planned_identity = str(scrutiny_row.get(
                                "demux_identity"
                                if item["assignment_basis"] == "demux"
                                else "reconciled_identity", "")).strip()
                            if planned_identity == "NA":
                                planned_identity = ""
                            planned_mismatch = bool(
                                input_identity and planned_identity and
                                core._canonical_identity(input_identity) !=
                                core._canonical_identity(planned_identity))
                            final_changed = bool(
                                input_identity and final_identity and
                                core._canonical_identity(input_identity) !=
                                core._canonical_identity(final_identity))
                            yield {
                                "library": library,
                                "condition": biological_condition,
                                "series_key": key,
                                "arm": item["arm"],
                                "arm_key": arm_key,
                                "barcode": barcode,
                                "stratum": scrutiny_row.get(
                                    "stratum", "unmapped"),
                                "planned_identity": planned_identity or "NA",
                                "input_identity": input_identity or "NA",
                                "final_identity": final_identity or "NA",
                                "input_vs_planned_changed": int(
                                    planned_mismatch),
                                "final_vs_input_changed": int(final_changed),
                                "input_missing": int(not input_identity),
                                "final_missing": int(not final_identity),
                            }

        core._ambient_atomic_tsv(
            data_dir / "reconciliation_arm_contracts.tsv",
            ["library", "condition", "series_key", "arm", "arm_key",
             "assignment_basis", "roster_basis", "candidate_set",
             "plan_fingerprint", "assignment_path",
             "receiver_lines", "ambient_candidates", "scrutiny_cells",
             "context_path", "assignment_update_mode",
             "assignment_score_basis", "n_expected_sources",
             "n_observed_sources", "missing_sources", "unexpected_sources",
             "profile_raw_total"],
            contract_rows,
        )
        core._ambient_atomic_tsv(
            data_dir / "reconciliation_rate_metrics.tsv",
            ["library", "condition", "series_key", "arm", "arm_key",
             "assignment_basis", "roster_basis", "population_kind",
             "population", "n_cells", "mean", "median", "q25", "q75",
             "iqr"],
            reconciliation_rate_rows,
        )
        core._ambient_atomic_tsv(
            data_dir / "reconciliation_receiver_identity_metrics.tsv",
            ["library", "condition", "series_key", "arm", "arm_key",
             "assignment_basis", "roster_basis", "receiver_identity",
             "n_cells", "mean", "median", "q25", "q75", "iqr"],
            receiver_identity_rows,
        )
        core._ambient_atomic_tsv(
            data_dir / "reconciliation_normalized_profiles.tsv",
            ["library", "condition", "series_key", "arm", "arm_key",
             "assignment_basis", "roster_basis", "source_label",
             "raw_profile_value", "normalized_profile_fraction",
             "profile_concentration", "raw_profile_total"],
            profile_component_rows,
        )
        core._ambient_atomic_tsv(
            data_dir / "reconciliation_assignment_switch_audit.tsv",
            ["library", "condition", "series_key", "arm", "arm_key",
             "barcode", "stratum", "planned_identity", "input_identity",
             "final_identity", "input_vs_planned_changed",
             "final_vs_input_changed", "input_missing", "final_missing"],
            iter_assignment_switch_audit(),
        )
        core._ambient_atomic_tsv(
            data_dir / "reconciliation_assignment_switch_summary.tsv",
            ["library", "condition", "series_key", "arm", "arm_key",
             "assignment_basis", "n_input", "n_final", "n_union",
             "n_input_vs_planned_mismatch", "n_missing_planned_identity",
             "n_final_vs_input_switch", "frozen_assignment_invariant"],
            switch_summary_rows,
        )
    # Paired descriptive deltas are produced only when the caller selected
    # multiple conditions.  No baseline is added implicitly.
    if len(conditions) > 1 and not four_arm_mode:
        reference = spec.get("reference_condition")
        if not reference:
            reference = (
                core.AMBIENT_PLOT_DEFAULT_CONDITION
                if core.AMBIENT_PLOT_DEFAULT_CONDITION in conditions else conditions[0]
            )
        comparators = [condition for condition in conditions if condition != reference]
        paired_rows = []
        scatter_data = {condition: [[], []] for condition in comparators}
        for condition in comparators:
            for library in libraries:
                reference_values = rates.get((reference, library), {})
                condition_values = rates.get((condition, library), {})
                common = sorted(set(reference_values) & set(condition_values))
                if not common:
                    continue
                x_values = np.asarray([reference_values[key] for key in common], dtype=float)
                y_values = np.asarray([condition_values[key] for key in common], dtype=float)
                delta = y_values - x_values
                correlation = (
                    float(np.corrcoef(x_values, y_values)[0, 1])
                    if len(common) > 1 and np.std(x_values) > 0 and np.std(y_values) > 0
                    else math.nan
                )
                paired_rows.append({
                    "reference_condition": reference,
                    "condition": condition,
                    "library": library,
                    "n_common": len(common),
                    "mean_delta": float(np.mean(delta)),
                    "median_delta": float(np.median(delta)),
                    "q25_delta": float(np.percentile(delta, 25)),
                    "q75_delta": float(np.percentile(delta, 75)),
                    "pearson_r": correlation,
                })
                # Bound figure size without changing the full-table statistics.
                stride = max(1, int(math.ceil(len(common) / 2500)))
                scatter_data[condition][0].extend(x_values[::stride].tolist())
                scatter_data[condition][1].extend(y_values[::stride].tolist())

        core._ambient_atomic_tsv(
            data_dir / "paired_reference_deltas.tsv",
            ["reference_condition", "condition", "library", "n_common",
             "mean_delta", "median_delta", "q25_delta", "q75_delta", "pearson_r"],
            paired_rows,
        )
        if paired_rows:
            paired_lookup = {
                (row["condition"], int(row["library"])): float(row["median_delta"])
                for row in paired_rows
            }
            if len(comparators) == 1:
                comparator = comparators[0]
                rows = [
                    row for row in paired_rows
                    if row["condition"] == comparator
                ]
                rows.sort(key=lambda row: int(row["library"]))
                x = np.arange(len(rows))
                values = np.asarray(
                    [float(row["median_delta"]) for row in rows], dtype=float)
                limit = max(
                    0.05,
                    1.25 * float(np.max(np.abs(values))) if values.size else 0.05,
                )
                colors = [
                    "#CC6677" if value > 0 else
                    "#4477AA" if value < 0 else "#777777"
                    for value in values
                ]
                fig, ax = plt.subplots(
                    figsize=(max(8.5, 0.34 * len(rows) + 3.5), 5.3))
                ax.vlines(x, 0, values, color=colors, linewidth=2.0, alpha=0.8)
                ax.scatter(x, values, color=colors, s=38, zorder=3)
                ax.axhline(0, color="#333333", linewidth=0.9)
                annotation_offset = 0.035 * limit
                for position, value in zip(x, values):
                    ax.text(
                        position,
                        value + (annotation_offset if value >= 0 else -annotation_offset),
                        f"{value:+.3f}",
                        ha="center",
                        va="bottom" if value >= 0 else "top",
                        fontsize=7,
                    )
                ax.set_ylim(-limit, limit)
                ax.set_xticks(x)
                ax.set_xticklabels(
                    [f"lib{int(row['library'])}" for row in rows],
                    rotation=90 if len(rows) > 12 else 0,
                    fontsize=7,
                )
                ax.set_xlabel("Library")
                ax.set_ylabel("Median contamination-rate change")
                reference_item = series_by_key[reference]
                comparator_item = series_by_key[comparator]
                source_comparison = (
                    reference_item["condition"] == comparator_item["condition"]
                    and reference_item["assignment_source"]
                    != comparator_item["assignment_source"]
                )
                if source_comparison:
                    title = "Median contamination-rate change after identity reconciliation"
                else:
                    title = "Paired median contamination-rate change by library"
                fig.suptitle(title, fontsize=13, fontweight="bold", y=0.97)
                fig.text(
                    0.5, 0.915,
                    f"{condition_labels[comparator]} minus {condition_labels[reference]}",
                    ha="center", fontsize=9,
                )
                ax.grid(axis="y", alpha=0.2)
                fig.subplots_adjust(left=0.11, right=0.98, bottom=0.18, top=0.83)
                save_figure(fig, overview_dir / "paired_reference_median_deltas")
            else:
                matrix = np.full((len(comparators), len(libraries)), np.nan)
                for row_index, condition in enumerate(comparators):
                    for column_index, library in enumerate(libraries):
                        matrix[row_index, column_index] = paired_lookup.get(
                            (condition, library), np.nan)
                finite = np.abs(matrix[np.isfinite(matrix)])
                limit = (
                    max(0.05, float(np.percentile(finite, 95)))
                    if finite.size else 0.1
                )
                cmap = matplotlib.colormaps.get_cmap("RdBu_r").copy()
                cmap.set_bad("#E0E0E0")
                masked = np.ma.masked_invalid(matrix)
                fig, ax = plt.subplots(
                    figsize=(max(10, 0.34 * len(libraries) + 4),
                             max(4.5, 0.58 * len(comparators) + 2.5)))
                image = ax.imshow(
                    masked, aspect="auto", cmap=cmap,
                    vmin=-limit, vmax=limit, interpolation="nearest")
                if matrix.size <= 100:
                    for row_index in range(matrix.shape[0]):
                        for column_index in range(matrix.shape[1]):
                            value = matrix[row_index, column_index]
                            if np.isfinite(value):
                                red, green, blue, _ = image.cmap(image.norm(value))
                                luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
                                ax.text(
                                    column_index, row_index, f"{value:+.3f}",
                                    ha="center", va="center", fontsize=7,
                                    color="black" if luminance > 0.55 else "white",
                                )
                ax.set_xticks(range(len(libraries)))
                ax.set_xticklabels(
                    [f"lib{x}" for x in libraries],
                    rotation=90 if len(libraries) > 12 else 0,
                    fontsize=6,
                )
                ax.set_yticks(range(len(comparators)))
                ax.set_yticklabels(
                    [condition_labels[x] for x in comparators], fontsize=7)
                ax.set_xlabel("Library")
                ax.set_title(
                    "Paired median contamination-rate change by library\n"
                    f"Each row minus {condition_labels[reference]}")
                fig.colorbar(
                    image, ax=ax, label="Median contamination-rate change")
                fig.subplots_adjust(left=0.17, right=0.94, bottom=0.18, top=0.86)
                save_figure(fig, overview_dir / "paired_reference_median_deltas")

            ncols = min(3, len(comparators))
            nrows = int(math.ceil(len(comparators) / ncols))
            fig, axes = plt.subplots(nrows, ncols,
                                     figsize=(5.2 * ncols, 4.8 * nrows),
                                     squeeze=False)
            for panel, condition in enumerate(comparators):
                ax = axes.ravel()[panel]
                x_values = np.asarray(scatter_data[condition][0], dtype=float)
                y_values = np.asarray(scatter_data[condition][1], dtype=float)
                ax.scatter(x_values, y_values, s=2, alpha=0.12,
                           color=condition_colors[condition], rasterized=True)
                ax.plot([0, 1], [0, 1], "k--", linewidth=0.8, alpha=0.6)
                ax.set_xlim(0, 1)
                ax.set_ylim(0, 1)
                ax.set_aspect("equal", adjustable="box")
                ax.set_xlabel(condition_labels[reference])
                ax.set_ylabel(condition_labels[condition])
                ax.set_title(
                    f"{condition_labels[condition]}\n"
                    "paired cells across selected libraries",
                    fontsize=8,
                )
            for panel in range(len(comparators), nrows * ncols):
                axes.ravel()[panel].axis("off")
            fig.suptitle(
                "Paired cell contamination rates\n"
                f"Reference: {condition_labels[reference]}"
            )
            fig.tight_layout(rect=[0, 0, 1, 0.96])
            save_figure(fig, overview_dir / "paired_reference_scatter")

    # When the same estimator condition was run from both original demux and
    # reconciled identities, write the cell-level audit that answers whether
    # corrected identities change the inferred ambient burden.  This is a
    # comparison, not a ranking of estimator conditions.
    identity_compare_rows = []
    identity_summary_rows = []
    changed_deltas = []
    unchanged_deltas = []
    for biological_condition in spec.get("conditions", []):
        by_source = {
            item["assignment_source"]: item["key"]
            for item in series
            if item["condition"] == biological_condition
        }
        if not {"demux", "reconciled"}.issubset(by_source):
            continue
        demux_key = by_source["demux"]
        reconciled_key = by_source["reconciled"]
        for library in libraries:
            demux_rates = rates.get((demux_key, library), {})
            reconciled_rates = rates.get((reconciled_key, library), {})
            common = sorted(set(demux_rates) & set(reconciled_rates))
            if not common:
                continue
            demux_prefix = prefixes[(demux_key, library)]
            reconciled_prefix = prefixes[(reconciled_key, library)]
            demux_ids = core._ambient_load_assignment_file(
                f"{demux_prefix}.assignments")
            reconciled_ids = core._ambient_load_assignment_file(
                f"{reconciled_prefix}.assignments")
            local_changed = []
            local_unchanged = []
            for barcode in common:
                demux_identity = demux_ids.get(barcode, "")
                reconciled_identity = reconciled_ids.get(barcode, "")
                identity_changed = bool(
                    demux_identity and reconciled_identity and
                    demux_identity != reconciled_identity)
                delta = reconciled_rates[barcode] - demux_rates[barcode]
                target = local_changed if identity_changed else local_unchanged
                target.append(delta)
                identity_compare_rows.append({
                    "library": library,
                    "condition": biological_condition,
                    "barcode": barcode,
                    "demux_identity": demux_identity or "NA",
                    "reconciled_identity": reconciled_identity or "NA",
                    "identity_changed": int(identity_changed),
                    "demux_contam_rate": demux_rates[barcode],
                    "reconciled_contam_rate": reconciled_rates[barcode],
                    "reconciled_minus_demux": delta,
                    "absolute_rate_change": abs(delta),
                })
            changed_deltas.extend(local_changed)
            unchanged_deltas.extend(local_unchanged)
            identity_summary_rows.append({
                "library": library,
                "condition": biological_condition,
                "n_common": len(common),
                "n_identity_changed": len(local_changed),
                "fraction_identity_changed": len(local_changed) / len(common),
                "median_delta_changed": (
                    float(np.median(local_changed)) if local_changed else math.nan),
                "median_abs_delta_changed": (
                    float(np.median(np.abs(local_changed)))
                    if local_changed else math.nan),
                "median_delta_unchanged": (
                    float(np.median(local_unchanged))
                    if local_unchanged else math.nan),
                "median_abs_delta_unchanged": (
                    float(np.median(np.abs(local_unchanged)))
                    if local_unchanged else math.nan),
            })
    if identity_compare_rows:
        core._ambient_atomic_tsv(
            data_dir / "identity_reconciliation_ambient_cells.tsv",
            ["library", "condition", "barcode", "demux_identity",
             "reconciled_identity", "identity_changed", "demux_contam_rate",
             "reconciled_contam_rate", "reconciled_minus_demux",
             "absolute_rate_change"],
            identity_compare_rows,
        )
        core._ambient_atomic_tsv(
            data_dir / "identity_reconciliation_ambient_summary.tsv",
            ["library", "condition", "n_common", "n_identity_changed",
             "fraction_identity_changed", "median_delta_changed",
             "median_abs_delta_changed", "median_delta_unchanged",
             "median_abs_delta_unchanged"],
            identity_summary_rows,
        )
        if changed_deltas or unchanged_deltas:
            fig, ax = plt.subplots(figsize=(8, 5.5))
            data = []
            labels = []
            if unchanged_deltas:
                data.append(np.asarray(unchanged_deltas, dtype=float))
                labels.append(f"Identity unchanged (n={len(unchanged_deltas):,})")
            if changed_deltas:
                data.append(np.asarray(changed_deltas, dtype=float))
                labels.append(f"Identity corrected (n={len(changed_deltas):,})")
            ax.violinplot(data, showmedians=True, showextrema=False)
            ax.set_xticks(range(1, len(labels) + 1))
            ax.set_xticklabels(labels)
            ax.axhline(0, color="black", linewidth=0.8)
            ax.set_ylabel("Reconciled - demux contamination rate")
            ax.set_title("Ambient-rate sensitivity to identity reconciliation")
            ax.grid(axis="y", alpha=0.2)
            fig.tight_layout()
            save_figure(
                fig, overview_dir / "identity_reconciliation_rate_changes")

    # The overlay and transposed panels use the same full-library curves.
    # Retain only their small plotting arrays, not another copy of cell data.
    kde_curves = {}

    def draw_kde(
            ax, values, color, linewidth=1.4, label=None, linestyle="-",
            cache_key=None):
        if cache_key is not None and cache_key in kde_curves:
            curve = kde_curves[cache_key]
            if curve is None:
                return False
            ax.plot(*curve, color=color, linewidth=linewidth,
                    label=label, linestyle=linestyle)
            return True
        # dict_values is iterable but NumPy does not coerce it directly.
        values = np.asarray(list(values), dtype=float)
        values = values[np.isfinite(values)]
        if len(values) < 20:
            if cache_key is not None:
                kde_curves[cache_key] = None
            return False
        grid = np.linspace(0, 1, 400)
        try:
            density = gaussian_kde(values, bw_method="scott")(grid)
            ax.plot(
                grid, density, color=color, linewidth=linewidth,
                label=label, linestyle=linestyle,
            )
            curve = (grid, density)
        except Exception:
            hist, edges = np.histogram(values, bins=40, range=(0, 1), density=True)
            centers = 0.5 * (edges[:-1] + edges[1:])
            ax.plot(
                centers, hist, color=color, linewidth=linewidth,
                label=label, linestyle=linestyle,
            )
            curve = (centers, hist)
        if cache_key is not None:
            kde_curves[cache_key] = curve
        return True

    # One readable small-multiple overlay shows every explicitly selected
    # series in every library.  Five columns keeps the 40-library report at a
    # useful panel size instead of shrinking labels into an eight-column grid.
    if len(libraries) <= 2:
        ncols = len(libraries)
    else:
        ncols = min(5, len(libraries))
    nrows = int(math.ceil(len(libraries) / ncols))
    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(max(8.5, 3.15 * ncols), max(5.5, 2.45 * nrows + 2.0)),
        squeeze=False,
    )
    for panel, library in enumerate(libraries):
        ax = axes.ravel()[panel]
        plotted = 0
        for condition in conditions:
            key = (condition, library)
            values = rates.get(key, {})
            if four_arm_mode and values:
                biological_condition = str(
                    series_by_key[condition]["condition"])
                common = four_arm_common.get(
                    (biological_condition, library), set())
                values = {
                    barcode: values[barcode] for barcode in common
                    if barcode in values
                }
            if values and draw_kde(
                ax, values.values(), condition_colors[condition],
                label=condition_labels[condition],
                linestyle=condition_linestyles[condition],
                cache_key=None if four_arm_mode else key,
            ):
                plotted += 1
        ax.set_xlim(0, 1)
        ax.set_yticks([])
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.tick_params(axis="x", labelsize=6)
        ax.grid(axis="x", alpha=0.15)
        ax.set_title(
            f"lib{library} | {plotted}/"
            f"{sum((condition, library) in rates for condition in conditions)} "
            "applicable series", fontsize=8)
        if panel % ncols == 0:
            ax.set_ylabel("Density", fontsize=7)
        if plotted == 0:
            ax.text(0.5, 0.5, "No data", transform=ax.transAxes, ha="center")
    for panel in range(len(libraries), nrows * ncols):
        axes.ravel()[panel].axis("off")
    legend = [
        Line2D(
            [0], [0], color=condition_colors[c], linewidth=2,
            linestyle=condition_linestyles[c], label=condition_labels[c],
        )
        for c in conditions
        if any((c, library) in rates for library in libraries)
    ]
    legend_ncol = min(4, len(conditions))
    legend_rows = int(math.ceil(len(conditions) / legend_ncol))
    if len(biological_conditions) == 1:
        biological_condition = biological_conditions[0]
        figure_title = (
            f"{biological_labels[biological_condition]} ambient-RNA "
            "contamination-rate KDEs"
        )
        scope_line = biological_condition
    else:
        figure_title = "Ambient-RNA contamination-rate KDEs"
        scope_line = (
            f"{len(biological_conditions)} selected estimator conditions"
        )
    scope_line += (
        f"  •  {len(libraries)} selected "
        f"{'library' if len(libraries) == 1 else 'libraries'}"
    )
    figure_width, figure_height = fig.get_size_inches()
    fig.suptitle(
        figure_title, fontsize=14, fontweight="bold",
        y=1.0 - 0.18 / figure_height,
    )
    fig.text(
        0.5, 1.0 - 0.48 / figure_height, scope_line,
        ha="center", va="top", fontsize=8.5,
    )
    if len(legend) > 1:
        fig.legend(
            handles=legend, loc="upper center",
            bbox_to_anchor=(0.5, 1.0 - 0.78 / figure_height),
            ncol=legend_ncol, fontsize=7.5, frameon=False,
        )
        top_band_inches = 1.35 + 0.18 * (legend_rows - 1)
    else:
        top_band_inches = 1.15
    axes_top = 1.0 - top_band_inches / figure_height
    axes_bottom = 0.62 / figure_height
    fig.supxlabel(
        "Estimated contamination rate", y=0.16 / figure_height, fontsize=9)
    fig.subplots_adjust(
        left=0.55 / figure_width,
        right=1.0 - 0.18 / figure_width,
        bottom=axes_bottom, top=axes_top,
        wspace=0.22, hspace=0.36,
    )
    save_figure(fig, kde_dir / "kde_all_libraries")

    if four_arm_mode:
        # Fixed-cell stratification: every curve in a panel uses exactly the
        # same barcodes.  This prevents a changed cell roster from masquerading
        # as a contamination-distribution shift.
        strata = (
            ("changed_target", "Changed / reassigned target cells"),
            ("scrutinized_other", "Scrutinized but unchanged cells"),
            ("background", "Background cells"),
        )
        library_columns = min(5, max(1, len(libraries)))
        library_blocks = int(math.ceil(len(libraries) / library_columns))
        nrows = len(biological_conditions) * len(strata) * library_blocks
        fig, axes = plt.subplots(
            nrows, library_columns,
            figsize=(max(9.0, 3.15 * library_columns),
                     max(7.0, 2.25 * nrows + 1.7)),
            squeeze=False,
        )
        panel = 0
        for biological_condition in biological_conditions:
            for stratum, stratum_label in strata:
                for block in range(library_blocks):
                    for column in range(library_columns):
                        library_index = block * library_columns + column
                        ax = axes.ravel()[panel]
                        panel += 1
                        if library_index >= len(libraries):
                            ax.axis("off")
                            continue
                        library = libraries[library_index]
                        common = four_arm_common.get(
                            (biological_condition, library), set())
                        scrutiny = scrutiny_by_library.get(library, {})
                        barcodes = sorted(
                            barcode for barcode in common
                            if scrutiny.get(barcode, {}).get("stratum") == stratum
                        )
                        plotted = 0
                        for arm_key in core.IDENTITY_AMBIENT_ARM_ORDER:
                            key = arm_series.get(
                                (biological_condition, arm_key))
                            values = rates.get((key, library), {})
                            arm_values = [
                                values[barcode] for barcode in barcodes
                                if barcode in values
                            ]
                            if draw_kde(
                                    ax, arm_values,
                                    condition_colors.get(key, "#666666"),
                                    label=condition_labels.get(key, arm_key),
                                    linestyle=condition_linestyles.get(key, "-")):
                                plotted += 1
                        ax.set_xlim(0, 1)
                        ax.set_yticks([])
                        ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
                        ax.tick_params(axis="x", labelsize=6)
                        ax.grid(axis="x", alpha=0.15)
                        ax.set_title(
                            f"lib{library} | {stratum_label}\n"
                            f"fixed n={len(barcodes):,}", fontsize=7.5)
                        if plotted == 0:
                            message = (
                                "KDE omitted\n(n < 20)" if barcodes
                                else "No cells in stratum")
                            ax.text(
                                0.5, 0.5, message, transform=ax.transAxes,
                                ha="center", va="center", fontsize=7,
                            )
                        if column == 0:
                            ax.set_ylabel("Density", fontsize=7)
        for unused in range(panel, nrows * library_columns):
            axes.ravel()[unused].axis("off")
        handles = [
            Line2D(
                [0], [0],
                color=condition_colors[arm_series[(biological_conditions[0], arm_key)]],
                linestyle=condition_linestyles[
                    arm_series[(biological_conditions[0], arm_key)]],
                linewidth=2,
                label=core.IDENTITY_AMBIENT_ARMS[arm_key]["short_label"],
            )
            for arm_key in core.IDENTITY_AMBIENT_ARM_ORDER
            if (biological_conditions[0], arm_key) in arm_series
            and any(
                (arm_series[(biological_conditions[0], arm_key)], library)
                in rates for library in libraries)
        ]
        fig.suptitle(
            "Reconciliation four-arm contamination KDEs by fixed cell stratum",
            fontsize=14, fontweight="bold", y=0.995,
        )
        fig.legend(
            handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.958),
            ncol=min(4, len(handles)), fontsize=8, frameon=False,
        )
        fig.supxlabel("Estimated contamination rate", fontsize=9)
        fig.subplots_adjust(
            left=0.055, right=0.99, bottom=0.025, top=0.895,
            wspace=0.22, hspace=0.58,
        )
        save_figure(fig, kde_dir / "reconciliation_arms_stratified")

        # Planned contrast heatmap.  Rows are declared scientific contrasts
        # and fixed populations; columns are libraries.  It is intentionally
        # descriptive and does not rank conditions.
        contrast_order = [
            "roster_effect_demux", "assignment_effect_augmented",
            "replacement_sensitivity", "combined_production_change",
        ]
        population_order = [
            "full_library", "changed_target", "scrutinized_other", "background",
        ]
        contrast_lookup = {
            (str(row["condition"]), str(row["contrast"]),
             str(row["population"]), int(row["library"])):
                finite_number(row["median_delta"])
            for row in contrast_rows
        }
        row_keys = [
            (biological_condition, contrast, population)
            for biological_condition in biological_conditions
            for contrast in contrast_order
            for population in population_order
            if any(
                (biological_condition, contrast, population, library)
                in contrast_lookup for library in libraries)
        ]
        if row_keys:
            matrix = np.full((len(row_keys), len(libraries)), np.nan)
            for row_index, (bio, contrast, population) in enumerate(row_keys):
                for column_index, library in enumerate(libraries):
                    matrix[row_index, column_index] = contrast_lookup.get(
                        (bio, contrast, population, library), np.nan)
            finite = np.abs(matrix[np.isfinite(matrix)])
            limit = max(
                0.02, float(np.percentile(finite, 95))
                if finite.size else 0.1)
            cmap = matplotlib.colormaps.get_cmap("RdBu_r").copy()
            cmap.set_bad("#E0E0E0")
            fig, ax = plt.subplots(
                figsize=(max(9, 0.36 * len(libraries) + 5),
                         max(7, 0.36 * len(row_keys) + 2.5)))
            image = ax.imshow(
                np.ma.masked_invalid(matrix), aspect="auto", cmap=cmap,
                vmin=-limit, vmax=limit, interpolation="nearest")
            if matrix.size <= 140:
                for row_index in range(matrix.shape[0]):
                    for column_index in range(matrix.shape[1]):
                        value = matrix[row_index, column_index]
                        if np.isfinite(value):
                            ax.text(
                                column_index, row_index, f"{value:+.3f}",
                                ha="center", va="center", fontsize=6,
                            )
            ax.set_xticks(range(len(libraries)))
            ax.set_xticklabels(
                [f"lib{x}" for x in libraries],
                rotation=90 if len(libraries) > 12 else 0, fontsize=7)
            ax.set_yticks(range(len(row_keys)))
            ax.set_yticklabels([
                f"{biological_labels[bio]} | {contrast} | {population}"
                for bio, contrast, population in row_keys
            ], fontsize=6.5)
            ax.set_title(
                "Planned reconciliation contrasts\n"
                "Median paired contamination-rate delta (right arm − left arm)")
            fig.colorbar(image, ax=ax, label="Median paired Δc")
            fig.tight_layout()
            save_figure(
                fig, overview_dir / "reconciliation_planned_contrasts")

        # Freeze-assignment audit remains visible even when all expected bars
        # are zero; a zero-only panel is the desired all-clear result.
        if switch_summary_rows:
            rows = sorted(
                switch_summary_rows,
                key=lambda row: (
                    int(row["library"]), str(row["condition"]),
                    str(row["arm"])),
            )
            labels = [
                f"lib{row['library']} {row['arm']}" for row in rows]
            x = np.arange(len(rows))
            planned = np.asarray([
                int(row["n_input_vs_planned_mismatch"]) for row in rows])
            frozen = np.asarray([
                int(row["n_final_vs_input_switch"]) for row in rows])
            if int(planned.sum()) == 0 and int(frozen.sum()) == 0:
                fig, ax = plt.subplots(figsize=(8.5, 3.8))
                ax.axis("off")
                ax.text(
                    0.5, 0.62, "PASS", ha="center", va="center",
                    fontsize=30, fontweight="bold", color="#228833",
                    transform=ax.transAxes)
                ax.text(
                    0.5, 0.38,
                    f"0 assignment discrepancies across {len(rows)} arm/library checks",
                    ha="center", va="center", fontsize=12,
                    transform=ax.transAxes)
                ax.set_title(
                    "Reconciliation four-arm assignment-switch audit",
                    pad=14)
            else:
                fig, ax = plt.subplots(
                    figsize=(max(9, 0.42 * len(rows) + 4), 5.5))
                width = 0.38
                ax.bar(
                    x - width / 2, planned, width,
                    label="Input vs planned-basis mismatch", color="#CCBB44")
                ax.bar(
                    x + width / 2, frozen, width,
                    label="Estimator final vs frozen input switch", color="#CC6677")
                ax.axhline(0, color="#333333", linewidth=0.8)
                ax.set_xticks(x)
                ax.set_xticklabels(
                    labels, rotation=90 if len(labels) > 8 else 20,
                    ha="right", fontsize=7)
                ax.set_ylabel("Number of assignment discrepancies")
                ax.set_title("Reconciliation four-arm assignment-switch audit")
                ax.legend(frameon=False, fontsize=8)
                ax.grid(axis="y", alpha=0.2)
            fig.tight_layout()
            save_figure(
                fig, overview_dir / "reconciliation_assignment_switch_audit")

    # Transposed view: one condition per file, all libraries as panels.
    for condition in conditions:
        available = [library for library in libraries if (condition, library) in rates]
        if not available:
            continue
        ncols = min(5, max(1, len(available)))
        nrows = int(math.ceil(len(available) / ncols))
        fig, axes = plt.subplots(
            nrows, ncols,
            figsize=(max(8.0, 3.1 * ncols), max(5.0, 2.45 * nrows + 1.25)),
            squeeze=False,
        )
        for panel, library in enumerate(available):
            ax = axes.ravel()[panel]
            values = np.asarray(list(rates[(condition, library)].values()), dtype=float)
            draw_kde(
                ax, values, condition_colors[condition], linewidth=1.5,
                linestyle=condition_linestyles[condition],
                cache_key=(condition, library),
            )
            ax.set_xlim(0, 1)
            ax.set_yticks([])
            ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
            ax.tick_params(axis="x", labelsize=6)
            ax.grid(axis="x", alpha=0.15)
            median = f"{np.median(values):.3f}" if values.size else "NA"
            ax.set_title(f"lib{library} | n={len(values):,} | med={median}", fontsize=7.5)
            if panel % ncols == 0:
                ax.set_ylabel("Density", fontsize=7)
        for panel in range(len(available), nrows * ncols):
            axes.ravel()[panel].axis("off")
        item = series_by_key[condition]
        series_title = condition_labels[condition]
        if len(biological_conditions) > 1:
            series_title = (
                f"{biological_labels[item['condition']]} | {series_title}"
            )
        figure_width, figure_height = fig.get_size_inches()
        fig.suptitle(
            f"{series_title}\nContamination-rate KDE by library",
            fontsize=13, fontweight="bold",
            y=1.0 - 0.14 / figure_height,
        )
        fig.supxlabel(
            "Estimated contamination rate", y=0.15 / figure_height,
            fontsize=9,
        )
        fig.subplots_adjust(
            left=0.55 / figure_width,
            right=1.0 - 0.18 / figure_width,
            bottom=0.60 / figure_height,
            top=1.0 - 1.15 / figure_height,
            wspace=0.22, hspace=0.36,
        )
        save_figure(fig, per_condition_dir / f"{core._ambient_condition_slug(condition)}_kde")

    # Multi-library QC overview.  A heatmap is intentionally omitted for very
    # small selections, where one or two colored rectangles look quantitative
    # but communicate less than the metrics TSV and KDE/paired plots.
    metric_by_key = {(row["condition"], int(row["library"])): row for row in metrics_rows}
    ready_libraries = [
        library for library in libraries
        if any((condition, library) in metric_by_key for condition in conditions)
    ]
    qc_stem = overview_dir / "ambient_rate_qc_heatmaps"
    if len(ready_libraries) < 4:
        skip_figure(
            qc_stem,
            "requires at least four libraries; use ambient_rate_metrics.tsv "
            "and the KDE/paired plots for small selections",
        )
    else:
        def observed_upper(field, floor):
            values = [
                float(row[field]) for row in metrics_rows
                if math.isfinite(float(row.get(field, math.nan)))
            ]
            if not values:
                return floor
            return min(1.0, max(floor, 1.10 * float(np.percentile(values, 98))))

        panels = [
            ("Median contamination rate", "median", "viridis",
             0.0, observed_upper("median", 0.30), ".2f"),
            ("Interquartile range", "iqr", "YlGnBu",
             0.0, observed_upper("iqr", 0.20), ".2f"),
            ("Cells with finite standard error", "frac_se_finite", "RdYlGn",
             0.0, 1.0, ".2f"),
            ("Median positive standard error", "median_se_nonzero", "magma",
             0.0, observed_upper("median_se_nonzero", 0.15), ".2f"),
        ]
        fig, axes = plt.subplots(
            2, 2,
            figsize=(max(13, 0.34 * len(ready_libraries) + 6),
                     max(8, 0.48 * len(conditions) + 5)),
            squeeze=False,
        )
        for ax, (title, field, cmap_name, vmin, vmax, fmt) in zip(
                axes.ravel(), panels):
            matrix = np.full(
                (len(conditions), len(ready_libraries)), np.nan)
            for row_index, condition in enumerate(conditions):
                for column_index, library in enumerate(ready_libraries):
                    row = metric_by_key.get((condition, library))
                    if row:
                        value = row.get(field, math.nan)
                        matrix[row_index, column_index] = (
                            float(value) if value is not None else np.nan)
            cmap = matplotlib.colormaps.get_cmap(cmap_name).copy()
            cmap.set_bad("#E0E0E0")
            image = ax.imshow(
                np.ma.masked_invalid(matrix), aspect="auto", cmap=cmap,
                vmin=vmin, vmax=vmax, interpolation="nearest",
            )
            if matrix.size <= 120 and len(ready_libraries) <= 20:
                annotation_size = 7 if matrix.size <= 60 else 5.5
                for row_index in range(matrix.shape[0]):
                    for column_index in range(matrix.shape[1]):
                        value = matrix[row_index, column_index]
                        if np.isfinite(value):
                            red, green, blue, _ = image.cmap(image.norm(value))
                            luminance = (
                                0.2126 * red + 0.7152 * green + 0.0722 * blue)
                            ax.text(
                                column_index, row_index, format(value, fmt),
                                ha="center", va="center",
                                fontsize=annotation_size,
                                color="black" if luminance > 0.55 else "white",
                            )
            ax.set_xticks(range(len(ready_libraries)))
            ax.set_xticklabels(
                [f"lib{x}" for x in ready_libraries],
                rotation=90 if len(ready_libraries) > 12 else 0,
                fontsize=6,
            )
            ax.set_yticks(range(len(conditions)))
            ax.set_yticklabels(
                [condition_labels[x] for x in conditions], fontsize=7)
            ax.set_xlabel("Library", fontsize=8)
            ax.set_title(title, fontsize=10, fontweight="bold")
            fig.colorbar(image, ax=ax, fraction=0.03, pad=0.02)
        fig.suptitle(
            "Ambient-RNA contamination QC across selected libraries",
            fontsize=14, fontweight="bold", y=0.985,
        )
        fig.text(
            0.5, 0.025,
            "Gray = missing. SE coverage is the fraction of rate-bearing "
            "cells with a finite standard error.",
            ha="center", fontsize=8,
        )
        fig.subplots_adjust(
            left=0.15, right=0.95, bottom=0.12, top=0.91,
            wspace=0.32, hspace=0.42,
        )
        save_figure(fig, qc_stem)

    # The former standalone SE page duplicated information and concealed
    # missing-SE coverage.  Its useful metric now lives in the QC overview.
    skip_figure(
        overview_dir / "contamination_se_diagnostics",
        "retired: finite-SE coverage and median positive SE are in "
        "ambient_rate_qc_heatmaps",
    )

    # Per-library medians use a small-run paired-point fallback.  A one-value
    # boxplot is not a distribution; connected points make the actual
    # demux/reconciled comparison explicit instead.
    box_series = []
    for condition in conditions:
        values = [
            (library, float(metric_by_key[(condition, library)]["median"]))
            for library in libraries if (condition, library) in metric_by_key
        ]
        if values:
            box_series.append((condition, values))
    median_stem = overview_dir / "library_median_distributions"
    all_medians = [value for _, values in box_series for _, value in values]
    if not all_medians or (len(ready_libraries) < 3 and len(box_series) < 2):
        skip_figure(
            median_stem,
            "a distribution needs at least three libraries, or two plotted "
            "series for the small-run paired-point view",
        )
    elif len(ready_libraries) < 3:
        fig, ax = plt.subplots(
            figsize=(max(8.0, 1.65 * len(box_series) + 3.5), 5.6))
        x = np.arange(len(box_series))
        by_library = {}
        for series_index, (condition, values) in enumerate(box_series):
            for library, value in values:
                by_library.setdefault(library, []).append(
                    (series_index, value, condition))
        for library, points in sorted(by_library.items()):
            points.sort()
            ax.plot(
                [point[0] for point in points],
                [point[1] for point in points],
                color="#999999", linewidth=1.1, alpha=0.75, zorder=1,
            )
            for series_index, value, condition in points:
                ax.scatter(
                    series_index, value, s=55,
                    color=condition_colors[condition], zorder=3,
                )
                if sum(len(values) for _, values in box_series) <= 12:
                    ax.annotate(
                        f"lib{library}: {value:.3f}",
                        (series_index, value), xytext=(0, 7),
                        textcoords="offset points", ha="center", fontsize=7,
                    )
        ax.set_xticks(x)
        ax.set_xticklabels(
            [condition_labels[condition] for condition, _ in box_series],
            rotation=18 if len(box_series) > 3 else 0,
            ha="right" if len(box_series) > 3 else "center",
        )
        upper = min(1.0, max(0.30, 1.15 * max(all_medians)))
        ax.set_ylim(0, upper)
        ax.set_ylabel("Per-library median contamination rate")
        ax.set_title(
            "Per-library median contamination rate by plotted series",
            pad=18,
        )
        ax.text(
            0.5, 1.01, "Connected points represent the same library",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=8,
        )
        ax.grid(axis="y", alpha=0.2)
        fig.subplots_adjust(left=0.13, right=0.98, bottom=0.18, top=0.84)
        save_figure(fig, median_stem)
    else:
        fig, ax = plt.subplots(
            figsize=(max(9.0, 0.25 * len(ready_libraries) + 6),
                     max(5.0, 0.62 * len(box_series) + 2.5)))
        box_values = [
            [value for _, value in values] for _, values in box_series
        ]
        box_labels = [
            f"{condition_labels[condition]} (n={len(values)})"
            for condition, values in box_series
        ]
        try:
            matplotlib_version = tuple(
                int(part) for part in matplotlib.__version__.split(".")[:2])
        except (TypeError, ValueError):
            matplotlib_version = (0, 0)
        label_argument = (
            {"tick_labels": box_labels}
            if matplotlib_version >= (3, 9)
            else {"labels": box_labels}
        )
        boxes = ax.boxplot(
            box_values, vert=False, patch_artist=True, showfliers=False,
            **label_argument,
        )
        for patch, (condition, _) in zip(boxes["boxes"], box_series):
            patch.set_facecolor(condition_colors[condition])
            patch.set_alpha(0.55)
        for index, (_, values) in enumerate(box_series, start=1):
            offsets = (
                np.linspace(-0.12, 0.12, len(values))
                if len(values) > 1 else np.array([0.0])
            )
            ax.scatter(
                [value for _, value in values], index + offsets,
                s=14, color="#222222", alpha=0.58, zorder=3,
            )
        upper = min(1.0, max(0.30, 1.15 * max(all_medians)))
        ax.set_xlim(0, upper)
        ax.invert_yaxis()
        ax.set_xlabel("Per-library median contamination rate")
        ax.set_title("Distribution of per-library median contamination rates")
        ax.grid(axis="x", alpha=0.2)
        fig.subplots_adjust(left=0.24, right=0.98, bottom=0.13, top=0.90)
        save_figure(fig, median_stem)

    # Profile figures and descriptive L1 distances.  The first selected
    # condition with assignments supplies Model A/B; there is no hidden
    # IND_BASE dependency.
    profile_distance_rows = []
    species_colors = {"H": "#4477AA", "C": "#EE6677", "B": "#228833", "O": "#CCBB44", "Hy": "#AA3377"}

    def stacked_profile_figure(
            rows, title, xlabel, colors=None, x_upper=1.0):
        components = sorted(set().union(*(profile.keys() for _, profile in rows)))
        fig, ax = plt.subplots(figsize=(11, max(4, 0.48 * len(rows) + 1.8)))
        left = np.zeros(len(rows))
        cmap = matplotlib.colormaps.get_cmap("tab20")
        for index, component in enumerate(components):
            values = np.array([profile.get(component, 0.0) for _, profile in rows])
            color = (colors or {}).get(component, cmap(index % 20))
            ax.barh(np.arange(len(rows)), values, left=left, height=0.72, color=color, label=component)
            left += values
        ax.set_yticks(np.arange(len(rows)))
        ax.set_yticklabels([label for label, _ in rows], fontsize=7)
        ax.set_xlim(0, x_upper)
        ax.invert_yaxis()
        ax.set_xlabel(xlabel)
        ax.set_title(title, fontweight="bold")
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=6, ncol=1 if len(components) < 16 else 2)
        ax.grid(axis="x", alpha=0.15)
        fig.tight_layout()
        return fig

    for library in libraries:
        demux_dir = (
            Path(spec["mapping_root"])
            / f"{spec.get('library_prefix', core.LIB_PREFIX)}{library}"
            / spec.get("demux_subdir", core.DEMUX_SUBDIR)
        )
        assignment_map = {}
        for condition in conditions:
            assignment_map = assignments.get((condition, library), {})
            if assignment_map:
                break
        if not assignment_map:
            assignment_map, _ = core._ambient_load_assignments(
                str(demux_dir / f"lib{library}_demuxed")
            )
        model_a = core._ambient_assignment_profile(assignment_map, equal_identities=True)
        model_b = core._ambient_assignment_profile(assignment_map, equal_identities=False)
        empty_individual = core._ambient_load_two_column_profile(
            demux_dir / f"lib{library}_raw.contam_prof_empty"
        )
        empty_species = core._ambient_load_two_column_profile(
            demux_dir / f"lib{library}_raw.species_prof_empty"
        )

        individual_rows = []
        if model_a and not four_arm_mode:
            individual_rows.append(("Model A (equal identities)", model_a))
        if model_b and not four_arm_mode:
            individual_rows.append(("Model B (cell proportional)", model_b))
        if empty_individual and not four_arm_mode:
            individual_rows.append(("Empty drops", empty_individual))
        n_individual_conditions = 0
        for condition in conditions:
            profile = individual_profiles.get((condition, library), {})
            if not profile:
                profile = core._ambient_expand_species_profile(
                    species_profiles.get((condition, library), {}), model_b
                )
            if profile:
                individual_rows.append((condition_labels[condition], profile))
                n_individual_conditions += 1
                if not four_arm_mode:
                    profile_distance_rows.append({
                        "condition": condition,
                        "library": library,
                        "resolution": "individual",
                        "l1_model_a": core._ambient_profile_l1(profile, model_a),
                        "l1_model_b": core._ambient_profile_l1(profile, model_b),
                        "l1_empty_drops": core._ambient_profile_l1(
                            profile, empty_individual),
                    })
        if n_individual_conditions:
            fig = stacked_profile_figure(
                individual_rows,
                (f"lib{library}: reconciliation-arm normalized ambient "
                 "profile fractions" if four_arm_mode else
                 f"lib{library}: individual ambient profile"),
                ("Normalized profile fraction (composition, not absolute burden)"
                 if four_arm_mode else "Ambient fraction"),
            )
            save_figure(fig, profile_dir / f"lib{library}_ambient_profiles")

        if four_arm_mode:
            population_labels = {
                "full_library": "all fixed-common cells",
                "changed_target": "changed target cells",
                "scrutinized_other": "scrutinized unchanged cells",
                "background": "background cells",
            }
            burden_lookup = {}
            arm_label_lookup = {}
            for row in donor_burden_rows:
                if int(row["library"]) != library:
                    continue
                row_key = (str(row["series_key"]), str(row["population"]))
                burden_lookup.setdefault(row_key, {})[
                    str(row["source_label"])] = float(
                        row["mean_exact_contam_burden"])
                arm_label_lookup[str(row["series_key"])] = (
                    f"{row['arm']} {row['assignment_basis']}/"
                    f"{row['roster_basis']}")
            burden_rows_for_plot = []
            for condition in conditions:
                if series_by_key[condition].get("arm") not in {
                        "A", "B", "C", "D"}:
                    continue
                for population in (
                        "full_library", "changed_target",
                        "scrutinized_other", "background"):
                    profile = burden_lookup.get((condition, population), {})
                    if profile:
                        burden_rows_for_plot.append((
                            f"{arm_label_lookup.get(condition, condition)} | "
                            f"{population_labels[population]}",
                            profile,
                        ))
            if burden_rows_for_plot:
                burden_upper = min(
                    1.0,
                    max(
                        0.05,
                        1.10 * max(
                            sum(profile.values())
                            for _, profile in burden_rows_for_plot
                        ),
                    ),
                )
                fig = stacked_profile_figure(
                    burden_rows_for_plot,
                    f"lib{library}: exact donor-specific ambient burden",
                    "Mean c × cell-specific scoring-profile mass",
                    x_upper=burden_upper,
                )
                save_figure(
                    fig,
                    profile_dir /
                    f"lib{library}_reconciliation_exact_donor_burden",
                )

        model_a_species = core._ambient_profile_to_species(model_a)
        model_b_species = core._ambient_profile_to_species(model_b)
        species_rows = []
        if model_a_species and not four_arm_mode:
            species_rows.append(("Model A (equal identities)", model_a_species))
        if model_b_species and not four_arm_mode:
            species_rows.append(("Model B (cell proportional)", model_b_species))
        if empty_species and not four_arm_mode:
            species_rows.append(("Empty drops", empty_species))
        n_species_conditions = 0
        for condition in conditions:
            profile = species_profiles.get((condition, library), {})
            if not profile:
                profile = core._ambient_profile_to_species(
                    individual_profiles.get((condition, library), {})
                )
            else:
                profile = core._ambient_profile_to_species(profile)
            if profile:
                species_rows.append((condition_labels[condition], profile))
                n_species_conditions += 1
                if not four_arm_mode:
                    profile_distance_rows.append({
                        "condition": condition,
                        "library": library,
                        "resolution": "species",
                        "l1_model_a": core._ambient_profile_l1(
                            profile, model_a_species),
                        "l1_model_b": core._ambient_profile_l1(
                            profile, model_b_species),
                        "l1_empty_drops": core._ambient_profile_l1(
                            profile, empty_species),
                    })
        if n_species_conditions:
            fig = stacked_profile_figure(
                species_rows,
                f"lib{library}: species-level ambient profile",
                "Ambient fraction",
                colors=species_colors,
            )
            save_figure(fig, profile_dir / f"lib{library}_species_profiles")

    core._ambient_atomic_tsv(
        data_dir / "ambient_profile_distances.tsv",
        ["condition", "library", "resolution", "l1_model_a", "l1_model_b", "l1_empty_drops"],
        profile_distance_rows,
    )

    gate_stem = overview_dir / "geometry_gate_real_library_overview"
    gate_table = data_dir / "geometry_gate_by_library.tsv"
    if gate_rows:
        core._ambient_atomic_tsv(
            gate_table,
            ["condition", "library", "n_rows", "n_triggered",
             "fraction_triggered", "mean_selected_minus_base_c",
             "mean_selected_minus_base_c_triggered", "audit_path"],
            gate_rows,
        )
        if sum(int(row["n_triggered"]) for row in gate_rows) == 0:
            skip_figure(
                gate_stem,
                "no geometry-gate activations in the selected libraries; "
                "see geometry_gate_by_library.tsv for the all-clear record",
            )
        else:
            fig, axes = plt.subplots(
                2, 1,
                figsize=(max(10, 0.38 * len(gate_rows) + 4), 8.2),
                sharex=True,
            )
            labels = [
                f"lib{row['library']}"
                if len(set(x["condition"] for x in gate_rows)) == 1
                else (
                    f"{condition_labels.get(row['condition'], row['condition'])} "
                    f"| lib{row['library']}"
                )
                for row in gate_rows
            ]
            colors = [
                condition_colors.get(row["condition"], "#4477AA")
                for row in gate_rows
            ]
            x = np.arange(len(gate_rows))
            fractions = np.asarray(
                [float(row["fraction_triggered"]) for row in gate_rows])
            fraction_bars = axes[0].bar(x, fractions, color=colors, alpha=0.82)
            axes[0].set_ylim(0, 1)
            axes[0].set_ylabel("Fraction gate-triggered")
            axes[0].set_title("Geometry-gate activation")
            for bar, row, value in zip(fraction_bars, gate_rows, fractions):
                axes[0].text(
                    bar.get_x() + bar.get_width() / 2,
                    min(0.98, value + 0.025),
                    f"{int(row['n_triggered'])}/{int(row['n_rows'])}",
                    ha="center", va="bottom", fontsize=7,
                )

            movements = np.asarray([
                float(row.get(
                    "mean_selected_minus_base_c_triggered", math.nan))
                for row in gate_rows
            ])
            finite_movements = np.abs(movements[np.isfinite(movements)])
            movement_limit = (
                max(0.05, 1.20 * float(finite_movements.max()))
                if finite_movements.size else 0.05
            )
            movement_values = np.nan_to_num(movements, nan=0.0)
            movement_bars = axes[1].bar(
                x, movement_values, color=colors, alpha=0.82)
            axes[1].axhline(0, color="#333333", linewidth=0.9)
            axes[1].set_ylim(-movement_limit, movement_limit)
            axes[1].set_ylabel("Mean selected c − base c\n(triggered cells)")
            axes[1].set_xticks(x)
            axes[1].set_xticklabels(
                labels, rotation=90 if len(labels) > 8 else 20,
                ha="right", fontsize=7,
            )
            for bar, value in zip(movement_bars, movements):
                if np.isfinite(value):
                    offset = 0.025 * movement_limit
                    axes[1].text(
                        bar.get_x() + bar.get_width() / 2,
                        value + (offset if value >= 0 else -offset),
                        f"{value:+.3f}", ha="center",
                        va="bottom" if value >= 0 else "top", fontsize=7,
                    )
            for ax in axes:
                ax.grid(axis="y", alpha=0.2)
            fig.suptitle(
                "Observed CK geometry-gate behavior",
                fontsize=14, fontweight="bold", y=0.98,
            )
            fig.subplots_adjust(
                left=0.12, right=0.98, bottom=0.20, top=0.88, hspace=0.38)
            save_figure(fig, gate_stem)
    else:
        if gate_table.is_file() or gate_table.is_symlink():
            gate_table.unlink()
        skip_figure(
            gate_stem,
            "no geometry-gate audit data were available for this selection",
        )

    # Combine per-task contam.R status without making R plots a gate for Python.
    status_rows = []
    for status_path in sorted((Path(spec["plot_root"]) / "contam_r" / "status").glob("*.tsv")):
        with status_path.open("r", encoding="utf-8", errors="replace", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                try:
                    selected_library = int(str(
                        row.get("library", "")).removeprefix("lib"))
                except ValueError:
                    continue
                if (selected_library in set(libraries) and
                        str(row.get("series_key", "")) in set(conditions)):
                    status_rows.append(row)
    core._ambient_atomic_tsv(
        data_dir / "contam_r_status.tsv",
        ["library", "condition", "assignment_source", "series_key",
         "status", "reason", "source_prefix"],
        status_rows,
    )

    core._ambient_atomic_tsv(
        data_dir / "plot_decisions.tsv",
        ["figure", "status", "reason"],
        plot_decisions,
    )
    core._ambient_atomic_tsv(
        data_dir / "plot_manifest.tsv",
        ["path"],
        ({"path": path} for path in sorted(generated)),
    )
    print(f"AMBIENT_PLOTS wrote {len(generated)} figure files under {plot_root}")


def render_completed(args, libraries, conditions, staging_dir, *, receipt=None):
    """Render the selected run's fitted contamination profiles and saved comparisons."""
    from copy import copy
    from identity_release_receipts import _verify_files

    staging_dir = Path(staging_dir)
    ambient = Path(args.ambient_plot_root)
    receipt = receipt or {}
    branches = receipt.get("source", {}).get("branches", {})
    libraries = sorted(map(int, libraries))
    conditions = [c["abbrev"] if isinstance(c, dict) else c for c in conditions]
    images = []
    groups = {}
    legacy_roots = set()
    identity_reports = set()

    def add_group(public, members, names, sources, *, candidate_set=None, reference=None, numerical=None, requested=False):
        if public in groups:
            return
        if not members or (not requested and not set(names) <= set(conditions)):
            return
        groups[public] = (members, names, sources, candidate_set, reference, numerical)

    # Previously requested descriptive comparisons have their own selection/label,
    # condition order and reference. Only the selected run and canonical report roots apply.
    for marker in sorted(ambient.glob("*/data/ambient_plot_worker_spec.json")):
        saved = _numeric_spec(marker)
        if (saved.get("comparison_mode") == core.IDENTITY_AMBIENT_SELECTOR
                or Path(saved["aggregate_root"]) != Path(core.AGGREGATE_ROOT)
                or Path(saved["mapping_root"]) != Path(core.get_demux_mapping_root())
                or Path(saved["plot_root"]) != marker.parents[1]):
            continue
        members = sorted(set(libraries).intersection(saved["libraries"]))
        reference = next((s["condition"] for s in saved["series"] if s["key"] == saved.get("reference_condition")), None)
        add_group(marker.parents[1], members, saved["conditions"], saved["assignment_sources"], reference=reference)

    # CONTAM can be complete even when the optional reports have never run.
    selection = copy(args)
    sources = core.resolve_contam_assignment_sources(args.contam_assignment_source)
    if args.contam_assignment_source == core.IDENTITY_AMBIENT_SELECTOR:
        selection.contam_assignment_source = "demux"
        selection.ambient_plot_label = None
        sources = ["demux"]
    for start in range(0, len(conditions), 8):
        names = conditions[start:start + 8]
        public = Path(core.get_ambient_plot_run_dir(selection, [{"abbrev": n} for n in names]))
        groups.pop(public, None)
        if selection.contam_assignment_source == args.contam_assignment_source:
            legacy_roots.add(public)
        add_group(public, libraries, names, sources, reference=(
            args.ambient_reference_condition if args.ambient_reference_condition in names else None))

    # The release identifies the frozen measurements actually used. A numerical-only
    # run may have never produced any report, worker manifest or R images here.
    four = branches.get("four_arm", {})
    stamps = receipt.get("branch_stamps", {}).get("four_arm", {})
    markers = [Path(p) for p in four if Path(p).name == _NUMERIC_RECEIPT]
    if four and len(markers) != 1:
        raise ValueError("The published four-arm branch does not identify its numerical receipt")
    if not receipt:
        markers = sorted(ambient.glob("*/identity_evidence/data/" + _NUMERIC_RECEIPT))
    for marker in markers:
        if four:
            _verify_files({str(marker): four[str(marker)]}, marker, stamps.get("members"))
        record = _numeric_spec(marker)
        numerical = marker.resolve(strict=True).parent
        # Capture generations have a different nesting depth. The public plot root is
        # identified by the identity_evidence owner, never by a recency heuristic.
        owner = next((p.parent for p in marker.parents if p.name == "identity_evidence"), None)
        if owner is None:
            raise ValueError(f"Cannot locate the run's four-arm report directory for {marker}")
        owner = ambient / owner.name
        names = core._ambient_unique(k.rsplit("__", 1)[0] for k in record["series_keys"])
        members = sorted(set(libraries).intersection(record["libraries"]))
        requested_report = (getattr(args, "identity_ambient_reports", False)
                            and names == [core.AMBIENT_PLOT_DEFAULT_CONDITION]
                            and record["candidate_set"] == "applied"
                            and set(members) == set(record["libraries"]))
        use_requested_label = (args.contam_assignment_source == core.IDENTITY_AMBIENT_SELECTOR
                               and set(names) == set(conditions))
        if requested_report or use_requested_label:
            report_args = copy(args)
            report_args.contam_assignment_source = core.IDENTITY_AMBIENT_SELECTOR
            report_args.reconciliation_candidate_set = record["candidate_set"]
            owner = Path(core.get_ambient_plot_run_dir(report_args, [{"abbrev": n} for n in names]))
            if requested_report:
                identity_reports.add(owner)
            if use_requested_label and set(members) == set(record["libraries"]):
                legacy_roots.add(owner)
        add_group(owner, members, names, list(core.IDENTITY_AMBIENT_ARM_ORDER),
                  candidate_set=record["candidate_set"], numerical=numerical, requested=requested_report)

    for index, (public, group) in enumerate(groups.items(), 1):
        members, names, sources, candidate_set, reference, numerical = group
        if not numerical and not any(
                all(p.is_file() and p.stat().st_size for p in (Path(prefix + ".contam_rate"), Path(prefix + ".contam_prof")))
                for n in members for name in names for source in sources
                for prefix in core.ambient_condition_prefix_candidates(core.get_demux_mapping_root(), n, name, source)):
            print(f"Skipping ambient plots for {public.name}: no completed fits.", flush=True)
            continue
        identity_report = public in identity_reports
        legacy = identity_report or (getattr(args, "_publish_ambient_tables", False) and public in legacy_roots)
        if set(libraries) != set(map(int, core.ALL_LIBRARIES)):
            # Explicitly requested legacy reports retain their native output directory
            # when it belongs to this same four-arm phase and capture selection.
            previous_spec = public / "data/ambient_plot_worker_spec.json"
            same_report = identity_report and (not previous_spec.is_file() or
                          set(_numeric_spec(previous_spec)["libraries"]) == set(members))
            if not same_report:
                public = public / ("subset_" + "_".join(f"lib{n}" for n in libraries))
        workspace = staging_dir / str(index)
        images.extend(_render_completed_group(args, public, workspace, members, names, sources,
                                              candidate_set, reference, numerical, stamps, legacy, identity_report))
    controlled_stamps = receipt.get("branch_stamps", {}).get("controlled", {}).get("members")
    images.extend(render_completed_comparisons(core, args, libraries, conditions, branches,
                                               staging_dir / "comparisons", stamps=controlled_stamps))
    return images


def _render_completed_group(args, public, workspace, libraries, conditions, sources, candidate_set,
                            reference, numerical, stamps, legacy, identity_report):
    from concurrent.futures import ThreadPoolExecutor
    import subprocess
    from identity_release_receipts import _verify_files

    workspace.mkdir(parents=True, exist_ok=True)
    out = public if legacy else workspace / "report"
    numerical_root = next((str(p.parent) for p in numerical.parents if p.name == "identity_evidence"), None) if numerical else None
    bundle = core.ambient_generate_plot_job_bundle(
        orchestrator_path=core.__file__, mapping_root=core.get_demux_mapping_root(),
        aggregate_root=core.AGGREGATE_ROOT, plot_root=str(out), libraries=libraries, conditions=conditions,
        assignment_sources=sources, script_dir=str(workspace), log_dir=str(workspace / "logs"),
        partition=core.SLURM_PARTITION, deployed_contam_r=core.resolve_contam_r_script(),
        reference_condition=reference, identity_ambient_candidate_set=candidate_set, describe=True,
        identity_evidence=identity_report, numerical_plot_root=numerical_root)
    spec = bundle["worker_spec"]
    if numerical:
        marker = numerical / _NUMERIC_RECEIPT
        record = _numeric_spec(marker)
        # Check only the measured/report tables the plots read. Raw alignment and
        # pileup inputs are outside the render path.
        used = {}
        for library in libraries:
            if record["plan_fingerprints"][str(library)] != spec["identity_arm_applicability"][str(library)]["plan_fingerprint"]:
                raise ValueError(f"Four-arm plotting context changed since {marker}: lib{library}")
            for fit in spec["identity_arm_fit_specs"][str(library)].values():
                prefix = fit["outputs"][".contam_rate"].removesuffix(".contam_rate")
                for suffix in (".assignments", ".decontam.assignments", ".contam_prof", ".contam_rate",
                               ".identity_ambient_arm.tsv", ".cell_source_profile.tsv"):
                    p = prefix + suffix
                    used[p] = record["source_files"][p]
                for field in ("scrutiny_cells", "receiver_lines", "ambient_candidates", "context_path"):
                    p = fit["annotation"][field]
                    used[p] = record["source_files"][p]
                for suffix in (".geometry_gate_audit.tsv", ".contam_diagnostics.tsv", ".species_prof"):
                    p = prefix + suffix
                    if p in record["source_files"]:
                        used[p] = record["source_files"][p]
        _verify_files(used, marker, stamps.get("sources"))
        _verify_files({str(numerical / name): sha for name, sha in record["outputs"].items()},
                      marker, stamps.get("outputs"))

    tasks = bundle["materialize"]()
    print(f"Rendering {public}: {len(libraries)} libraries, {bundle['n_r_tasks']} contamination panels.", flush=True)
    # R tasks use the same sidecar checks, renderer and status reports as a regular
    # array element; these are ordinary processes inside the terminal graphics job.
    rows = list(map(str, range(1, bundle["n_r_tasks"] + 1)))
    workers = min(len(rows), int(os.environ.get("SLURM_CPUS_PER_TASK") or 1))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        renders = [pool.submit(subprocess.run, ["bash", tasks["r_sbatch"], *rows[i::workers]], check=True)
                   for i in range(workers)]
        for render in renders:
            render.result()
    if legacy and not numerical:
        subprocess.run(["bash", tasks["aggregate_sbatch"]], check=True)
    elif legacy:
        ambient_run_python_plot_worker(tasks["worker_spec"], pinned_generation=numerical)
    else:
        _build_ambient_outputs(tasks["worker_spec"], pinned_data=numerical)

    with (out / "data/plot_manifest.tsv").open() as handle:
        relative = []
        for row in csv.DictReader(handle, delimiter="\t"):
            source = Path(row["path"])
            report = (out / "current_report").resolve() if legacy and numerical else out
            relative.append(source.relative_to(report))
    for row in bundle["report_rows"]:
        status = out / "contam_r/status" / f"{row['condition_slug']}.lib{row['library']}.tsv"
        with status.open() as handle:
            state, = csv.DictReader(handle, delimiter="\t")
        if state["status"] == "PASS":
            relative.extend(Path(row["output_prefix"] + suffix).relative_to(out)
                            for suffix in (".contam.pdf", ".contam.png"))
        elif state["status"] != "SKIP":
            raise ValueError(f"Incomplete contamination report: {status}")
    images = []
    for rel in relative:
        source = out / rel
        if legacy:
            source = workspace / "images" / rel
            source.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(out / rel, source)
        images.append((source, public / rel))
    return images


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--spec', required=True, help='Existing ambient worker JSON specification')
    parser.add_argument('--run-parameters', help='Run-default profile; otherwise inherit the orchestrator profile')
    parser.add_argument('--numeric-only', action='store_true',
                        help='Publish validated numerical four-arm identity evidence')
    parser.add_argument('--numeric-view', help='Pin the validated tables for one finalizer dispatch')
    args = parser.parse_args()
    if args.numeric_view and not args.numeric_only:
        parser.error('--numeric-view requires --numeric-only')
    if args.run_parameters:
        os.environ['CELLBOUNCER_RUN_PARAMETERS'] = os.path.abspath(args.run_parameters)
    spec = _numeric_spec(args.spec)
    roots = []
    profile = os.environ.get("CELLBOUNCER_RUN_PARAMETERS")
    if profile:
        with open(profile, encoding="utf-8") as handle:
            configured = json.load(handle).get("project", {}).get("SOFTWARE_BIN")
        if configured:
            roots.append(Path(configured))
    if spec.get("software_bin"):
        roots.insert(0, Path(spec["software_bin"]))
    package_root = Path(__file__).resolve().parent.parent
    roots.extend((package_root / "bin", package_root / "scripts"))
    for script_root in roots:
        if (script_root / "orchestrate_tetraploid_swap.py").is_file():
            sys.path.insert(0, str(script_root))
            break
    else:
        parser.error("cannot locate orchestrate_tetraploid_swap.py in configured SOFTWARE_BIN or the source checkout")
    import orchestrate_tetraploid_swap as context
    bind_context(context)
    with open(args.spec, encoding='utf-8') as handle:
        kind = str(json.load(handle).get('worker_kind', 'ambient_plots'))
    if args.numeric_only:
        if kind != 'ambient_plots':
            parser.error('--numeric-only requires a four-arm ambient plot specification')
        ambient_run_numeric_worker(args.spec, view_root=args.numeric_view)
    elif kind == 'ambient_validation':
        ambient_validation_worker(args.spec)
    else:
        ambient_run_python_plot_worker(args.spec)
    return 0


if __name__ == '__main__':
    sys.modules['ambient_figures'] = sys.modules[__name__]
    sys.exit(main())
