#!/usr/bin/env python3
"""Standalone experimental joint RNA/ATAC doublet orchestration.

Run directly with the same options as orchestrate_tetraploid.py. Keep the
matching scripts/, plot/ and Run_Parameters/ files together; installation places
scripts in bin/ beside plot/ and Run_Parameters/. Shared scheduling and current
workflow helpers have one owner so configured roots never diverge between entry
points.
"""
import argparse
import atexit
import csv
import gzip
import hashlib
import json
import math
import os
import re
import shlex
import stat
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

if __name__ == "__main__":
    sys.modules["orchestrate_doublet"] = sys.modules[__name__]

JOINT_DOUBLET_STAGE = "JOINT_DOUBLET"

JOINT_DOUBLET_ACTIONS = (
    "FULL", "STATUS", "TRIM", "PARTIAL_GATHER",
    "PARTIAL_GATHER_WORKER", "ANALYZE", "ANALYZE_WORKER",
    "VALIDATION_PREFLIGHT", "VALIDATE_EXISTING", "DERIVATIVE_RESCORE",
    "REPAIR_MOLECULE_SIDECARS", "DERIVATIVE_STATUS", "DERIVATIVE_RESUME",
    "VALIDATION_FINALIZE", "NO_RESCORE_REANALYSIS", "NO_RESCORE_STATUS",
    "TARGETED_BENCHMARK_LAUNCH", "TARGETED_BENCHMARK_STATUS",
    "TARGETED_BENCHMARK_RESUME", "TARGETED_REPROJECT",
    "TARGETED_LAUNCH", "TARGETED_STATUS", "TARGETED_RESUME")

JOINT_DOUBLET_TASK_FIELDS = (
    "library", "output_dir", "rna_barcodes", "rna_features", "rna_matrix",
    "rna_samples", "rna_assignments", "rna_diagnostics", "rna_runner_ups",
    "rna_pileup_sites", "rna_pileup_observations", "atac_fragments",
    "atac_bam", "atac_samples", "atac_assignments", "atac_diagnostics",
    "atac_runner_ups", "reconciled_assignments", "reconciled_cells",
    "technical_candidates", "ploidy_calls", "ambient_rates",
    "ambient_profile", "pool_combinations", "atac_pileup_prefix",
    "rna_manifest", "atac_manifest", "rna_scores", "atac_scores",
)



def _joint_doublet_runtime_block(modules, commands, python_imports=""):
    """Return the exact module and executable audit required by cluster policy."""
    lines = ["module purge"]
    lines.extend(f"module load {module}" for module in modules)
    lines.append("module list 2>&1")
    lines.extend(f"command -v {command}" for command in commands)
    if python_imports:
        lines.append(
            "python3 -c " + shlex.quote(f"import {python_imports}"))
    return "\n".join(lines)


def _joint_doublet_task_records(args, lib_nums, output_root):
    records = []
    for lib_num in lib_nums:
        library = f"lib{lib_num}"
        output_dir = os.path.join(output_root, library)
        rna_prefix = core.get_demux_prefix(lib_num)
        atac_prefix = core.get_atac_demux_prefix(lib_num, args)
        ambient_prefix = core.get_contam_prefix(
            lib_num, args.joint_doublet_ambient_condition,
            args.joint_doublet_ambient_assignment_source)
        atac_pileup_prefix = os.path.join(
            output_dir, f"{library}.atac_joint_pileup_v2")
        records.append({
            "library": library,
            "output_dir": output_dir,
            "rna_barcodes": core.get_filtered_barcodes(lib_num),
            "rna_features": core.get_filtered_features(lib_num),
            "rna_matrix": core.get_filtered_matrix(lib_num),
            "rna_samples": rna_prefix + ".samples",
            "rna_assignments": rna_prefix + ".assignments",
            "rna_diagnostics": rna_prefix + ".diagnostics.gz",
            "rna_runner_ups": rna_prefix + ".runner_ups.gz",
            "rna_pileup_sites": rna_prefix + ".pileup_sites.tsv.gz",
            "rna_pileup_observations": rna_prefix + ".pileup_obs.tsv.gz",
            "atac_fragments": os.path.join(
                os.path.abspath(args.atac_demux_atac_root),
                f"{core.ATAC_LIB_PREFIX}{lib_num}",
                "atac_fragments.tsv.gz"),
            "atac_bam": core.get_atac_demux_bam(lib_num, args),
            "atac_samples": atac_prefix + ".samples",
            "atac_assignments": atac_prefix + ".assignments",
            "atac_diagnostics": atac_prefix + ".diagnostics.gz",
            "atac_runner_ups": atac_prefix + ".runner_ups.gz",
            "reconciled_assignments": os.path.join(
                os.path.abspath(args.identity_reconciliation_root),
                "final_assignments", f"{library}.reconciled.assignments"),
            "reconciled_cells": os.path.join(
                os.path.abspath(args.identity_reconciliation_root),
                "decisions", f"{library}.reconciled_cells.tsv.gz"),
            "technical_candidates": os.path.join(
                os.path.abspath(args.identity_reconciliation_root),
                "candidates", f"{library}.technical_multiplet_candidates.tsv.gz"),
            "ploidy_calls": core.get_ploidy_calls_path(lib_num),
            "ambient_rates": ambient_prefix + ".contam_rate",
            "ambient_profile": ambient_prefix + ".contam_prof",
            "pool_combinations": os.path.abspath(core.EXPECTED_POOL_METADATA),
            "atac_pileup_prefix": atac_pileup_prefix,
            "rna_manifest": os.path.join(
                output_dir, f"{library}.rna_joint_manifest.tsv.gz"),
            "atac_manifest": os.path.join(
                output_dir, f"{library}.atac_joint_manifest.tsv.gz"),
            "rna_scores": os.path.join(
                output_dir, f"{library}.rna_joint_scores.tsv.gz"),
            "atac_scores": os.path.join(
                output_dir, f"{library}.atac_joint_scores.tsv.gz"),
        })
    return records


def _joint_doublet_write_task_manifest(path, records):
    lines = ["\t".join(JOINT_DOUBLET_TASK_FIELDS)]
    for record in records:
        values = [str(record[field]) for field in JOINT_DOUBLET_TASK_FIELDS]
        if any("\t" in value or "\n" in value for value in values):
            raise ValueError("joint-doublet task paths cannot contain tabs/newlines")
        lines.append("\t".join(values))
    return core._write_if_changed(path, "\n".join(lines) + "\n")


def _joint_doublet_task_loader(task_manifest):
    variables = " ".join(JOINT_DOUBLET_TASK_FIELDS)
    return f'''TASK_MANIFEST={shlex.quote(task_manifest)}
TASK_LINE="$(awk -v task="$SLURM_ARRAY_TASK_ID" 'NR == task + 2 {{print; exit}}' "$TASK_MANIFEST")"
if [[ -z "$TASK_LINE" ]]; then
    echo "ERROR: no task row for SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID" >&2
    exit 1
fi
IFS=$'\\t' read -r {variables} <<< "$TASK_LINE"
'''


def _joint_doublet_array_header(
        name, log_dir, task_count, cpus, memory, duration, partition):
    return f'''#!/bin/bash
#SBATCH --job-name={name}
#SBATCH --output={log_dir}/{name}_%A_%a.out
#SBATCH --error={log_dir}/{name}_%A_%a.err
#SBATCH --array=0-{task_count - 1}
#SBATCH --time={duration}
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={memory}
#SBATCH --partition={partition}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
'''


def _joint_doublet_write_script(path, content):
    core._write_if_changed(path, content)
    os.chmod(path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return path


def _joint_doublet_render_scripts(args, records, output_root, task_manifest):
    script_dir = os.path.join(output_root, "slurm_scripts")
    log_dir = os.path.join(output_root, "logs")
    os.makedirs(script_dir, exist_ok=True)
    os.makedirs(log_dir, exist_ok=True)
    helper = os.path.join(core.SOFTWARE_BIN, "identity_reconciliation.py")
    scorer = os.path.join(core.SOFTWARE_BIN, "tetra_score_calls")
    demux = os.path.join(core.SOFTWARE_BIN, "demux_parallel")
    task_count = len(records)
    loader = _joint_doublet_task_loader(task_manifest)

    prepare_name = "joint_doublet_prepare"
    prepare = _joint_doublet_array_header(
        prepare_name, log_dir, task_count, args.joint_doublet_prepare_cpus,
        args.joint_doublet_prepare_memory, args.joint_doublet_time,
        args.joint_doublet_partition)
    prepare += _joint_doublet_runtime_block(
        ("miniforge/3", "genomics-base/latest"),
        ("python3", "awk", "mkdir"),
        "argparse,bisect,csv,gzip,math,statistics") + "\n"
    prepare += loader
    prepare += f'''
for required in "$rna_barcodes" "$rna_features" "$rna_matrix" \\
    "$rna_samples" "$rna_assignments" "$rna_diagnostics" \\
    "$rna_pileup_sites" "$rna_pileup_observations" "$atac_fragments" \\
    "$reconciled_assignments" "$reconciled_cells" "$pool_combinations" \\
    {shlex.quote(helper)}; do
    if [[ ! -s "$required" ]]; then
        echo "ERROR: required JOINT_DOUBLET input missing or empty: $required" >&2
        exit 1
    fi
done
mkdir -p "$output_dir"
python3 {shlex.quote(helper)} joint-prepare \\
    --library "$library" \\
    --rna-barcodes "$rna_barcodes" \\
    --rna-features "$rna_features" \\
    --rna-matrix "$rna_matrix" \\
    --rna-samples "$rna_samples" \\
    --rna-assignments "$rna_assignments" \\
    --rna-diagnostics "$rna_diagnostics" \\
    --rna-runner-ups "$rna_runner_ups" \\
    --atac-fragments "$atac_fragments" \\
    --atac-samples "$atac_samples" \\
    --atac-assignments "$atac_assignments" \\
    --atac-diagnostics "$atac_diagnostics" \\
    --atac-runner-ups "$atac_runner_ups" \\
    --reconciled-assignments "$reconciled_assignments" \\
    --reconciled-cells "$reconciled_cells" \\
    --technical-candidates "$technical_candidates" \\
    --ploidy-calls "$ploidy_calls" \\
    --ambient-rates "$ambient_rates" \\
    --ambient-profile "$ambient_profile" \\
    --pool-combinations "$pool_combinations" \\
    --max-runner-ups {args.joint_doublet_max_runner_ups} \\
    --uncertain-llr {args.joint_doublet_uncertain_llr:.17g} \\
    --output-dir "$output_dir"
test -s "$output_dir/${{library}}.cell_ledger.tsv.gz"
test -s "$rna_manifest"
test -s "$atac_manifest"
test -s "$output_dir/${{library}}.atac_union_barcodes.tsv"
'''

    pileup_name = "joint_doublet_atac_pileup"
    pileup = _joint_doublet_array_header(
        pileup_name, log_dir, task_count, args.joint_doublet_atac_cpus,
        args.joint_doublet_atac_memory, args.joint_doublet_time,
        args.joint_doublet_partition)
    pileup += _joint_doublet_runtime_block(
        ("htslib/1.20", "cellbouncer/dev"),
        ("demux_parallel", "awk")) + "\n"
    pileup += loader
    pileup += f'''
ATAC_PANEL={shlex.quote(os.path.abspath(args.joint_doublet_atac_vcf))}
ATAC_WHITELIST="$output_dir/${{library}}.atac_union_barcodes.tsv"
if [[ ! -s "$atac_bam" || ! -s "${{atac_bam}}.bai" || \\
      ! -s "$ATAC_PANEL" || ! -s "${{ATAC_PANEL}}.csi" ]]; then
    echo "ATAC pileup inputs unavailable for $library; preserving ATAC as missing evidence"
    exit 0
fi
test -s "$ATAC_WHITELIST"
'''
    if not args.force:
        pileup += '''if [[ -s "${atac_pileup_prefix}.pileup_sites.tsv.gz" &&
      -s "${atac_pileup_prefix}.pileup_obs.tsv.gz" &&
      -s "${atac_pileup_prefix}.samples" ]]; then
    echo "ATAC joint pileup already complete for $library"
    exit 0
fi
'''
    pileup += f'''{shlex.quote(demux)} \\
    -b "$atac_bam" \\
    -o "$atac_pileup_prefix" \\
    -v "$ATAC_PANEL" \\
    --barcodes "$ATAC_WHITELIST" \\
    --qual {args.atac_demux_variant_qual} \\
    --error_ref {args.atac_demux_error_ref:.17g} \\
    --error_alt {args.atac_demux_error_alt:.17g} \\
    --error_sigma {args.atac_demux_error_sigma:.17g} \\
    --min-mapq {args.atac_demux_min_mapq} \\
    --exclude-flags 0x{args.atac_demux_exclude_flags:X} \\
    --disable_conditional \\
    --skip_assignment \\
    --force_recount \\
    --threads {args.joint_doublet_atac_threads} \\
    --dump_pileup "$atac_pileup_prefix"
test -s "${{atac_pileup_prefix}}.samples"
test -s "${{atac_pileup_prefix}}.pileup_sites.tsv.gz"
test -s "${{atac_pileup_prefix}}.pileup_obs.tsv.gz"
'''

    rna_name = "joint_doublet_rna_score"
    rna = _joint_doublet_array_header(
        rna_name, log_dir, task_count, args.joint_doublet_score_cpus,
        args.joint_doublet_score_memory, args.joint_doublet_time,
        args.joint_doublet_partition)
    rna += _joint_doublet_runtime_block(
        ("htslib/1.20", "cellbouncer/dev"),
        ("tetra_score_calls", "awk")) + "\n"
    rna += loader
    if not args.force:
        rna += '''if [[ -s "$rna_scores" ]]; then
    echo "RNA joint scores already complete for $library"
    exit 0
fi
'''
    rna += f'''
for required in "$rna_samples" "$rna_manifest" "$rna_pileup_sites" \\
    "$rna_pileup_observations" {shlex.quote(scorer)}; do
    test -s "$required"
done
TEMP_ROOT="${{SLURM_TMPDIR:-/tmp}}"
{shlex.quote(scorer)} \\
    --joint-doublet-output "$rna_scores" \\
    --joint-doublet-manifest "$rna_manifest" \\
    --joint-doublet-temp-dir "$TEMP_ROOT" \\
    --samples "$rna_samples" \\
    --pileup-sites "$rna_pileup_sites" \\
    --pileup-observations "$rna_pileup_observations" \\
    --libname "$library" \\
    --modality RNA \\
    --error_ref {args.joint_doublet_rna_error_ref:.17g} \\
    --error_alt {args.joint_doublet_rna_error_alt:.17g} \\
    --min_evidence {args.joint_doublet_min_evidence} \\
    --max-second-fraction {args.joint_doublet_max_second_fraction:.17g} \\
    --joint-folds {args.joint_doublet_folds} \\
    --threads {args.joint_doublet_score_cpus}
test -s "$rna_scores"
'''

    atac_name = "joint_doublet_atac_score"
    atac = _joint_doublet_array_header(
        atac_name, log_dir, task_count, args.joint_doublet_score_cpus,
        args.joint_doublet_score_memory, args.joint_doublet_time,
        args.joint_doublet_partition)
    atac += _joint_doublet_runtime_block(
        ("htslib/1.20", "cellbouncer/dev"),
        ("tetra_score_calls", "awk")) + "\n"
    atac += loader
    atac += f'''
if [[ ! -s "${{atac_pileup_prefix}}.samples" || \\
      ! -s "${{atac_pileup_prefix}}.pileup_sites.tsv.gz" || \\
      ! -s "${{atac_pileup_prefix}}.pileup_obs.tsv.gz" ]]; then
    echo "ATAC joint evidence unavailable for $library; aggregate will retain missing modality"
    exit 0
fi
test -s "$atac_manifest"
TEMP_ROOT="${{SLURM_TMPDIR:-/tmp}}"
{shlex.quote(scorer)} \\
    --joint-doublet-output "$atac_scores" \\
    --joint-doublet-manifest "$atac_manifest" \\
    --joint-doublet-temp-dir "$TEMP_ROOT" \\
    --samples "${{atac_pileup_prefix}}.samples" \\
    --pileup-sites "${{atac_pileup_prefix}}.pileup_sites.tsv.gz" \\
    --pileup-observations "${{atac_pileup_prefix}}.pileup_obs.tsv.gz" \\
    --libname "$library" \\
    --modality ATAC \\
    --error_ref {args.joint_doublet_atac_error_ref:.17g} \\
    --error_alt {args.joint_doublet_atac_error_alt:.17g} \\
    --min_evidence {args.joint_doublet_min_evidence} \\
    --max-second-fraction {args.joint_doublet_max_second_fraction:.17g} \\
    --joint-folds {args.joint_doublet_folds} \\
    --threads {args.joint_doublet_score_cpus}
test -s "$atac_scores"
'''

    gather_name = "joint_doublet_gather"
    aggregate_root = os.path.join(output_root, "aggregate")
    library_args = " ".join(shlex.quote(record["library"]) for record in records)
    gather = f'''#!/bin/bash
#SBATCH --job-name={gather_name}
#SBATCH --output={log_dir}/{gather_name}_%j.out
#SBATCH --error={log_dir}/{gather_name}_%j.err
#SBATCH --time={args.joint_doublet_time}
#SBATCH --cpus-per-task={args.joint_doublet_gather_cpus}
#SBATCH --mem={args.joint_doublet_gather_memory}
#SBATCH --partition={args.joint_doublet_partition}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{_joint_doublet_runtime_block(
    ("miniforge/3", "genomics-base/latest"), ("python3", "mkdir"),
    "argparse,bisect,csv,gzip,math,statistics")}
test -s {shlex.quote(helper)}
mkdir -p {shlex.quote(aggregate_root)}
python3 {shlex.quote(helper)} joint-aggregate \\
    --input-root {shlex.quote(output_root)} \\
    --output-root {shlex.quote(aggregate_root)} \\
    --libraries {library_args} \\
    --calibration-library lib{args.joint_doublet_calibration_library}
test -s {shlex.quote(os.path.join(aggregate_root, 'joint_doublet_cell_ledger.tsv.gz'))}
test -s {shlex.quote(os.path.join(aggregate_root, 'joint_doublet_candidate_scores.tsv.gz'))}
test -s {shlex.quote(os.path.join(aggregate_root, 'joint_doublet_library_summary.tsv'))}
test -s {shlex.quote(os.path.join(aggregate_root, f'library{args.joint_doublet_calibration_library}_calibration.tsv'))}
'''

    paths = {
        "prepare": os.path.join(script_dir, prepare_name + ".sbatch"),
        "atac_pileup": os.path.join(script_dir, pileup_name + ".sbatch"),
        "rna_score": os.path.join(script_dir, rna_name + ".sbatch"),
        "atac_score": os.path.join(script_dir, atac_name + ".sbatch"),
        "gather": os.path.join(script_dir, gather_name + ".sbatch"),
    }
    _joint_doublet_write_script(paths["prepare"], prepare)
    _joint_doublet_write_script(paths["atac_pileup"], pileup)
    _joint_doublet_write_script(paths["rna_score"], rna)
    _joint_doublet_write_script(paths["atac_score"], atac)
    _joint_doublet_write_script(paths["gather"], gather)
    return paths


def _joint_doublet_submit(script_path, output_root, dependency=""):
    command = ["sbatch", "--parsable", f"--chdir={output_root}"]
    if dependency:
        command.append(f"--dependency={dependency}")
    command.append(script_path)
    last_detail = ""
    for attempt in (1, 2):
        try:
            result = subprocess.run(
                command, capture_output=True, text=True, check=False)
        except OSError as exc:
            result = None
            last_detail = str(exc)
        if result is not None and result.returncode == 0:
            job_id = result.stdout.strip().split(";", 1)[0]
            if job_id.isdigit():
                return job_id
            last_detail = f"unexpected sbatch response: {result.stdout.strip()!r}"
        elif result is not None:
            last_detail = result.stderr.strip() or result.stdout.strip()
        if attempt == 1:
            print(f"  WARNING: sbatch attempt 1 failed: {last_detail}; retrying")
    raise RuntimeError(f"sbatch did not submit {script_path}: {last_detail}")


def _joint_doublet_read_task_manifest(path):
    """Load the deployed task manifest; its row order owns array indexing."""
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        raise ValueError(f"missing JOINT_DOUBLET task manifest: {path}")
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [field for field in JOINT_DOUBLET_TASK_FIELDS
                   if field not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(
                "JOINT_DOUBLET task manifest lacks fields: "
                + ", ".join(missing))
        rows = []
        for task_index, row in enumerate(reader):
            record = dict(row)
            record["_task_index"] = task_index
            rows.append(record)
        return rows


def _joint_doublet_job_record_path(output_root):
    return os.path.join(output_root, "joint_doublet_active_jobs.json")


def _joint_doublet_valid_job_id(value, label):
    if value in (None, ""):
        return None
    value = str(value).strip()
    if not value.isdigit():
        raise ValueError(f"{label} must be a numeric SLURM array/job id")
    return value


def _joint_doublet_resolve_job_ids(args, output_root):
    """Resolve explicit current-run ids first, then the saved run record."""
    explicit = {
        "rna_score": args.joint_doublet_rna_score_job_id,
        "atac_score": args.joint_doublet_atac_score_job_id,
        "gather": args.joint_doublet_gather_job_id,
    }
    saved = {}
    record_path = _joint_doublet_job_record_path(output_root)
    if os.path.isfile(record_path):
        try:
            with open(record_path) as handle:
                payload = json.load(handle)
            saved = payload.get("jobs", {})
        except (OSError, ValueError, TypeError) as exc:
            print(f"  WARNING: could not read {record_path}: {exc}")
    resolved = {}
    for key, label in (
            ("rna_score", "--joint-doublet-rna-score-job-id"),
            ("atac_score", "--joint-doublet-atac-score-job-id"),
            ("gather", "--joint-doublet-gather-job-id")):
        resolved[key] = _joint_doublet_valid_job_id(
            explicit.get(key) or saved.get(key), label)
    return resolved


def _joint_doublet_write_job_record(output_root, jobs, action):
    retained = {
        key: str(value) for key, value in jobs.items()
        if value not in (None, "")
    }
    payload = {
        "schema_version": "joint_doublet_active_jobs_v1",
        "orchestrator_release": core.ORCHESTRATOR_RELEASE,
        "updated_utc": datetime.now(timezone.utc).strftime(
            "%Y-%m-%dT%H:%M:%SZ"),
        "last_action": action,
        "jobs": retained,
    }
    core._write_if_changed(
        _joint_doublet_job_record_path(output_root),
        json.dumps(payload, indent=2, sort_keys=True) + "\n")


def _joint_doublet_elapsed_seconds(value):
    """Parse SLURM elapsed values MM:SS, HH:MM:SS, or D-HH:MM:SS."""
    value = str(value).strip()
    days = 0
    if "-" in value:
        day_text, value = value.split("-", 1)
        days = int(day_text)
    parts = [int(part) for part in value.split(":")]
    if len(parts) == 3:
        hours, minutes, seconds = parts
    elif len(parts) == 2:
        hours = 0
        minutes, seconds = parts
    else:
        raise ValueError(f"unrecognized SLURM elapsed value: {value!r}")
    return days * 86400 + hours * 3600 + minutes * 60 + seconds


def _joint_doublet_sacct_states(job_ids):
    """Return {(base_job_id, array_index): (state, elapsed)}."""
    requested = sorted({str(value) for value in job_ids if value})
    if not requested:
        return {}
    command = [
        "sacct", "-n", "-P", "-j", ",".join(requested),
        "-o", "JobID,State,Elapsed"]
    result = subprocess.run(
        command, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(
            "sacct failed: " + (result.stderr.strip() or result.stdout.strip()))
    states = {}
    requested_set = set(requested)
    for line in result.stdout.splitlines():
        fields = line.split("|")
        if len(fields) < 3:
            continue
        match = re.fullmatch(r"([0-9]+)_([0-9]+)", fields[0].strip())
        if not match or match.group(1) not in requested_set:
            continue
        state = fields[1].strip().split()[0].rstrip("+")
        states[(match.group(1), int(match.group(2)))] = (
            state, fields[2].strip())
    return states


def _joint_doublet_squeue_tasks(job_id):
    """Return active array elements as (job_id, index, state, elapsed)."""
    result = subprocess.run(
        ["squeue", "-h", "-r", "-j", str(job_id),
         "-o", "%i|%T|%M"],
        capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(
            "squeue failed: " + (result.stderr.strip() or result.stdout.strip()))
    rows = []
    for line in result.stdout.splitlines():
        fields = line.split("|")
        if len(fields) != 3:
            continue
        task_id = fields[0].strip()
        match = re.fullmatch(re.escape(str(job_id)) + r"_([0-9]+)", task_id)
        if match:
            rows.append((task_id, int(match.group(1)),
                         fields[1].strip(), fields[2].strip()))
    return rows


def _joint_doublet_job_active(job_id):
    if not job_id:
        return False
    result = subprocess.run(
        ["squeue", "-h", "-j", str(job_id), "-o", "%i"],
        capture_output=True, text=True, check=False)
    return result.returncode == 0 and bool(result.stdout.strip())


def _joint_doublet_existing_records(output_root, lib_nums):
    manifest = os.path.join(output_root, "joint_doublet_tasks.tsv")
    records = _joint_doublet_read_task_manifest(manifest)
    selected = {f"lib{value}" for value in lib_nums}
    return [record for record in records if record["library"] in selected]


def _joint_doublet_status(args, records, output_root, jobs):
    score_jobs = [jobs.get("rna_score"), jobs.get("atac_score")]
    states = _joint_doublet_sacct_states(score_jobs)
    rna_complete = []
    atac_complete = []
    paired_complete = []
    print("library\tRNA_job\tRNA_file\tATAC_job\tATAC_file\tpaired_complete")
    for record in records:
        task_index = record["_task_index"]
        rna_state = states.get(
            (jobs.get("rna_score"), task_index), ("UNKNOWN", ""))[0]
        atac_state = states.get(
            (jobs.get("atac_score"), task_index), ("UNKNOWN", ""))[0]
        rna_file = os.path.isfile(record["rna_scores"]) and os.path.getsize(
            record["rna_scores"]) > 0
        atac_file = os.path.isfile(record["atac_scores"]) and os.path.getsize(
            record["atac_scores"]) > 0
        rna_ready = rna_state == "COMPLETED" and rna_file
        atac_ready = atac_state == "COMPLETED" and atac_file
        paired = rna_ready and atac_ready
        library = record["library"]
        if rna_ready:
            rna_complete.append(library)
        if atac_ready:
            atac_complete.append(library)
        if paired:
            paired_complete.append(library)
        print(
            f"{library}\t{rna_state}\t{int(rna_file)}\t"
            f"{atac_state}\t{int(atac_file)}\t{int(paired)}")
    print()
    print("RNA_COMPLETE=" + ",".join(rna_complete))
    print("ATAC_COMPLETE=" + ",".join(atac_complete))
    print("PAIRED_COMPLETE=" + ",".join(paired_complete))
    calibration_name = f"lib{args.joint_doublet_calibration_library}"
    print("CALIBRATION_RNA_READY=" + str(calibration_name in rna_complete))
    print("CALIBRATION_ATAC_READY=" + str(calibration_name in atac_complete))
    _joint_doublet_write_job_record(output_root, jobs, "STATUS")
    return 0


def _joint_doublet_trim(args, records, output_root, jobs):
    if args.joint_doublet_min_running_hours < 0:
        raise ValueError("--joint-doublet-min-running-hours must be nonnegative")
    protected = set(args.joint_doublet_protected_libraries or []) | {25}
    threshold = args.joint_doublet_min_running_hours * 3600.0
    task_to_library = {
        record["_task_index"]: int(record["library"][3:])
        for record in records}
    modalities = (
        ("RNA", jobs.get("rna_score")),
        ("ATAC", jobs.get("atac_score")))
    if args.joint_doublet_trim_modality != "BOTH":
        modalities = tuple(
            item for item in modalities
            if item[0] == args.joint_doublet_trim_modality)
    to_cancel = []
    print("decision\tmodality\tlibrary\tjob_task\tstate\telapsed\treason")
    for modality, job_id in modalities:
        if not job_id:
            raise ValueError(
                f"{modality} trim requires its JOINT_DOUBLET score job id")
        for task_id, task_index, state, elapsed in _joint_doublet_squeue_tasks(job_id):
            library = task_to_library.get(task_index)
            if library is None:
                print(
                    f"KEEP\t{modality}\tUNKNOWN\t{task_id}\t{state}\t"
                    f"{elapsed}\tTASK_NOT_IN_MANIFEST")
                continue
            if library in protected:
                decision, reason = "KEEP", "PROTECTED_LIBRARY"
            elif state == "COMPLETING":
                decision, reason = "KEEP", "COMPLETING"
            elif state == "RUNNING":
                try:
                    old_enough = _joint_doublet_elapsed_seconds(elapsed) >= threshold
                except ValueError:
                    decision, reason = (
                        "KEEP", "UNPARSEABLE_ELAPSED_LEFT_ALONE")
                else:
                    if old_enough:
                        decision, reason = "KEEP", "AT_OR_ABOVE_THRESHOLD"
                    else:
                        decision, reason = "CANCEL", "BELOW_THRESHOLD"
            elif state in {"PENDING", "CONFIGURING"}:
                decision, reason = "CANCEL", "NOT_STARTED"
            else:
                decision, reason = "KEEP", "STATE_LEFT_ALONE"
            print(
                f"{decision}\t{modality}\tlib{library}\t{task_id}\t"
                f"{state}\t{elapsed}\t{reason}")
            if decision == "CANCEL":
                to_cancel.append(task_id)
    if not args.submit:
        print(f"Dry run: {len(to_cancel)} task(s) would be cancelled")
        return 0
    if to_cancel:
        result = subprocess.run(
            ["scancel"] + to_cancel,
            capture_output=True, text=True, check=False)
        if result.returncode != 0:
            raise RuntimeError(
                "scancel failed: "
                + (result.stderr.strip() or result.stdout.strip()))
        print(f"Cancelled {len(to_cancel)} JOINT_DOUBLET task(s)")
        gather_id = jobs.get("gather")
        if gather_id and _joint_doublet_job_active(gather_id):
            result = subprocess.run(
                ["scancel", gather_id],
                capture_output=True, text=True, check=False)
            if result.returncode == 0:
                print(f"Cancelled obsolete full gather {gather_id}")
            else:
                print(
                    f"  WARNING: could not cancel gather {gather_id}: "
                    + (result.stderr.strip() or result.stdout.strip()))
    _joint_doublet_write_job_record(output_root, jobs, "TRIM")
    return 0


def _joint_doublet_partial_worker(args, records, output_root, jobs):
    if not jobs.get("rna_score") or not jobs.get("atac_score"):
        raise ValueError(
            "PARTIAL_GATHER_WORKER requires RNA and ATAC score job ids")
    partial_root = os.path.abspath(args.joint_doublet_partial_output_root)
    os.makedirs(partial_root, exist_ok=True)
    states = _joint_doublet_sacct_states(
        [jobs["rna_score"], jobs["atac_score"]])
    selected = []
    status_lines = [
        "library\trna_state\trna_file\tatac_state\tatac_file\tselected"]
    for record in records:
        task_index = record["_task_index"]
        rna_state = states.get(
            (jobs["rna_score"], task_index), ("UNKNOWN", ""))[0]
        atac_state = states.get(
            (jobs["atac_score"], task_index), ("UNKNOWN", ""))[0]
        rna_file = os.path.isfile(record["rna_scores"]) and os.path.getsize(
            record["rna_scores"]) > 0
        atac_file = os.path.isfile(record["atac_scores"]) and os.path.getsize(
            record["atac_scores"]) > 0
        paired = (
            rna_state == "COMPLETED" and rna_file and
            atac_state == "COMPLETED" and atac_file)
        if paired:
            selected.append(record["library"])
        status_lines.append(
            f"{record['library']}\t{rna_state}\t{int(rna_file)}\t"
            f"{atac_state}\t{int(atac_file)}\t{int(paired)}")
    core._write_if_changed(
        os.path.join(partial_root, "partial_gather_selection.tsv"),
        "\n".join(status_lines) + "\n")
    calibration_name = f"lib{args.joint_doublet_calibration_library}"
    if calibration_name not in selected:
        raise ValueError(
            f"Library {args.joint_doublet_calibration_library} lacks completed "
            "RNA+ATAC scores; paired calibrated "
            "partial gather cannot run")
    if not selected:
        raise ValueError("no paired-complete JOINT_DOUBLET libraries found")
    helper = os.path.join(core.SOFTWARE_BIN, "identity_reconciliation.py")
    command = [
        sys.executable, helper, "joint-aggregate",
        "--input-root", output_root,
        "--output-root", partial_root,
        "--libraries"] + selected + [
            "--calibration-library", calibration_name]
    print("PARTIAL_GATHER_LIBRARIES=" + ",".join(selected))
    print("PARTIAL_GATHER_OUTPUT_ROOT=" + partial_root)
    result = subprocess.run(command, check=False)
    if result.returncode != 0:
        raise RuntimeError(
            f"joint-aggregate exited with status {result.returncode}")
    required = (
        "joint_doublet_cell_ledger.tsv.gz",
        "joint_doublet_candidate_scores.tsv.gz",
        "joint_doublet_library_summary.tsv",
        f"library{args.joint_doublet_calibration_library}_calibration.tsv")
    missing = [name for name in required
               if not os.path.isfile(os.path.join(partial_root, name)) or
               os.path.getsize(os.path.join(partial_root, name)) == 0]
    if missing:
        raise RuntimeError(
            "partial gather did not create: " + ", ".join(missing))
    print("PARTIAL_GATHER_COMPLETE")
    return 0


def _joint_doublet_partial_submit(args, records, output_root, jobs, lib_nums):
    if not jobs.get("rna_score") or not jobs.get("atac_score"):
        raise ValueError(
            "PARTIAL_GATHER requires --joint-doublet-rna-score-job-id and "
            "--joint-doublet-atac-score-job-id, or a saved active-job record")
    calibration_name = f"lib{args.joint_doublet_calibration_library}"
    calibration_record = next(
        (record for record in records if record["library"] == calibration_name),
        None)
    if calibration_record is None:
        raise ValueError(
            "PARTIAL_GATHER requires the selected calibration library in "
            "--libraries")
    calibration_index = calibration_record["_task_index"]
    calibration_states = _joint_doublet_sacct_states([jobs["atac_score"]])
    calibration_state = calibration_states.get(
        (jobs["atac_score"], calibration_index), ("UNKNOWN", ""))[0]
    calibration_file = calibration_record["atac_scores"]
    calibration_file_ready = (
        os.path.isfile(calibration_file) and os.path.getsize(calibration_file) > 0)
    calibration_task = f"{jobs['atac_score']}_{calibration_index}"
    active_states = {"PENDING", "CONFIGURING", "RUNNING", "COMPLETING"}
    if calibration_state == "COMPLETED":
        if not calibration_file_ready:
            raise ValueError(
                f"Calibration-library ATAC task {calibration_task} completed but its "
                f"score file is missing or empty: {calibration_file}")
        dependency = ""
        calibration_note = (
            f"already complete ({calibration_task}); submitting immediately")
    elif calibration_state in active_states:
        dependency = f"afterok:{calibration_task}"
        calibration_note = (
            f"active ({calibration_task}, {calibration_state}); waiting with "
            f"{dependency}")
    elif calibration_state == "UNKNOWN" and calibration_file_ready:
        dependency = ""
        calibration_note = (
            f"output already present; SLURM history unavailable for "
            f"{calibration_task}; submitting immediately")
    else:
        raise ValueError(
            f"Calibration-library ATAC calibration is not usable: task "
            f"{calibration_task} state={calibration_state}, "
            f"score_file_ready={int(calibration_file_ready)}, "
            f"score_file={calibration_file}")
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    partial_root = os.path.abspath(
        args.joint_doublet_partial_output_root or os.path.join(
            output_root, "partial_gathers", f"paired_{timestamp}"))
    script_dir = os.path.join(output_root, "slurm_scripts")
    log_dir = os.path.join(output_root, "logs")
    os.makedirs(script_dir, exist_ok=True)
    os.makedirs(log_dir, exist_ok=True)
    script_path = os.path.join(
        script_dir, f"joint_doublet_partial_gather_{timestamp}.sbatch")
    orchestrator = os.path.abspath(__file__)
    worker_command = [
        "python3", orchestrator,
        "--stage", JOINT_DOUBLET_STAGE,
        "--libraries"] + [str(value) for value in lib_nums] + [
        "--joint-doublet-action", "PARTIAL_GATHER_WORKER",
        "--joint-doublet-output-root", output_root,
        "--joint-doublet-partial-output-root", partial_root,
        "--joint-doublet-rna-score-job-id", jobs["rna_score"],
        "--joint-doublet-atac-score-job-id", jobs["atac_score"],
        "--analysis-output-root", os.path.abspath(args.analysis_output_root)]
    script = f'''#!/bin/bash
#SBATCH --job-name=joint_doublet_partial
#SBATCH --output={log_dir}/joint_doublet_partial_%j.out
#SBATCH --error={log_dir}/joint_doublet_partial_%j.err
#SBATCH --time={args.joint_doublet_time}
#SBATCH --cpus-per-task={args.joint_doublet_gather_cpus}
#SBATCH --mem={args.joint_doublet_gather_memory}
#SBATCH --partition={args.joint_doublet_partition}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{_joint_doublet_runtime_block(
    ("miniforge/3", "genomics-base/latest"), ("python3",),
    "argparse,bisect,csv,gzip,math,statistics")}
{" ".join(shlex.quote(value) for value in worker_command)}
'''
    _joint_doublet_write_script(script_path, script)
    print("JOINT_DOUBLET PARTIAL_GATHER")
    print("  Selection: paired-complete libraries at worker start")
    print(f"  Calibration status: {calibration_note}")
    print(f"  Calibration dependency: {dependency or 'none'}")
    print(f"  Partial output root: {partial_root}")
    print(f"  Script: {script_path}")
    if not args.submit:
        print("  Dry run: script rendered; no job submitted")
        return 0
    partial_job = _joint_doublet_submit(
        script_path, output_root, dependency)
    jobs = dict(jobs)
    jobs["partial_gather"] = partial_job
    _joint_doublet_write_job_record(output_root, jobs, "PARTIAL_GATHER")
    print(f"  Submitted partial_gather={partial_job}")
    return 0


def _joint_doublet_analysis_paths(args):
    gather_root = os.path.abspath(
        args.joint_doublet_partial_output_root or "")
    if not args.joint_doublet_partial_output_root:
        raise ValueError(
            "ANALYZE requires --joint-doublet-partial-output-root pointing "
            "to one completed gather")
    analysis_root = os.path.abspath(
        args.joint_doublet_analysis_output_root or os.path.join(
            gather_root, "post_gather_analysis"))
    return gather_root, analysis_root


def _joint_doublet_analysis_validate_inputs(gather_root, calibration_library):
    required = (
        "joint_doublet_cell_ledger.tsv.gz",
        "joint_doublet_candidate_scores.tsv.gz",
        "joint_doublet_library_summary.tsv",
        f"library{calibration_library}_calibration.tsv")
    missing = [
        os.path.join(gather_root, name) for name in required
        if not os.path.isfile(os.path.join(gather_root, name)) or
        os.path.getsize(os.path.join(gather_root, name)) == 0]
    if missing:
        raise ValueError(
            "ANALYZE gather is incomplete; missing or empty: "
            + ", ".join(missing))


def _joint_doublet_analysis_worker(args):
    gather_root, analysis_root = _joint_doublet_analysis_paths(args)
    _joint_doublet_analysis_validate_inputs(
        gather_root, args.joint_doublet_calibration_library)
    os.makedirs(analysis_root, exist_ok=True)
    helper = os.path.join(core.SOFTWARE_BIN, "identity_reconciliation.py")
    command = [
        sys.executable, helper, "joint-analyze",
        "--input-root", gather_root,
        "--output-root", analysis_root]
    print("JOINT_DOUBLET_ANALYSIS_INPUT_ROOT=" + gather_root)
    print("JOINT_DOUBLET_ANALYSIS_OUTPUT_ROOT=" + analysis_root)
    result = subprocess.run(command, check=False)
    if result.returncode != 0:
        raise RuntimeError(
            f"joint-analyze exited with status {result.returncode}")
    required = (
        "JOINT_DOUBLET_ANALYSIS_COMPLETE",
        "joint_doublet_post_gather_report.md",
        "joint_doublet_library_diagnostics.tsv",
        "joint_doublet_cell_diagnostics.tsv.gz",
        "joint_doublet_candidate_status_summary.tsv",
        "joint_doublet_stratified_summary.tsv",
        "joint_doublet_ranked_review_cells.tsv.gz",
        "joint_doublet_analysis_manifest.json")
    missing = [name for name in required
               if not os.path.isfile(os.path.join(analysis_root, name)) or
               os.path.getsize(os.path.join(analysis_root, name)) == 0]
    if missing:
        raise RuntimeError(
            "post-gather analysis did not create: " + ", ".join(missing))
    print("JOINT_DOUBLET_ANALYSIS_COMPLETE")
    return 0


def _joint_doublet_analysis_submit(args, output_root, lib_nums):
    gather_root, analysis_root = _joint_doublet_analysis_paths(args)
    _joint_doublet_analysis_validate_inputs(
        gather_root, args.joint_doublet_calibration_library)
    script_dir = os.path.join(output_root, "slurm_scripts")
    log_dir = os.path.join(output_root, "logs")
    os.makedirs(script_dir, exist_ok=True)
    os.makedirs(log_dir, exist_ok=True)
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    script_path = os.path.join(
        script_dir, f"joint_doublet_analysis_{timestamp}.sbatch")
    orchestrator = os.path.abspath(__file__)
    worker_command = [
        "python3", orchestrator,
        "--stage", JOINT_DOUBLET_STAGE,
        "--libraries"] + [str(value) for value in lib_nums] + [
        "--joint-doublet-action", "ANALYZE_WORKER",
        "--joint-doublet-output-root", output_root,
        "--joint-doublet-partial-output-root", gather_root,
        "--joint-doublet-analysis-output-root", analysis_root,
        "--analysis-output-root", os.path.abspath(args.analysis_output_root)]
    script = f'''#!/bin/bash
#SBATCH --job-name=joint_doublet_analysis
#SBATCH --output={log_dir}/joint_doublet_analysis_%j.out
#SBATCH --error={log_dir}/joint_doublet_analysis_%j.err
#SBATCH --time={args.joint_doublet_time}
#SBATCH --cpus-per-task={args.joint_doublet_analysis_cpus}
#SBATCH --mem={args.joint_doublet_analysis_memory}
#SBATCH --partition={args.joint_doublet_partition}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{_joint_doublet_runtime_block(
    ("miniforge/3", "genomics-base/latest"), ("python3",),
    "argparse,bisect,csv,gzip,json,math,statistics")}
{" ".join(shlex.quote(value) for value in worker_command)}
'''
    _joint_doublet_write_script(script_path, script)
    print("JOINT_DOUBLET ANALYZE")
    print("  Mode: one-pass post-gather diagnostics; no BAM/fragment rescoring")
    print(f"  Gather input root: {gather_root}")
    print(f"  Analysis output root: {analysis_root}")
    print(f"  Script: {script_path}")
    if not args.submit:
        print("  Dry run: script rendered; no job submitted")
        return 0
    analysis_job = _joint_doublet_submit(script_path, output_root)
    print(f"  Submitted analysis={analysis_job}")
    return 0


def _joint_doublet_scheduler_resource_errors(args):
    errors = []
    for option in (
            "joint_doublet_prepare_cpus", "joint_doublet_atac_cpus",
            "joint_doublet_score_cpus", "joint_doublet_gather_cpus",
            "joint_doublet_analysis_cpus",
            "joint_doublet_validation_worker_cpus",
            "joint_doublet_repair_cpus", "joint_doublet_repair_threads"):
        if getattr(args, option) < 1 or getattr(args, option) > 256:
            errors.append("--" + option.replace("_", "-") +
                          " must be in [1,256]")
    if args.joint_doublet_repair_threads > args.joint_doublet_repair_cpus:
        errors.append(
            "--joint-doublet-repair-threads cannot exceed repair CPUs")
    for option in (
            "joint_doublet_prepare_memory", "joint_doublet_atac_memory",
            "joint_doublet_score_memory", "joint_doublet_gather_memory",
            "joint_doublet_analysis_memory",
            "joint_doublet_validation_worker_memory",
            "joint_doublet_repair_memory"):
        if not re.fullmatch(r"[1-9][0-9]*[KMGTP]", str(
                getattr(args, option)).upper()):
            errors.append("--" + option.replace("_", "-") +
                          " must be a Slurm memory token such as 128G")
    if not re.fullmatch(
            r"(?:[0-9]+-)?[0-9]{2}:[0-9]{2}:[0-9]{2}",
            args.joint_doublet_time):
        errors.append(
            "--joint-doublet-time must be a Slurm duration such as 7-00:00:00")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+",
                        args.joint_doublet_partition):
        errors.append("--joint-doublet-partition contains unsafe characters")
    return errors


def _joint_doublet_model_parameter_errors(args):
    errors = []
    if not 0 < args.joint_doublet_max_second_fraction <= 1:
        errors.append("--joint-doublet-max-second-fraction must be in (0,1]")
    if args.joint_doublet_min_evidence < 0:
        errors.append("--joint-doublet-min-evidence must be nonnegative")
    for label, ref_error, alt_error in (
            ("RNA", args.joint_doublet_rna_error_ref,
             args.joint_doublet_rna_error_alt),
            ("ATAC", args.joint_doublet_atac_error_ref,
             args.joint_doublet_atac_error_alt)):
        if (not 0 <= ref_error <= 1 or not 0 <= alt_error <= 1 or
                ref_error + alt_error >= 1):
            errors.append(
                f"JOINT_DOUBLET {label} errors must be in [0,1] and sum below 1")
    return errors


def _joint_doublet_option_errors(args):
    errors = (_joint_doublet_scheduler_resource_errors(args) +
              _joint_doublet_model_parameter_errors(args))
    for option, value in (
            ("--joint-doublet-output-root", args.joint_doublet_output_root),
            ("--joint-doublet-atac-vcf", args.joint_doublet_atac_vcf)):
        if not value or not os.path.isabs(value):
            errors.append(f"{option} must be an absolute path")
    if args.joint_doublet_atac_threads < 2:
        errors.append("--joint-doublet-atac-threads must be at least 2")
    if args.joint_doublet_atac_cpus < args.joint_doublet_atac_threads:
        errors.append(
            "--joint-doublet-atac-cpus must be at least --joint-doublet-atac-threads")
    if args.joint_doublet_folds < 2:
        errors.append("--joint-doublet-folds must be at least 2")
    if args.joint_doublet_max_runner_ups < 1:
        errors.append("--joint-doublet-max-runner-ups must be positive")
    return errors


def _joint_doublet_validation_action(args, lib_nums):
    """Invoke the validation control plane from one explicit tool root."""
    helper_root = os.path.abspath(
        args.joint_doublet_tool_bin_root or os.path.dirname(__file__))
    helper = os.path.join(helper_root, "joint_doublet_validation.py")
    if not os.path.isfile(helper):
        raise ValueError(
            "validation helper is absent from --joint-doublet-tool-bin-root: " + helper)
    action = args.joint_doublet_action
    mapped = {
        "VALIDATION_PREFLIGHT": "preflight",
        "VALIDATE_EXISTING": "run-stage",
        "DERIVATIVE_RESCORE": "run-stage",
        "REPAIR_MOLECULE_SIDECARS": "run-repair",
        "DERIVATIVE_STATUS": "status",
        "DERIVATIVE_RESUME": "resume",
        "VALIDATION_FINALIZE": "finalize-checkpoint",
        "NO_RESCORE_REANALYSIS": "no-rescore-reanalysis",
        "NO_RESCORE_STATUS": "no-rescore-status",
        "TARGETED_BENCHMARK_LAUNCH": "targeted-benchmark-launch",
        "TARGETED_BENCHMARK_STATUS": "targeted-benchmark-status",
        "TARGETED_BENCHMARK_RESUME": "targeted-benchmark-resume",
        "TARGETED_REPROJECT": "targeted-reproject",
        "TARGETED_LAUNCH": "targeted-launch",
        "TARGETED_STATUS": "targeted-status",
        "TARGETED_RESUME": "targeted-resume",
    }[action]
    command = [sys.executable, helper, mapped]
    targeted_mapped = {
        "targeted-benchmark-launch", "targeted-benchmark-status",
        "targeted-benchmark-resume", "targeted-reproject",
        "targeted-launch", "targeted-status", "targeted-resume",
    }
    if mapped not in {"no-rescore-reanalysis", "no-rescore-status"} | \
            targeted_mapped:
        command.extend([
            "--validation-root", os.path.abspath(
                args.joint_doublet_validation_root or "")])
    if mapped == "preflight":
        required = {
            "--joint-doublet-source-output-root":
                args.joint_doublet_source_output_root,
            "--joint-doublet-partial-output-root":
                args.joint_doublet_partial_output_root,
            "--joint-doublet-validation-root":
                args.joint_doublet_validation_root,
        }
        missing = [name for name, value in required.items()
                   if not value or not os.path.isabs(value)]
        if missing:
            raise ValueError("absolute paths required: " + ", ".join(missing))
        command.extend([
            "--libraries", *[str(value) for value in lib_nums],
            "--source-output-root", args.joint_doublet_source_output_root,
            "--partial-output-root", args.joint_doublet_partial_output_root,
            "--calibration-library", str(args.joint_doublet_calibration_library),
            "--evidence-mode", args.joint_doublet_evidence_mode,
        ])
        if args.joint_doublet_heldout_libraries:
            command.extend(["--heldout-libraries", *[
                str(value) for value in args.joint_doublet_heldout_libraries]])
        if args.joint_doublet_regression_libraries:
            command.extend(["--regression-libraries", *[
                str(value) for value in args.joint_doublet_regression_libraries]])
    elif mapped == "run-stage":
        required = {
            "--joint-doublet-source-output-root":
                args.joint_doublet_source_output_root,
            "--joint-doublet-output-root": args.joint_doublet_output_root,
            "--joint-doublet-validation-root":
                args.joint_doublet_validation_root,
            "--joint-doublet-tool-bin-root": args.joint_doublet_tool_bin_root,
        }
        if action == "VALIDATE_EXISTING":
            required["--joint-doublet-partial-output-root"] = \
                args.joint_doublet_partial_output_root
        missing = [name for name, value in required.items()
                   if not value or not os.path.isabs(value)]
        if missing:
            raise ValueError("absolute paths required: " + ", ".join(missing))
        command.extend([
            "--workflow-action", action,
            "--libraries", *[str(value) for value in lib_nums],
            "--source-output-root", args.joint_doublet_source_output_root,
            "--stage-root", args.joint_doublet_output_root,
            "--tool-bin-root", args.joint_doublet_tool_bin_root,
            "--calibration-library", str(args.joint_doublet_calibration_library),
            "--evidence-mode", args.joint_doublet_evidence_mode,
            "--score-cpus", str(args.joint_doublet_score_cpus),
            "--score-memory", args.joint_doublet_score_memory,
            "--score-max-concurrent", str(args.joint_doublet_score_max_concurrent),
            "--worker-cpus", str(args.joint_doublet_validation_worker_cpus),
            "--worker-memory", args.joint_doublet_validation_worker_memory,
            "--worker-max-concurrent",
                str(args.joint_doublet_validation_max_concurrent),
            "--gather-cpus", str(args.joint_doublet_gather_cpus),
            "--gather-memory", args.joint_doublet_gather_memory,
            "--analysis-cpus", str(args.joint_doublet_analysis_cpus),
            "--analysis-memory", args.joint_doublet_analysis_memory,
            "--time", args.joint_doublet_time,
            "--partition", args.joint_doublet_partition,
        ])
        if args.joint_doublet_partial_output_root:
            command.extend(["--partial-output-root",
                            args.joint_doublet_partial_output_root])
        if args.joint_doublet_heldout_libraries:
            command.extend(["--heldout-libraries", *map(
                str, args.joint_doublet_heldout_libraries)])
        if args.joint_doublet_regression_libraries:
            command.extend(["--regression-libraries", *map(
                str, args.joint_doublet_regression_libraries)])
        if args.joint_doublet_frozen_spec:
            command.extend(["--frozen-spec", args.joint_doublet_frozen_spec])
        if args.joint_doublet_temp_root:
            command.extend(["--temp-root", args.joint_doublet_temp_root])
        if args.submit:
            command.append("--submit")
    elif mapped == "run-repair":
        required = {
            "--joint-doublet-output-root": args.joint_doublet_output_root,
            "--joint-doublet-validation-root": args.joint_doublet_validation_root,
            "--joint-doublet-repair-plan": args.joint_doublet_repair_plan,
            "--joint-doublet-tool-bin-root": args.joint_doublet_tool_bin_root,
        }
        missing = [name for name, value in required.items()
                   if not value or not os.path.isabs(value)]
        if missing:
            raise ValueError("absolute paths required: " + ", ".join(missing))
        command.extend([
            "--libraries", *[str(value) for value in lib_nums],
            "--stage-root", args.joint_doublet_output_root,
            "--repair-plan", args.joint_doublet_repair_plan,
            "--tool-bin-root", args.joint_doublet_tool_bin_root,
            "--repair-cpus", str(args.joint_doublet_repair_cpus),
            "--repair-threads", str(args.joint_doublet_repair_threads),
            "--repair-memory", args.joint_doublet_repair_memory,
            "--repair-max-concurrent", str(args.joint_doublet_repair_max_concurrent),
            "--time", args.joint_doublet_time,
            "--partition", args.joint_doublet_partition,
        ])
        if args.joint_doublet_temp_root:
            command.extend(["--temp-root", args.joint_doublet_temp_root])
        if args.submit:
            command.append("--submit")
    elif mapped == "no-rescore-reanalysis":
        required = {
            "--joint-doublet-source-output-root":
                args.joint_doublet_source_output_root,
            "--joint-doublet-partial-output-root":
                args.joint_doublet_partial_output_root,
            "--joint-doublet-task-search-root":
                args.joint_doublet_task_search_root,
            "--joint-doublet-output-root": args.joint_doublet_output_root,
            "--joint-doublet-targeted-output-root":
                args.joint_doublet_targeted_output_root,
            "--joint-doublet-tool-bin-root": args.joint_doublet_tool_bin_root,
            "--joint-doublet-frozen-spec": args.joint_doublet_frozen_spec,
        }
        missing = [name for name, value in required.items()
                   if not value or not os.path.isabs(value)]
        if missing:
            raise ValueError("absolute paths required: " + ", ".join(missing))
        command.extend([
            "--workflow-action", action,
            "--libraries", *[str(value) for value in lib_nums],
            "--source-output-root", args.joint_doublet_source_output_root,
            "--partial-output-root", args.joint_doublet_partial_output_root,
            "--task-search-root", args.joint_doublet_task_search_root,
            "--stage-root", args.joint_doublet_output_root,
            "--targeted-output-root", args.joint_doublet_targeted_output_root,
            "--tool-bin-root", args.joint_doublet_tool_bin_root,
            "--frozen-spec", args.joint_doublet_frozen_spec,
            "--frozen-comparisons", args.joint_doublet_frozen_comparisons or args.joint_doublet_frozen_spec,
            "--targeted-input-manifest", args.joint_doublet_targeted_input_manifest or "",
            "--calibration-library", str(args.joint_doublet_calibration_library),
            "--evidence-mode", args.joint_doublet_evidence_mode,
            "--analysis-cpus", str(args.joint_doublet_analysis_cpus),
            "--analysis-memory", args.joint_doublet_analysis_memory,
            "--score-cpus", str(args.joint_doublet_score_cpus),
            "--score-memory", args.joint_doublet_score_memory,
            "--worker-cpus", str(args.joint_doublet_validation_worker_cpus),
            "--worker-memory", args.joint_doublet_validation_worker_memory,
            "--gather-cpus", str(args.joint_doublet_gather_cpus),
            "--gather-memory", args.joint_doublet_gather_memory,
            "--rna-error-ref", str(args.joint_doublet_rna_error_ref),
            "--rna-error-alt", str(args.joint_doublet_rna_error_alt),
            "--atac-error-ref", str(args.joint_doublet_atac_error_ref),
            "--atac-error-alt", str(args.joint_doublet_atac_error_alt),
            "--min-evidence", str(args.joint_doublet_min_evidence),
            "--max-second-fraction",
                str(args.joint_doublet_max_second_fraction),
            "--time", args.joint_doublet_time,
            "--partition", args.joint_doublet_partition,
        ])
        if args.submit:
            command.append("--submit")
    elif mapped == "no-rescore-status":
        if not args.joint_doublet_output_root or not os.path.isabs(
                args.joint_doublet_output_root):
            raise ValueError(
                "NO_RESCORE_STATUS requires absolute --joint-doublet-output-root")
        command.extend([
            "--stage-root", args.joint_doublet_output_root,
            "--calibration-library", "25",
        ])
    elif mapped in targeted_mapped:
        required = {
            "--joint-doublet-targeted-output-root":
                args.joint_doublet_targeted_output_root,
            "--joint-doublet-tool-bin-root": args.joint_doublet_tool_bin_root,
        }
        missing = [name for name, value in required.items()
                   if not value or not os.path.isabs(value)]
        if missing:
            raise ValueError("absolute paths required: " + ", ".join(missing))
        command.extend([
            "--targeted-output-root", args.joint_doublet_targeted_output_root,
            "--tool-bin-root", args.joint_doublet_tool_bin_root,
            "--calibration-library", "25",
        ])
        if mapped in {
                "targeted-benchmark-launch", "targeted-benchmark-resume",
                "targeted-launch", "targeted-resume"}:
            if not args.submit:
                raise ValueError(f"{action} requires explicit --submit")
            command.append("--submit")
        elif mapped == "targeted-reproject" and args.submit:
            raise ValueError("TARGETED_REPROJECT never accepts --submit")
    elif mapped in {"status", "resume"}:
        if not args.joint_doublet_validation_root or not os.path.isabs(
                args.joint_doublet_validation_root):
            raise ValueError("--joint-doublet-validation-root must be absolute")
        if args.joint_doublet_output_root:
            if not os.path.isabs(args.joint_doublet_output_root):
                raise ValueError("--joint-doublet-output-root must be absolute")
            command.extend(["--stage-root", args.joint_doublet_output_root])
        if mapped == "resume":
            if not args.joint_doublet_output_root:
                raise ValueError("DERIVATIVE_RESUME requires --joint-doublet-output-root")
            if args.submit:
                command.append("--submit")
    elif mapped == "finalize-checkpoint":
        if args.joint_doublet_frozen_spec:
            command.extend(["--frozen-spec", args.joint_doublet_frozen_spec])
    print("JOINT_DOUBLET " + action)
    print("  Validation helper: " + helper)
    print("  Command: " + " ".join(shlex.quote(value) for value in command))
    result = subprocess.run(command, check=False)
    return result.returncode


def run_joint_doublet(args, lib_nums):
    """Run or manage the all-library joint-doublet workflow."""
    # The pilot calibration design is frozen to Library 25.  Keep this check
    # before any action can resolve, stat, or open a project data path.
    if args.joint_doublet_calibration_library != 25:
        print("  ERROR: this joint-doublet pilot requires calibration Library 25")
        return 1
    action = args.joint_doublet_action
    validation_actions = {
        "VALIDATION_PREFLIGHT", "VALIDATE_EXISTING", "DERIVATIVE_RESCORE",
        "REPAIR_MOLECULE_SIDECARS", "DERIVATIVE_STATUS", "DERIVATIVE_RESUME",
        "VALIDATION_FINALIZE", "NO_RESCORE_REANALYSIS", "NO_RESCORE_STATUS",
        "TARGETED_BENCHMARK_LAUNCH", "TARGETED_BENCHMARK_STATUS",
        "TARGETED_BENCHMARK_RESUME", "TARGETED_REPROJECT",
        "TARGETED_LAUNCH", "TARGETED_STATUS", "TARGETED_RESUME",
    }
    if action in validation_actions:
        resource_errors = (_joint_doublet_scheduler_resource_errors(args) +
                           _joint_doublet_model_parameter_errors(args))
        if resource_errors:
            for error in resource_errors:
                print(f"  ERROR: {error}")
            return 1
        if args.joint_doublet_calibration_library not in lib_nums or \
                args.joint_doublet_calibration_library in {19, 35, 38}:
            print("  ERROR: calibration library must be requested and unprotected")
            return 1
        try:
            return _joint_doublet_validation_action(args, lib_nums)
        except (OSError, RuntimeError, ValueError) as exc:
            print(f"  ERROR: JOINT_DOUBLET {action} failed: {exc}")
            return 1
    output_root = os.path.abspath(
        args.joint_doublet_output_root or
        os.path.join(core.AGGREGATE_ROOT, "joint_doublet"))
    args.joint_doublet_output_root = output_root
    if action != "FULL":
        try:
            if action == "ANALYZE":
                return _joint_doublet_analysis_submit(
                    args, output_root, lib_nums)
            if action == "ANALYZE_WORKER":
                return _joint_doublet_analysis_worker(args)
            records = _joint_doublet_existing_records(
                output_root, lib_nums)
            if not records:
                raise ValueError(
                    "no selected libraries occur in the existing "
                    "JOINT_DOUBLET task manifest")
            jobs = _joint_doublet_resolve_job_ids(args, output_root)
            if action == "STATUS":
                return _joint_doublet_status(
                    args, records, output_root, jobs)
            if action == "TRIM":
                return _joint_doublet_trim(
                    args, records, output_root, jobs)
            if action == "PARTIAL_GATHER":
                if args.joint_doublet_calibration_library not in lib_nums:
                    raise ValueError(
                        "PARTIAL_GATHER requires the selected calibration "
                        "library in --libraries")
                return _joint_doublet_partial_submit(
                    args, records, output_root, jobs, lib_nums)
            if action == "PARTIAL_GATHER_WORKER":
                if not args.joint_doublet_partial_output_root:
                    raise ValueError(
                        "PARTIAL_GATHER_WORKER requires its managed output root")
                return _joint_doublet_partial_worker(
                    args, records, output_root, jobs)
            raise ValueError(f"unsupported JOINT_DOUBLET action: {action}")
        except (OSError, RuntimeError, ValueError) as exc:
            print(f"  ERROR: JOINT_DOUBLET {action} failed: {exc}")
            return 1

    if args.joint_doublet_calibration_library not in lib_nums:
        print("ERROR: JOINT_DOUBLET requires the selected calibration library")
        return 1
    errors = _joint_doublet_option_errors(args)
    if errors:
        for error in errors:
            print(f"  ERROR: {error}")
        return 1
    os.makedirs(output_root, exist_ok=True)
    records = _joint_doublet_task_records(args, lib_nums, output_root)
    for record in records:
        os.makedirs(record["output_dir"], exist_ok=True)
    task_manifest = _joint_doublet_write_task_manifest(
        os.path.join(output_root, "joint_doublet_tasks.tsv"), records)
    scripts = _joint_doublet_render_scripts(
        args, records, output_root, task_manifest)

    print("=" * 72)
    print("JOINT_DOUBLET")
    print(f"  Libraries: {' '.join(record['library'] for record in records)}")
    print(f"  Calibration: lib{args.joint_doublet_calibration_library} only")
    print("  Frozen evaluation: lib35 lib38")
    print("  Pathological holdout interpreted last: lib19")
    print(f"  Output root: {output_root}")
    print(f"  Task manifest: {task_manifest}")
    for name, path in scripts.items():
        print(f"  {name}: {path}")
    if not args.submit:
        print("  Dry run: scripts rendered; no jobs submitted")
        return 0
    try:
        prepare_id = _joint_doublet_submit(
            scripts["prepare"], output_root)
        pileup_id = _joint_doublet_submit(
            scripts["atac_pileup"], output_root,
            f"aftercorr:{prepare_id}")
        rna_id = _joint_doublet_submit(
            scripts["rna_score"], output_root,
            f"aftercorr:{prepare_id}")
        atac_id = _joint_doublet_submit(
            scripts["atac_score"], output_root,
            f"aftercorr:{pileup_id}")
        gather_id = _joint_doublet_submit(
            scripts["gather"], output_root,
            f"afterok:{rna_id}:{atac_id}")
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"  ERROR: JOINT_DOUBLET submission failed: {exc}")
        return 1
    print(
        "  Submitted: "
        f"prepare={prepare_id}, atac_pileup={pileup_id}, "
        f"rna_score={rna_id}, atac_score={atac_id}, gather={gather_id}")
    _joint_doublet_write_job_record(output_root, {
        "prepare": prepare_id,
        "atac_pileup": pileup_id,
        "rna_score": rna_id,
        "atac_score": atac_id,
        "gather": gather_id,
    }, "FULL")
    return 0


def add_arguments(parser):
    joint_group = parser.add_argument_group("all-library JOINT_DOUBLET")
    joint_group.add_argument(
        "--joint-doublet-output-root", default=core._run_default('joint_doublet_output_root'),
        help=("Absolute output root for per-library ledgers, RNA/ATAC scores, "
              "Library-25 calibration, and the ranked aggregate ledger. "
              "Default: <aggregate_library_analysis>/joint_doublet."))
    joint_group.add_argument("--joint-doublet-source-output-root", default=core._run_default('joint_doublet_source_output_root'))
    joint_group.add_argument("--joint-doublet-validation-root", default=core._run_default('joint_doublet_validation_root'))
    joint_group.add_argument(
        "--joint-doublet-task-search-root",
        default=core._run_default('joint_doublet_task_search_root'),
        help=("BeeGFS search root used only to recover already-completed "
              "per-library no-rescore inputs omitted from compact returns."))
    joint_group.add_argument(
        "--joint-doublet-targeted-output-root",
        default=(core._run_default('joint_doublet_targeted_output_root')),
        help=("Absolute destination for the rendered, unsubmitted targeted "
              "validation workload."))
    joint_group.add_argument(
        "--joint-doublet-tool-bin-root", default=core.SOFTWARE_BIN,
        help="One directory containing the matched orchestrator, helper, and scorer")
    joint_group.add_argument("--joint-doublet-calibration-library", type=int, default=core._run_default('joint_doublet_calibration_library'))
    joint_group.add_argument("--joint-doublet-heldout-libraries", nargs="+", type=int, default=core._run_default('joint_doublet_heldout_libraries'))
    joint_group.add_argument("--joint-doublet-regression-libraries", nargs="+", type=int, default=core._run_default('joint_doublet_regression_libraries'))
    joint_group.add_argument(
        "--joint-doublet-evidence-mode", choices=["SITE_AND_MOLECULE"],
        default=core._run_default('joint_doublet_evidence_mode'))
    joint_group.add_argument("--joint-doublet-frozen-spec", default=core._run_default('joint_doublet_frozen_spec'))
    joint_group.add_argument("--joint-doublet-targeted-input-manifest", default=core._run_default('joint_doublet_targeted_input_manifest'))
    joint_group.add_argument("--joint-doublet-frozen-comparisons", default=core._run_default('joint_doublet_frozen_comparisons'),
        help="Original target_cells_and_matched_comparisons.tsv; preserve the exact mappings")
    joint_group.add_argument("--joint-doublet-repair-plan", default=core._run_default('joint_doublet_repair_plan'))
    joint_group.add_argument("--joint-doublet-repair-cpus", type=int, default=core._run_default('joint_doublet_repair_cpus'))
    joint_group.add_argument("--joint-doublet-repair-threads", type=int, default=core._run_default('joint_doublet_repair_threads'))
    joint_group.add_argument("--joint-doublet-repair-memory", default=core._run_default('joint_doublet_repair_memory'))
    joint_group.add_argument("--joint-doublet-repair-max-concurrent", type=int, default=core._run_default('joint_doublet_repair_max_concurrent'))
    joint_group.add_argument("--joint-doublet-score-max-concurrent", type=int, default=core._run_default('joint_doublet_score_max_concurrent'))
    joint_group.add_argument("--joint-doublet-validation-worker-cpus", type=int, default=core._run_default('joint_doublet_validation_worker_cpus'))
    joint_group.add_argument("--joint-doublet-validation-worker-memory", default=core._run_default('joint_doublet_validation_worker_memory'))
    joint_group.add_argument("--joint-doublet-validation-max-concurrent", type=int, default=core._run_default('joint_doublet_validation_max_concurrent'))
    joint_group.add_argument("--joint-doublet-temp-root", default=core._run_default('joint_doublet_temp_root'))
    joint_group.add_argument(
        "--joint-doublet-action", type=str.upper,
        choices=JOINT_DOUBLET_ACTIONS, default=core._run_default('joint_doublet_action'),
        help=("FULL preserves the production fan-out. STATUS audits an "
              "existing run. TRIM dry-runs or submits a live elapsed-time "
              "cancellation policy. PARTIAL_GATHER submits one paired-only "
              "aggregate that waits for Library 25. ANALYZE performs "
              "streaming diagnostics on one completed gather without "
              "rescoring. WORKER actions are orchestrator-managed and not "
              "normally invoked directly."))
    joint_group.add_argument(
        "--joint-doublet-rna-score-job-id", default=core._run_default('joint_doublet_rna_score_job_id'),
        help=("Existing RNA score array id for STATUS, TRIM, or "
              "PARTIAL_GATHER. Saved automatically for newly submitted runs."))
    joint_group.add_argument(
        "--joint-doublet-atac-score-job-id", default=core._run_default('joint_doublet_atac_score_job_id'),
        help=("Existing ATAC score array id for STATUS, TRIM, or "
              "PARTIAL_GATHER. Saved automatically for newly submitted runs."))
    joint_group.add_argument(
        "--joint-doublet-gather-job-id", default=core._run_default('joint_doublet_gather_job_id'),
        help=("Existing full-gather id. TRIM cancels it after cancelling any "
              "array element because its afterok dependency is then obsolete."))
    joint_group.add_argument(
        "--joint-doublet-partial-output-root", default=core._run_default('joint_doublet_partial_output_root'),
        help=("Optional absolute output root for a managed paired partial "
              "gather. Default for PARTIAL_GATHER: "
              "<joint-root>/partial_gathers/paired_<UTC>. Required as the "
              "completed gather input for ANALYZE."))
    joint_group.add_argument(
        "--joint-doublet-analysis-output-root", default=core._run_default('joint_doublet_analysis_output_root'),
        help=("Optional output root for ANALYZE. Default: "
              "<joint-doublet-partial-output-root>/post_gather_analysis."))
    joint_group.add_argument(
        "--joint-doublet-trim-modality", type=str.upper,
        choices=["RNA", "ATAC", "BOTH"], default=core._run_default('joint_doublet_trim_modality'),
        help="Score array(s) managed by JOINT_DOUBLET --action TRIM")
    joint_group.add_argument(
        "--joint-doublet-min-running-hours", type=float, default=core._run_default('joint_doublet_min_running_hours'),
        help=("TRIM retains running tasks at or above this elapsed time and "
              "cancels shorter running and pending tasks. Default: 4."))
    joint_group.add_argument(
        "--joint-doublet-protected-libraries", nargs="+", type=int,
        default=core._run_default('joint_doublet_protected_libraries'),
        help=("Libraries TRIM must retain regardless of elapsed time. "
              "Library 25 is always protected."))
    joint_group.add_argument(
        "--joint-doublet-atac-vcf", default=core.DEFAULT_JOINT_DOUBLET_ATAC_VCF,
        help="Direct ATAC BCF used only for the independent joint pileup pass")
    joint_group.add_argument(
        "--joint-doublet-ambient-condition", default=core.REFINE_CONTAM_CONDITION,
        help="RNA contamination condition supplying optional rate/profile inputs")
    joint_group.add_argument(
        "--joint-doublet-ambient-assignment-source",
        choices=["demux", "reconciled"], default=core._run_default('joint_doublet_ambient_assignment_source'))
    joint_group.add_argument(
        "--joint-doublet-max-runner-ups", type=int, default=core._run_default('joint_doublet_max_runner_ups'))
    joint_group.add_argument(
        "--joint-doublet-uncertain-llr", type=float, default=core._run_default('joint_doublet_uncertain_llr'))
    joint_group.add_argument(
        "--joint-doublet-min-evidence", type=int, default=core._run_default('joint_doublet_min_evidence'))
    joint_group.add_argument(
        "--joint-doublet-max-second-fraction", type=float, default=core._run_default('joint_doublet_max_second_fraction'))
    joint_group.add_argument(
        "--joint-doublet-folds", type=int, default=core._run_default('joint_doublet_folds'))
    joint_group.add_argument(
        "--joint-doublet-rna-error-ref", type=float, default=core._run_default('joint_doublet_rna_error_ref'))
    joint_group.add_argument(
        "--joint-doublet-rna-error-alt", type=float, default=core._run_default('joint_doublet_rna_error_alt'))
    joint_group.add_argument(
        "--joint-doublet-atac-error-ref", type=float, default=core._run_default('joint_doublet_atac_error_ref'))
    joint_group.add_argument(
        "--joint-doublet-atac-error-alt", type=float, default=core._run_default('joint_doublet_atac_error_alt'))
    joint_group.add_argument(
        "--joint-doublet-atac-threads", type=int, default=core._run_default('joint_doublet_atac_threads'))
    joint_group.add_argument(
        "--joint-doublet-prepare-cpus", type=int, default=core._run_default('joint_doublet_prepare_cpus'))
    joint_group.add_argument(
        "--joint-doublet-atac-cpus", type=int, default=core._run_default('joint_doublet_atac_cpus'))
    joint_group.add_argument(
        "--joint-doublet-score-cpus", type=int, default=core._run_default('joint_doublet_score_cpus'))
    joint_group.add_argument(
        "--joint-doublet-gather-cpus", type=int, default=core._run_default('joint_doublet_gather_cpus'))
    joint_group.add_argument(
        "--joint-doublet-analysis-cpus", type=int, default=core._run_default('joint_doublet_analysis_cpus'),
        help=("CPUs for the single-pass gzip/TSV post-gather analysis. "
              "The parser is intentionally one-pass and one-core."))
    joint_group.add_argument(
        "--joint-doublet-prepare-memory", default=core._run_default('joint_doublet_prepare_memory'))
    joint_group.add_argument(
        "--joint-doublet-atac-memory", default=core._run_default('joint_doublet_atac_memory'))
    joint_group.add_argument(
        "--joint-doublet-score-memory", default=core._run_default('joint_doublet_score_memory'))
    joint_group.add_argument(
        "--joint-doublet-gather-memory", default=core._run_default('joint_doublet_gather_memory'))
    joint_group.add_argument(
        "--joint-doublet-analysis-memory", default=core._run_default('joint_doublet_analysis_memory'))
    joint_group.add_argument(
        "--joint-doublet-time", default=core._run_default('joint_doublet_time'))
    joint_group.add_argument(
        "--joint-doublet-partition", default=core.SLURM_PARTITION)


import orchestrate_tetraploid as core


def main():
    # Explicit --stage remains supported for generated worker re-entry.
    if not any(value == "--stage" or value.startswith("--stage=")
               for value in sys.argv[1:]):
        sys.argv[1:1] = ["--stage", JOINT_DOUBLET_STAGE]
    return core.main()


if __name__ == "__main__":
    sys.exit(main())
