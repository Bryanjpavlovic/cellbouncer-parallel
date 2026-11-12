#!/usr/bin/env python3
"""SLURM job builders for the current tetraploid workflow.

Implementation module for orchestrate_tetraploid.py. The public orchestrator
owns live run configuration and preserves the established command interface.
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

# Bound once by the public entry point. Reading that live module avoids stale
# copies of paths changed by configure_runtime_roots() and run().
core = None


def bind_context(context):
    global core
    core = context


def generate_vcf_daemon_holder_script(node, reference_bam, run_id, include_het):
    """Generate one node-pinned foreground VCF daemon holder.

    The holder owns run-scoped shm names, retains the daemon as its child, and
    stops it from an EXIT trap after the cleanup watcher plants TEARDOWN.
    """
    if not core.MANAGED_VCF_READY_FILE:
        raise RuntimeError("managed VCF ready-file path is not configured")
    state_dir = core.get_vcf_daemon_state_dir(run_id)
    log_dir = os.path.join(core.get_log_dir(), "vcf_daemon", run_id)
    script_dir = core.get_script_dir()
    os.makedirs(state_dir, exist_ok=True)
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    safe_node = core._vcf_daemon_safe_token(node)
    safe_run = core._vcf_daemon_safe_token(run_id)
    script_path = os.path.join(
        script_dir, f"vcf_daemon_holder_{safe_run}_{safe_node}.sbatch")
    daemon = os.path.join(core.SOFTWARE_BIN, "vcf_loader_daemon")
    base = core.SHARED_VCF["interindiv_20M"]
    main_seg = f"/dev/shm/{core.SHARED_VCF['interindiv_20M'].lstrip('/')}"
    het_seg = f"/dev/shm/{core.SHARED_VCF['interindiv_het_10M'].lstrip('/')}"
    species_seg = f"/dev/shm/{core.SHARED_VCF['species_20M'].lstrip('/')}"
    sentinel = os.path.join(state_dir, "TEARDOWN")
    node_state = os.path.join(state_dir, f"{safe_node}.holder.tsv")
    daemon_source_paths = [
        core.VCF_SOURCE_PATHS["interindiv_20M"],
        core.VCF_SOURCE_PATHS["species_20M"],
        reference_bam,
    ]
    daemon_segment_paths = [main_seg, species_seg]
    daemon_het_arg = ""
    het_description = "disabled"
    if include_het:
        daemon_source_paths.insert(1, core.VCF_SOURCE_PATHS["interindiv_het_10M"])
        daemon_segment_paths.insert(1, het_seg)
        daemon_het_arg = (
            f'    --het_vcf "{core.VCF_SOURCE_PATHS["interindiv_het_10M"]}" \\\n')
        het_description = core.VCF_SOURCE_PATHS["interindiv_het_10M"]
    quoted_daemon_sources = " ".join(
        f'"{path}"' for path in daemon_source_paths)
    quoted_daemon_segments = " ".join(
        f'"{path}"' for path in daemon_segment_paths)

    script = f'''#!/bin/bash
#SBATCH --job-name=tetvcf_{safe_run[-24:]}_{safe_node}
#SBATCH --output={log_dir}/holder_{safe_node}_%j.out
#SBATCH --error={log_dir}/holder_{safe_node}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_vcf_daemon_holder_script']['cpus']}
#SBATCH --mem={core.VCF_DAEMON_MEM_GB}G
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
#SBATCH --nodelist={node}
#SBATCH --chdir={core.AGGREGATE_ROOT}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}

DAEMON="{daemon}"
BASE="{base}"
READY="{core.MANAGED_VCF_READY_FILE}"
SENTINEL="{sentinel}"
NODE_STATE="{node_state}"
CHILD_PID=""
OWNS_SEGMENTS=0

stop_child() {{
    if [[ -n "${{CHILD_PID:-}}" ]] && kill -0 "$CHILD_PID" 2>/dev/null; then
        echo "Stopping owned VCF daemon child $CHILD_PID on $(hostname)" >&2
        kill "$CHILD_PID" 2>/dev/null || true
        for _ in $(seq 1 120); do
            kill -0 "$CHILD_PID" 2>/dev/null || break
            sleep 1
        done
        if kill -0 "$CHILD_PID" 2>/dev/null; then
            echo "Force-killing VCF daemon child $CHILD_PID after cleanup wait" >&2
            kill -9 "$CHILD_PID" 2>/dev/null || true
        fi
        wait "$CHILD_PID" 2>/dev/null || true
    fi
}}

cleanup() {{
    set +e
    if [[ "${{OWNS_SEGMENTS:-0}}" == "1" ]]; then
        stop_child
        if command -v timeout >/dev/null 2>&1; then
            timeout 30 "$DAEMON" --destroy --name "$BASE" >/dev/null 2>&1 || true
        else
            "$DAEMON" --destroy --name "$BASE" >/dev/null 2>&1 || true
        fi
        rm -f "$READY" "$NODE_STATE"
    fi
}}
trap cleanup EXIT
trap 'exit 143' TERM INT

echo "================================================================"
echo "MANAGED VCF DAEMON HOLDER"
echo "  Run: {run_id}"
echo "  Node: $(hostname)"
echo "  Base segment: $BASE"
echo "  Ready marker: $READY"
echo "  Main BCF: {core.VCF_SOURCE_PATHS['interindiv_20M']}"
echo "  HET BCF: {het_description}"
echo "  Species BCF: {core.VCF_SOURCE_PATHS['species_20M']}"
echo "  Reference BAM: {reference_bam}"
echo "================================================================"

for path in "$DAEMON" {quoted_daemon_sources}; do
    [[ -s "$path" ]] || {{ echo "ERROR: required daemon input missing or empty: $path" >&2; exit 1; }}
done
if [[ -f "$SENTINEL" ]]; then
    echo "Teardown was requested before this holder started; no VCF segments will be created"
    exit 0
fi
for path in {quoted_daemon_segments} "$READY"; do
    if [[ -e "$path" ]]; then
        echo "ERROR: run-scoped VCF artifact already exists before holder start: $path" >&2
        exit 1
    fi
done

OWNS_SEGMENTS=1
"$DAEMON" \
    --vcf "{core.VCF_SOURCE_PATHS['interindiv_20M']}" \
{daemon_het_arg}    --species_vcf "{core.VCF_SOURCE_PATHS['species_20M']}" \
    --bam "{reference_bam}" \
    --name "$BASE" \
    --qual 50 \
    --foreground \
    --ready-file "$READY" &
CHILD_PID=$!

DEADLINE=$(( $(date +%s) + {core.VCF_DAEMON_CREATE_WAIT_SECONDS} ))
while [[ ! -s "$READY" ]]; do
    if ! kill -0 "$CHILD_PID" 2>/dev/null; then
        echo "ERROR: vcf_loader_daemon child exited before readiness" >&2
        wait "$CHILD_PID" || true
        exit 1
    fi
    if [[ $(date +%s) -ge "$DEADLINE" ]]; then
        echo "ERROR: VCF daemon did not become ready within {core.VCF_DAEMON_CREATE_WAIT_SECONDS}s" >&2
        exit 1
    fi
    sleep 2
done

for path in {quoted_daemon_segments}; do
    [[ -s "$path" ]] || {{ echo "ERROR: readiness marker exists but segment is missing/empty: $path" >&2; exit 1; }}
done
printf 'node\t%s\nholder_jobid\t%s\ndaemon_pid\t%s\nready_file\t%s\n' \
    "$(hostname)" "$SLURM_JOB_ID" "$CHILD_PID" "$READY" > "${{NODE_STATE}}.tmp"
mv -f "${{NODE_STATE}}.tmp" "$NODE_STATE"
echo "VCF daemon is ready; holding until teardown sentinel: $SENTINEL"

while [[ ! -f "$SENTINEL" ]]; do
    if ! kill -0 "$CHILD_PID" 2>/dev/null; then
        echo "ERROR: owned VCF daemon child exited before teardown" >&2
        wait "$CHILD_PID" || true
        exit 1
    fi
    [[ -s "$READY" ]] || {{ echo "ERROR: VCF ready marker disappeared before teardown" >&2; exit 1; }}
    sleep 5
done

echo "Teardown sentinel observed; holder exiting and cleaning its run-scoped segments"
'''
    with open(script_path, "w") as handle:
        handle.write(script)
    os.chmod(script_path, 0o755)
    return script_path


def generate_vcf_daemon_cleanup_script(run_id, holder_job_ids, consumer_job_ids):
    """Generate a watcher that tears holders down after all consumers settle."""
    state_dir = core.get_vcf_daemon_state_dir(run_id)
    log_dir = os.path.join(core.get_log_dir(), "vcf_daemon", run_id)
    script_dir = core.get_script_dir()
    os.makedirs(state_dir, exist_ok=True)
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(
        script_dir, f"vcf_daemon_cleanup_{core._vcf_daemon_safe_token(run_id)}.sbatch")
    holders = " ".join(str(x) for x in holder_job_ids if str(x).isdigit())
    consumers = " ".join(str(x) for x in consumer_job_ids if str(x).isdigit())
    sentinel = os.path.join(state_dir, "TEARDOWN")
    script = f'''#!/bin/bash
#SBATCH --job-name=tetvcf_cleanup
#SBATCH --output={log_dir}/cleanup_%j.out
#SBATCH --error={log_dir}/cleanup_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_vcf_daemon_cleanup_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_vcf_daemon_cleanup_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
#SBATCH --chdir={core.AGGREGATE_ROOT}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}

HOLDERS=({holders})
CONSUMERS=({consumers})
SENTINEL="{sentinel}"
HOST_FAILED=0

job_live() {{
    local state
    state="$(squeue -h -j "$1" -o '%T' 2>/dev/null || true)"
    [[ "$state" =~ (PENDING|RUNNING|CONFIGURING|COMPLETING|RESIZING) ]]
}}

job_invalid_dependency() {{
    local reason
    reason="$(squeue -h -j "$1" -o '%r' 2>/dev/null || true)"
    [[ "$reason" == *DependencyNeverSatisfied* || "$reason" == *InvalidDependency* ]]
}}

echo "Watching VCF consumers: ${{CONSUMERS[*]}}"
echo "Watching VCF holders: ${{HOLDERS[*]}}"
mkdir -p "{state_dir}"

while true; do
    ACTIVE=0
    for holder in "${{HOLDERS[@]}}"; do
        if ! job_live "$holder"; then
            echo "ERROR: VCF holder job $holder ended before consumer completion" >&2
            HOST_FAILED=1
        fi
    done
    if [[ "$HOST_FAILED" -ne 0 ]]; then
        for consumer in "${{CONSUMERS[@]}}"; do
            job_live "$consumer" && scancel "$consumer" 2>/dev/null || true
        done
        break
    fi
    for consumer in "${{CONSUMERS[@]}}"; do
        if job_invalid_dependency "$consumer"; then
            echo "Canceling consumer $consumer with unsatisfiable dependency" >&2
            scancel "$consumer" 2>/dev/null || true
            continue
        fi
        job_live "$consumer" && ACTIVE=1
    done
    [[ "$ACTIVE" -eq 0 ]] && break
    sleep 10
done

touch "$SENTINEL"
echo "All VCF consumers settled; teardown sentinel planted: $SENTINEL"

DEADLINE=$(( $(date +%s) + {core.VCF_DAEMON_CLEANUP_WAIT_SECONDS} ))
while true; do
    LIVE=0
    for holder in "${{HOLDERS[@]}}"; do
        job_live "$holder" && LIVE=1
    done
    [[ "$LIVE" -eq 0 ]] && break
    if [[ $(date +%s) -ge "$DEADLINE" ]]; then
        echo "WARNING: holder cleanup exceeded {core.VCF_DAEMON_CLEANUP_WAIT_SECONDS}s; using scancel backstop" >&2
        for holder in "${{HOLDERS[@]}}"; do
            job_live "$holder" && scancel "$holder" 2>/dev/null || true
        done
        SCANCEL_DEADLINE=$(( $(date +%s) + 120 ))
        while true; do
            STILL_LIVE=0
            for holder in "${{HOLDERS[@]}}"; do
                job_live "$holder" && STILL_LIVE=1
            done
            [[ "$STILL_LIVE" -eq 0 ]] && break
            [[ $(date +%s) -ge "$SCANCEL_DEADLINE" ]] && break
            sleep 2
        done
        break
    fi
    sleep 5
done

sleep 5
for holder in "${{HOLDERS[@]}}"; do
    if job_live "$holder"; then
        echo "ERROR: VCF holder $holder remained live after teardown" >&2
        HOST_FAILED=1
    fi
done

ALL_JOBS="$(printf '%s\n' "${{HOLDERS[@]}}" "${{CONSUMERS[@]}}" | awk 'NF' | paste -sd, -)"
if [[ -n "$ALL_JOBS" ]]; then
    sacct -j "$ALL_JOBS" --format=JobID%-14,JobName%-32,NodeList%-12,State%-20,ExitCode%-10,Elapsed%-12,MaxRSS%-12 2>/dev/null || true
fi

if [[ "$HOST_FAILED" -ne 0 ]]; then
    echo "ERROR: managed VCF daemon lifecycle ended with a holder failure" >&2
    exit 1
fi
echo "Managed VCF daemon lifecycle completed and run-scoped segments were released"
'''
    with open(script_path, "w") as handle:
        handle.write(script)
    os.chmod(script_path, 0o755)
    return script_path


def generate_condf_script(vcf_key, force):
    """Generate sbatch script for .condf generation for one VCF set.

    Returns (script_path, condf_output_path).
    """
    condf_path = core.CONDF_PATHS[vcf_key]
    job_name = f"condf_{vcf_key}"
    log_dir = core.get_log_dir()
    script_dir = core.get_script_dir()

    binary = os.path.join(core.SOFTWARE_BIN, "demux_parallel")

    # Build validation block: wait for this run's node-local daemon readiness.
    shm_segment = core.SHARED_VCF[vcf_key]
    validation_block = core.vcf_segment_wait_block([shm_segment])

    # Build skip/cleanup behavior. A forced CONDF refresh removes the old
    # artifact before demux_parallel runs so the result is genuinely rebuilt,
    # rather than relying on the binary to overwrite an existing file.
    skip_block = ""
    force_cleanup_block = ""
    if force:
        force_cleanup_block = (
            f'echo "Removing stale CONDF before regeneration: {condf_path}"\n'
            f'rm -f "{condf_path}"\n'
        )
    else:
        skip_block = (
            f'if [[ -s "{condf_path}" ]]; then\n'
            f'    echo "✅ .condf already exists: {condf_path}"\n'
            f'    echo "Skipping (use --regenerate-condf or --force to regenerate)"\n'
            f'    exit 0\n'
            f'fi\n'
        )

    shm_name = core.SHARED_VCF[vcf_key]
    # demux_parallel --dump_conditional appends ".condf" to the -o prefix,
    # so strip the .condf extension from condf_path to get the correct output.
    condf_prefix = condf_path
    if condf_prefix.endswith(".condf"):
        condf_prefix = condf_prefix[:-6]
    command = f'{binary} --dump_conditional -o "{condf_prefix}" --shared_vcf {shm_name} -t 160'

    # Output validation
    out_val = (
        f'if [[ ! -s "{condf_path}" ]]; then\n'
        f'    echo "❌ ERROR: Expected output missing: {condf_path}"\n'
        f'    exit 1\n'
        f'fi\n'
        f'echo "✅ .condf generated: {condf_path}"'
    )

    daemon_node_line = f"#SBATCH --nodelist={core.DAEMON_NODELIST}" if core.DAEMON_NODELIST else ""
    condf_cpus = 95 if core.MANAGED_VCF_READY_FILE else 96

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={condf_cpus}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_condf_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{daemon_node_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}

echo "================================================================"
echo "STAGE 1 CONDF: .condf generation"
echo "  VCF set: {vcf_key}"
echo "  Shared VCF: {core.SHARED_VCF[vcf_key]}"
echo "  Output: {condf_path}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "================================================================"
echo ""

# Ensure output directory exists
mkdir -p "{core.CONDF_DIR}"

# Validate shared memory segment
{validation_block}

# Skip if output already exists, or remove it for an explicit refresh
{skip_block}{force_cleanup_block}
echo "Running: {command}"
echo ""

{command}

echo ""
# Validate output
{out_val}
echo "Finished: $(date)"
"""

    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path, condf_path


def generate_demux_script(lib_num, condf_job_ids, force, het_enabled, individual_only, filtered_threads, resume_failed_raw, require_pileup):
    """Generate one-library DEMUX work.

    Normal production uses one fused ``demux_parallel`` invocation and one BAM
    traversal for filtered assignments plus raw empty-drop counts. The explicit
    recovery option uses one raw-only traversal only when the complete required
    filtered bundle already exists; otherwise it falls back to the fused recount.
    """
    job_name = f"demux_lib{lib_num}"
    log_dir = core.get_log_dir()
    script_dir = core.get_script_dir()
    binary = os.path.join(core.SOFTWARE_BIN, "demux_parallel")
    bam = core.get_bam_path(lib_num)
    out_dir = core.get_demux_dir(lib_num)
    prefix_filtered = core.get_demux_prefix(lib_num)
    prefix_raw = os.path.join(out_dir, f"lib{lib_num}_raw")
    filtered_bc = core.get_filtered_barcodes(lib_num)
    el = core.get_expected_lines(lib_num)
    demux_exclusive_line = (
        "" if core.MANAGED_VCF_READY_FILE else "#SBATCH --exclusive")
    daemon_node_line = (
        f"#SBATCH --nodelist={core.DAEMON_NODELIST}" if core.DAEMON_NODELIST else "")
    dep_line = ""
    if condf_job_ids:
        dep_line = "#SBATCH --dependency=afterok:" + ":".join(
            str(job_id) for job_id in condf_job_ids)

    daemon_segments = [core.SHARED_VCF["interindiv_20M"]]
    if not individual_only:
        if het_enabled:
            daemon_segments.append(core.SHARED_VCF["interindiv_het_10M"])
        daemon_segments.append(core.SHARED_VCF["species_20M"])
    daemon_ready_block = core.vcf_segment_wait_block(daemon_segments)

    if individual_only:
        val_lines = []
        for required_file in [bam, filtered_bc, el]:
            val_lines.append(
                f'if [[ ! -s "{required_file}" ]]; then\n'
                f'    echo "ERROR: Required file missing or empty: {required_file}"\n'
                f'    exit 1\n'
                f'fi')
        validation_block = "\n".join(val_lines)
        expected = [prefix_filtered + suffix for suffix in (
            ".counts", ".assignments", ".summary", ".diagnostics.gz",
            ".runner_ups.gz", ".samples")]
        if require_pileup:
            expected.extend(prefix_filtered + suffix for suffix in (
                ".pileup_sites.tsv.gz", ".pileup_obs.tsv.gz",
                ".pileup_molecules.tsv.gz"))
        skip_block = ""
        if not force:
            skip_block = f'''if {core.shell_nonempty_files_test(expected)}; then
    echo "Complete individual-only demux outputs already exist for lib{lib_num}"
    echo "Skipping (use --force to rerun)"
    exit 0
fi
'''
        count_policy = (
            "--force_recount" if (force or require_pileup)
            else "--reuse_counts")
        pileup_argument = (
            f'--dump_pileup "{prefix_filtered}" '
            if require_pileup else "")
        command = (
            f'{binary} -b "{bam}" -o "{prefix_filtered}" '
            f'--shared_vcf {core.SHARED_VCF["interindiv_20M"]} -f '
            f'--barcodes "{filtered_bc}" -I "{el}" '
            f'--dump_selection_audit {pileup_argument}'
            f'{count_policy} -t {filtered_threads}')
        checks = "\n".join(
            f'if [[ ! -s "{path}" ]]; then\n'
            f'    echo "ERROR: Expected output missing or empty: {path}"\n'
            f'    MISSING=$((MISSING + 1))\n'
            f'fi'
            for path in expected)
        info = core.LIB_INFO.get(lib_num, {})
        script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={max(16, filtered_threads)}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_demux_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{demux_exclusive_line}
{daemon_node_line}
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}

echo "================================================================"
echo "STAGE 2 DEMUX: Individual-only demux lib{lib_num}"
echo "  Batch: {info.get('batch', '?')}  Type: {info.get('lib_type', '?')}"
echo "  Tets: {info.get('tets', '?')}  Dips: {info.get('dips', '?')}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "  Main individual panel: enabled"
echo "  HET panel: disabled"
echo "  Species panel: disabled"
echo "  Raw output: disabled"
echo "  Pileup sidecars: {'required by selected identity stage' if require_pileup else 'not requested'}"
echo "  Selection audit: enabled"
echo "================================================================"

mkdir -p "{out_dir}"
{daemon_ready_block}
{validation_block}
{skip_block}echo "=== FILTERED INDIVIDUAL DEMUX ({filtered_threads} threads) ==="
echo "Running: {command}"
{command}

echo "=== OUTPUT VALIDATION ==="
MISSING=0
{checks}
if [[ "${{MISSING}}" -gt 0 ]]; then
    echo "ERROR: lib{lib_num} individual-only demux failed: ${{MISSING}} output files missing"
    exit 1
fi
echo "lib{lib_num} individual-only demux completed successfully"
echo "Finished: $(date)"
"""
        os.makedirs(log_dir, exist_ok=True)
        os.makedirs(script_dir, exist_ok=True)
        script_path = os.path.join(script_dir, f"{job_name}.sbatch")
        with open(script_path, "w") as handle:
            handle.write(script)
        os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
                 stat.S_IROTH | stat.S_IXOTH)
        return script_path

    local_condf_interindiv = core.get_local_condf_path(lib_num, "interindiv_20M")
    condf_interindiv_source = (
        local_condf_interindiv
        if core.check_file_exists(local_condf_interindiv)
        else core.CONDF_PATHS["interindiv_20M"])
    val_files = [bam, filtered_bc, el, core.PANEL_METADATA, condf_interindiv_source]
    validation_block = "\n".join(
        f'if [[ ! -s "{path}" ]]; then\n'
        f'    echo "ERROR: Required file missing or empty: {path}"\n'
        f'    exit 1\n'
        f'fi'
        for path in val_files)

    filtered_paths = core.demux_filtered_bundle_paths(
        lib_num, require_pileup=require_pileup)
    raw_paths = core.demux_raw_bundle_paths(lib_num)
    complete_paths = filtered_paths + raw_paths
    filtered_test = core.shell_nonempty_files_test(filtered_paths)
    complete_test = core.shell_nonempty_files_test(complete_paths)
    recovery_active = bool(resume_failed_raw and not force)
    skip_block = ""
    if not force and not recovery_active:
        skip_block = f'''if {complete_test}; then
    echo "Complete fused DEMUX bundle already exists for lib{lib_num}"
    echo "Skipping (use --force to rerun)"
    exit 0
fi
'''

    shm_interindiv = core.SHARED_VCF["interindiv_20M"]
    shm_species = core.SHARED_VCF["species_20M"]
    het_argument = (
        f'--shared_het_vcf {core.SHARED_VCF["interindiv_het_10M"]} '
        if het_enabled else "")
    pileup_argument = (
        f'--dump_pileup "{prefix_filtered}" '
        if require_pileup else "")
    fused_command = (
        f'{binary} -b "{bam}" -o "{prefix_filtered}" '
        f'--raw_output_prefix "{prefix_raw}" '
        f'--shared_vcf {shm_interindiv} '
        f'--barcodes "{filtered_bc}" -I "{el}" '
        f'--species_shared_vcf {shm_species} '
        f'--species_counts_output --species_assignment_output '
        f'--panel_metadata "{core.PANEL_METADATA}" '
        f'--species_panel_mode count_only --dump_selection_audit '
        f'{het_argument}{pileup_argument}-f --force_recount '
        f'-t {filtered_threads}')
    raw_recovery_command = (
        f'{binary} -b "{bam}" -o "{prefix_raw}" '
        f'--shared_vcf {shm_interindiv} -I "{el}" '
        f'--species_shared_vcf {shm_species} '
        f'--species_counts_output '
        f'--panel_metadata "{core.PANEL_METADATA}" '
        f'--species_panel_mode count_only --skip_assignment '
        f'-f --force_recount -t {filtered_threads}')

    if force:
        count_block = f'''echo "=== FUSED FILTERED + RAW DEMUX ({filtered_threads} threads) ==="
echo "Running: {fused_command}"
{fused_command}'''
    elif recovery_active:
        count_block = f'''if {filtered_test}; then
    echo "=== RAW-ONLY DEMUX RECOVERY ({filtered_threads} threads) ==="
    echo "Complete required filtered bundle found; preserving it"
    echo "Running: {raw_recovery_command}"
    {raw_recovery_command}
else
    echo "Required filtered bundle is incomplete; running one normal fused recount"
    echo "Running: {fused_command}"
    {fused_command}
fi'''
    else:
        count_block = f'''echo "=== FUSED FILTERED + RAW DEMUX ({filtered_threads} threads) ==="
echo "Running: {fused_command}"
{fused_command}'''

    local_condf_het = core.get_local_condf_path(lib_num, "interindiv_het_10M")
    local_condf_species = core.get_local_condf_path(lib_num, "species_20M")
    het_condf_copy = (
        f'if [[ -s "{core.CONDF_PATHS["interindiv_het_10M"]}" && ! -s "{local_condf_het}" ]]; then cp -p "{core.CONDF_PATHS["interindiv_het_10M"]}" "{local_condf_het}"; fi\n'
        if het_enabled else "")
    symlink_block = (
        f'echo "=== POST-DEMUX SELF-CONTAINED LINKS ==="\n'
        f'if [[ ! -s "{local_condf_interindiv}" ]]; then cp -p "{condf_interindiv_source}" "{local_condf_interindiv}"; fi\n'
        f'{het_condf_copy}'
        f'if [[ -s "{core.CONDF_PATHS["species_20M"]}" && ! -s "{local_condf_species}" ]]; then cp -p "{core.CONDF_PATHS["species_20M"]}" "{local_condf_species}"; fi\n'
        f'ln -sfn "demux_input_20M.condf" "{prefix_filtered}.condf"\n'
        f'ln -sfn "demux_input_20M.condf" "{prefix_raw}.condf"\n'
        f'ln -sfn "$(basename \"{prefix_filtered}.samples\")" "{prefix_raw}.samples"\n'
        f'ln -sfn "$(basename \"{prefix_filtered}.species_samples\")" "{prefix_raw}.species_samples"\n'
        f'ln -sfn "$(basename \"{prefix_filtered}.species_condf\")" "{prefix_raw}.species_condf"\n'
        f'ln -sfn "$(basename \"{prefix_filtered}.species_condf_basis.tsv\")" "{prefix_raw}.species_condf_basis.tsv"\n'
        f'echo "Local CONDF copies and relative prefix links are ready"')

    out_check_block = "\n".join(
        f'if [[ ! -s "{path}" ]]; then\n'
        f'    echo "ERROR: Expected output missing or empty: {path}"\n'
        f'    MISSING=$((MISSING + 1))\n'
        f'fi'
        for path in complete_paths)
    info = core.LIB_INFO.get(lib_num, {})
    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={max(16, filtered_threads)}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_demux_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{demux_exclusive_line}
{daemon_node_line}
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}

echo "================================================================"
echo "STAGE 2 DEMUX: Demux lib{lib_num}"
echo "  Batch: {info.get('batch', '?')}  Type: {info.get('lib_type', '?')}"
echo "  Tets: {info.get('tets', '?')}  Dips: {info.get('dips', '?')}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "  HET VCF panel: {'enabled by explicit opt-in' if het_enabled else 'disabled'}"
echo "  DEMUX threads: {filtered_threads}"
echo "  Normal counting: one fused filtered/raw traversal"
echo "  Raw-only recovery: {'enabled when the filtered bundle is complete' if recovery_active else 'disabled'}"
echo "  Selection audit: enabled"
echo "  Pileup sidecars: {'required by selected identity stage' if require_pileup else 'not requested'}"
echo "================================================================"

mkdir -p "{out_dir}"
{daemon_ready_block}
{validation_block}
{skip_block}{count_block}

{symlink_block}

echo "=== OUTPUT VALIDATION ==="
MISSING=0
{out_check_block}
if [[ "${{MISSING}}" -gt 0 ]]; then
    echo "ERROR: lib{lib_num} demux failed: ${{MISSING}} output files missing"
    exit 1
fi
echo "lib{lib_num} demux completed successfully"
echo "Finished: $(date)"
"""

    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as handle:
        handle.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_atac_demux_script(lib_num, args, inputs):
    """Generate one unpinned direct-BCF ATAC demux worker."""
    inputs = inputs or core.resolve_atac_demux_inputs(lib_num, args)
    output_root = os.path.abspath(args.atac_demux_output_root)
    output_dir = core.get_atac_demux_dir(lib_num, args)
    prefix = core.get_atac_demux_prefix(lib_num, args)
    log_dir = os.path.join(output_root, "logs")
    script_dir = os.path.join(output_root, "slurm_scripts")
    job_name = f"atac_demux_lib{lib_num}"
    expected = [prefix + suffix for suffix in core.ATAC_DEMUX_REQUIRED_SUFFIXES]

    input_checks = [
        (inputs["demux_parallel"], "-x"),
        *((inputs[label], "-r") for label in (
            "bam", "bai", "whitelist", "main_vcf", "main_csi", "roster")),
    ]
    validation_block = "\n".join(
        f'if [[ ! -s {shlex.quote(path)} || ! {test_op} {shlex.quote(path)} ]]; then\n'
        f'    echo "ERROR: Required ATAC demux input missing, empty, or unreadable: {path}" >&2\n'
        f'    exit 1\n'
        f'fi'
        for path, test_op in input_checks)
    skip_block = ""
    if not args.force:
        conditions = " && ".join(
            f"[[ -s {shlex.quote(path)} ]]" for path in expected)
        skip_block = (
            f"if {conditions}; then\n"
            f'    echo "Complete ATAC demux outputs already exist for lib{lib_num}"\n'
            f'    echo "Skipping (use --force to rerun)"\n'
            f"    exit 0\n"
            f"fi\n")

    command = [
        inputs["demux_parallel"],
        "-b", inputs["bam"],
        "-o", prefix,
        "-v", inputs["main_vcf"],
        "--barcodes", inputs["whitelist"],
        "-I", inputs["roster"],
        "--qual", str(args.atac_demux_variant_qual),
        "--doublet_rate", str(args.atac_demux_doublet_rate),
        "--error_ref", str(args.atac_demux_error_ref),
        "--error_alt", str(args.atac_demux_error_alt),
        "--error_sigma", str(args.atac_demux_error_sigma),
        "--min-mapq", str(args.atac_demux_min_mapq),
        "--exclude-flags", f"0x{args.atac_demux_exclude_flags:X}",
        "--n_runner_ups", str(args.atac_demux_runner_ups),
        "--close_threshold", str(args.atac_demux_close_threshold),
        "--diagnostics",
        "--dump_selection_audit",
        "--disable_conditional",
        "--force_recount",
        "--threads", str(args.atac_demux_threads),
    ]
    rendered_command = shlex.join(command)
    output_checks = "\n".join(
        f'if [[ ! -s {shlex.quote(path)} ]]; then\n'
        f'    echo "ERROR: Expected ATAC demux output missing or empty: {path}" >&2\n'
        f'    MISSING=$((MISSING + 1))\n'
        f'fi'
        for path in expected)

    script = f'''#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={args.atac_demux_time}
#SBATCH --cpus-per-task={args.atac_demux_cpus}
#SBATCH --mem={args.atac_demux_memory}
#SBATCH --partition={args.atac_demux_partition}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}

echo "================================================================"
echo "ATAC_DEMUX: direct-BCF demux lib{lib_num}"
echo "  BAM: {inputs['bam']}"
echo "  Whitelist: {inputs['whitelist']}"
echo "  Roster: {inputs['roster']}"
echo "  Main BCF: {inputs['main_vcf']}"
echo "  Output: {prefix}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "================================================================"
echo ""

mkdir -p {shlex.quote(output_dir)}

{validation_block}

{skip_block}{rendered_command}

echo ""
echo "=== OUTPUT VALIDATION ==="
MISSING=0
{output_checks}
if [[ "${{MISSING}}" -gt 0 ]]; then
    echo "ERROR: lib{lib_num} ATAC demux failed: ${{MISSING}} output files missing or empty" >&2
    exit 1
fi

echo "lib{lib_num} ATAC demux completed successfully"
echo "Finished: $(date)"
'''
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    core._write_if_changed(script_path, script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_empty_drops_script(lib_num, demux_job_id, force):
    """Generate sbatch script for empty drops estimation on one library.

    Runs tet_ambient_profile twice: --interindividual then --interspecies.
    Uses the RAW barcode counts (from the fused DEMUX traversal) so that empty droplets
    are present in the .counts file. The tool partitions barcodes into
    "cell" (in filtered list) and "empty" (not in filtered list).

    Returns script_path.
    """
    job_name = f"empty_lib{lib_num}"
    log_dir = core.get_log_dir()
    script_dir = core.get_script_dir()

    binary = os.path.join(core.SOFTWARE_BIN, "tet_ambient_profile")
    out_dir = core.get_demux_dir(lib_num)
    raw_prefix = os.path.join(out_dir, f"lib{lib_num}_raw")
    prefix_filtered = core.get_demux_prefix(lib_num)
    condf_interindiv = raw_prefix + ".condf"
    # Native species empty-drop estimation must use the per-library
    # species-native condf generated by demux_parallel. The centralized
    # CONDF_PATHS["species_20M"] artifact is the old individual-shaped condf
    # from --dump_conditional and will fail the dimensional guard.
    condf_species = raw_prefix + ".species_condf"
    filtered_bc = core.get_filtered_barcodes(lib_num)
    el = core.get_expected_lines(lib_num)
    if el is None:
        raise FileNotFoundError(f"lib{lib_num}: expected_lines file required for EMPTY_DROPS")
    species_el = core.get_species_expected_lines(lib_num)
    if species_el is None:
        raise FileNotFoundError(f"lib{lib_num}: species expected_lines file required for EMPTY_DROPS")
    decompressed_bc = os.path.join(out_dir, "filtered_barcodes.tsv")

    out_indiv = raw_prefix + ".contam_prof_empty"
    out_species = raw_prefix + ".species_prof_empty"

    # SLURM dependency
    dep_line = ""
    if demux_job_id is not None:
        dep_line = f"#SBATCH --dependency=afterok:{demux_job_id}"

    # Self-healing repair uses only the self-contained demux directory.
    # The migrated production layout stores demux_input_20M.condf locally and
    # both filtered/raw prefix links resolve to that file.
    local_condf_interindiv = core.get_local_condf_path(lib_num, "interindiv_20M")
    symlink_repair_block = (
        f'FILTERED_PREFIX="{prefix_filtered}"\n'
        f'RAW_PREFIX="{raw_prefix}"\n'
        f'LOCAL_CONDF="{local_condf_interindiv}"\n'
        f'if [[ -s "${{LOCAL_CONDF}}" && ! -e "${{FILTERED_PREFIX}}.condf" ]]; then\n'
        f'    ln -sfn "demux_input_20M.condf" "${{FILTERED_PREFIX}}.condf"\n'
        f'    echo "Created missing local link: ${{FILTERED_PREFIX}}.condf -> demux_input_20M.condf"\n'
        f'fi\n'
        f'if [[ -s "${{LOCAL_CONDF}}" && ! -e "${{RAW_PREFIX}}.condf" ]]; then\n'
        f'    ln -sfn "demux_input_20M.condf" "${{RAW_PREFIX}}.condf"\n'
        f'    echo "Created missing local link: ${{RAW_PREFIX}}.condf -> demux_input_20M.condf"\n'
        f'fi\n'
        f'if [[ -f "${{FILTERED_PREFIX}}.species_condf" && ! -e "${{RAW_PREFIX}}.species_condf" ]]; then\n'
        f'    ln -sfn "${{FILTERED_PREFIX##*/}}.species_condf" "${{RAW_PREFIX}}.species_condf"\n'
        f'    echo "Created missing symlink: ${{RAW_PREFIX}}.species_condf -> ${{FILTERED_PREFIX}}.species_condf"\n'
        f'fi\n'
        f'if [[ -f "${{FILTERED_PREFIX}}.species_samples" && ! -e "${{RAW_PREFIX}}.species_samples" ]]; then\n'
        f'    ln -sfn "${{FILTERED_PREFIX##*/}}.species_samples" "${{RAW_PREFIX}}.species_samples"\n'
        f'    echo "Created missing symlink: ${{RAW_PREFIX}}.species_samples -> ${{FILTERED_PREFIX}}.species_samples"\n'
        f'fi\n'
        f'if [[ -f "${{FILTERED_PREFIX}}.samples" && ! -e "${{RAW_PREFIX}}.samples" ]]; then\n'
        f'    ln -sfn "${{FILTERED_PREFIX##*/}}.samples" "${{RAW_PREFIX}}.samples"\n'
        f'    echo "Created missing symlink: ${{RAW_PREFIX}}.samples -> ${{FILTERED_PREFIX}}.samples"\n'
        f'fi'
    )

    # Validation block: check raw prefix files (produced by fused DEMUX + symlinks)
    val_files = [
        raw_prefix + ".counts",
        raw_prefix + ".condf",
        raw_prefix + ".samples",
        raw_prefix + ".species_counts",
        raw_prefix + ".species_condf",
        raw_prefix + ".species_samples",
        filtered_bc,
        el,
        species_el,
        core.PANEL_METADATA,
    ]
    val_lines = []
    for vf in val_files:
        val_lines.append(
            f'if [[ ! -f "{vf}" ]]; then\n'
            f'    echo "❌ ERROR: Required file missing: {vf}"\n'
            f'    exit 1\n'
            f'fi')
    validation_block = "\n".join(val_lines)

    # Skip check
    skip_block = ""
    if not force:
        skip_block = (
            f'if [[ -f "{out_indiv}" ]] && [[ -f "{out_species}" ]]; then\n'
            f'    echo "✅ Empty drops outputs already exist for lib{lib_num}"\n'
            f'    echo "Skipping (use --force to rerun)"\n'
            f'    exit 0\n'
            f'fi\n'
        )

    # Decompress filtered barcodes for stable/reproducible input path; tet_ambient_profile can now also read gzipped barcode files directly
    decompress_block = (
        f'echo "Decompressing filtered barcodes..."\n'
        f'zcat "{filtered_bc}" > "{decompressed_bc}"\n'
        f'echo "  Wrote {decompressed_bc}"'
    )

    # tet_ambient_profile uses --ids/-i for the same expected-lines restriction
    # that demux_parallel receives via -I.  Do not pass uppercase -I here unless
    # the C++ CLI is extended to accept it; current production builds expose
    # --ids/-i for this tool.
    cmd_indiv = (
        f'{binary} -o "{raw_prefix}" '
        f'--filtered_barcodes "{decompressed_bc}" '
        f'--interindividual '
        f'--condf "{condf_interindiv}" '
        f'--ids "{el}" '
        f'-T "${{SLURM_CPUS_PER_TASK}}"'
    )

    cmd_species = (
        f'{binary} -o "{raw_prefix}" '
        f'--filtered_barcodes "{decompressed_bc}" '
        f'--interspecies '
        f'--condf "{condf_species}" '
        f'--ids "{species_el}" '
        f'--panel_metadata "{core.PANEL_METADATA}" '
        f'-T "${{SLURM_CPUS_PER_TASK}}"'
    )

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_empty_drops_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_empty_drops_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}

echo "================================================================"
echo "STAGE 3 EMPTY_DROPS: Empty drops estimation lib{lib_num}"
echo "  Raw prefix: {raw_prefix}"
echo "  Individual expected lines: {el}"
echo "  Species expected lines: {species_el}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "================================================================"
echo ""

# Repair missing symlinks if DEMUX crashed before its symlink step
{symlink_repair_block}

echo ""
# Validate inputs
{validation_block}

# Skip if outputs exist
{skip_block}
# Decompress filtered barcodes for a stable local input path
{decompress_block}

echo ""
echo "=== Interindividual ambient profile ==="
echo "Running: {cmd_indiv}"
echo ""

{cmd_indiv}

echo ""
echo "=== Interspecies ambient profile ==="
echo "Running: {cmd_species}"
echo ""

{cmd_species}

echo ""
# Validate outputs
MISSING=0
if [[ ! -f "{out_indiv}" ]]; then
    echo "❌ ERROR: Expected output missing: {out_indiv}"
    MISSING=$((MISSING + 1))
fi
if [[ ! -f "{out_species}" ]]; then
    echo "❌ ERROR: Expected output missing: {out_species}"
    MISSING=$((MISSING + 1))
fi
if [[ "${{MISSING}}" -gt 0 ]]; then
    echo "❌ ERROR: lib{lib_num} empty drops failed: ${{MISSING}} output files missing"
    exit 1
fi

echo "✅ lib{lib_num} empty drops completed successfully"
echo "Finished: $(date)"
"""

    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_contam_script(lib_num, cond, dep_job_id, force, assignment_source):
    """Generate sbatch script for contamination estimation.

    dep_job_id should be the DEMUX stage job (for non-warm-start conditions) or
    EMPTY_DROPS stage job (for warm-start conditions).

    Returns script_path.
    """
    abbrev = cond["abbrev"]
    arm_inputs = (
        core.identity_ambient_arm_inputs(lib_num, assignment_source)
        if assignment_source in core.IDENTITY_AMBIENT_ARMS else None
    )
    if assignment_source in core.IDENTITY_AMBIENT_ARMS and arm_inputs is None:
        raise ValueError(
            f"cannot generate non-applicable {assignment_source} for lib{lib_num}")
    assignment_basis = (
        arm_inputs["assignment_basis"] if arm_inputs else assignment_source)
    source_suffix = "" if assignment_source == "demux" else f"_{assignment_source}"
    job_name = f"qc_{abbrev}{source_suffix}_lib{lib_num}"
    if arm_inputs:
        # Keep SLURM's display name compact while preserving the descriptive
        # output/log directory names.
        job_name = f"qc_{abbrev}_arm{arm_inputs['arm']}_lib{lib_num}"
        log_dir = os.path.join(
            core.get_log_dir(), abbrev, core.IDENTITY_AMBIENT_DIRNAME,
            core._identity_ambient_candidate_set(), assignment_source)
    else:
        log_dir = os.path.join(core.get_log_dir(), abbrev, assignment_source)
    script_dir = core.get_script_dir()

    out_dir = core.get_contam_dir(lib_num, abbrev, assignment_source)
    out_prefix = core.get_contam_prefix(lib_num, abbrev, assignment_source)
    arm_contract_path = out_prefix + ".identity_ambient_arm.tsv"
    prefix = core.get_demux_prefix(lib_num)
    selected_assignments = core.get_contam_assignments_path(
        lib_num, assignment_source)
    demux_assignments = prefix + ".assignments"

    # SLURM dependency
    dep_line = ""
    if dep_job_id is not None:
        dep_line = f"#SBATCH --dependency=afterok:{dep_job_id}"

    # Build validation block for upstream files
    val_files = []
    if cond["mode"] in (2, 4, 5):
        val_files.extend(core.legacy.contam_species_validation_files(
            prefix, selected_assignments))
    else:
        for ext in [".counts", ".condf", ".samples"]:
            val_files.append(prefix + ext)
        val_files.append(selected_assignments)
    if assignment_basis == "reconciled":
        # Reconciled exports use NA for unchanged-cell scores. The
        # contamination model requires a positive numeric confidence for every
        # row, so the job recovers the original demux LLR before launching the
        # estimator. This is also needed by native species comparison runs.
        val_files.append(demux_assignments)
    if cond["mode"] in (2, 4, 5):
        el = core.get_species_expected_lines(lib_num)
    else:
        el = (
            arm_inputs["receiver_lines"] if arm_inputs else
            core.get_expected_lines(lib_num))
    if el:
        val_files.append(el)
    if cond["mode"] in (1, 3, "1+SR", core.LEGACY2C_MODE):
        val_files.append(
            arm_inputs["ambient_candidates"] if arm_inputs else
            core.get_individual_ambient_candidates(lib_num))
    if arm_inputs:
        val_files.extend([
            arm_inputs["scrutiny_cells"], arm_inputs["context_path"],
        ])

    if cond["mode"] == "1+SR":
        val_files.extend(core.legacy.contam_species_regularization_files(
            lib_num, cond, prefix))
    if cond["needs_empty_drops"] == "individual":
        val_files.append(core.get_empty_drops_indiv(lib_num))
    elif cond["needs_empty_drops"] in ("species", "species_fixed"):
        val_files.append(core.get_empty_drops_species(lib_num))

    val_lines = []
    for vf in val_files:
        val_lines.append(
            f'if [[ ! -f "{vf}" ]]; then\n'
            f'    echo "❌ ERROR: Required upstream file missing: {vf}"\n'
            f'    exit 1\n'
            f'fi')
    validation_block = "\n".join(val_lines)

    # Skip check
    skip_block = ""
    early_arm_completion_block = ""
    if not force:
        if cond.get("runner") == "geometry_gated":
            required = (
                ".contam_rate", ".contam_prof", ".allele_ratio",
                ".contam_diagnostics.tsv", ".profile_fit_diagnostics.tsv",
                ".condf_coverage.tsv", ".run_contract.json",
                ".geometry_gate_audit.tsv",
            )
            tests = " && ".join(
                f'[[ -s "{out_prefix}{suffix}" ]]' for suffix in required)
            skip_block = (
                f'if {tests}; then\n'
                f'    echo "✅ Complete geometry-gated outputs already exist: {out_prefix}"\n'
                f'    echo "Skipping (use --force to rerun)"\n'
                f'    exit 0\n'
                f'fi\n'
            )
        elif cond.get("final_ck_condition"):
            required = (
                ".contam_rate", ".contam_prof", ".allele_ratio",
                ".contam_diagnostics.tsv", ".profile_fit_diagnostics.tsv",
                ".condf_coverage.tsv", ".run_contract.json",
            )
            tests = " && ".join(
                f'[[ -s "{out_prefix}{suffix}" ]]' for suffix in required)
            skip_block = (
                f'if {tests}; then\n'
                f'    echo "✅ Complete final CK outputs already exist: {out_prefix}"\n'
                f'    echo "Skipping (use --force to rerun)"\n'
                f'    exit 0\n'
                f'fi\n'
            )
        elif cond["mode"] in (core.LEGACY2C_MODE, 2, 4, 5, "1+SR"):
            skip_block = core.legacy.contam_legacy_skip_block(cond, out_prefix)
        else:
            skip_block = (
                f'if [[ -f "{out_prefix}.contam_rate" ]] && '
                f'[[ -f "{out_prefix}.contam_prof" ]]; then\n'
                f'    echo "✅ Outputs already exist: {out_prefix}.contam_rate and .contam_prof"\n'
                f'    echo "Skipping (use --force to rerun)"\n'
                f'    exit 0\n'
                f'fi\n'
            )
    if arm_inputs and not force:
        required = [
            ".contam_rate", ".contam_prof", ".allele_ratio",
            ".contam_diagnostics.tsv", ".cell_source_profile.tsv",
            ".profile_fit_diagnostics.tsv", ".condf_coverage.tsv",
            ".run_contract.json", ".decontam.assignments",
            ".identity_ambient_arm.tsv",
        ]
        if cond.get("runner") == "geometry_gated":
            required.append(".geometry_gate_audit.tsv")
        tests = " && ".join(
            f'[[ -s "{out_prefix}{suffix}" ]]' for suffix in required)
        any_artifact = " || ".join(
            f'[[ -e "{out_prefix}{suffix}" ]]' for suffix in required)
        early_arm_completion_block = f'''
if {tests}; then
    if awk -F '\t' -v candidate_set='{arm_inputs['candidate_set']}' -v fingerprint='{arm_inputs['plan_fingerprint']}' '
        NR == 1 {{ for (i=1; i<=NF; i++) column[$i]=i; next }}
        NR == 2 {{
            rows++
            ok = (column["candidate_set"] && column["plan_fingerprint"] &&
                  column["assignment_update_mode"] &&
                  column["assignment_score_basis"] &&
                  $(column["candidate_set"]) == candidate_set &&
                  $(column["plan_fingerprint"]) == fingerprint &&
                  $(column["assignment_update_mode"]) == "iterative_frozen" &&
                  $(column["assignment_score_basis"]) == "original_demux_all_arms")
        }}
        NR > 2 {{ rows++ }}
        END {{ exit !(ok && rows == 1) }}
    ' "{arm_contract_path}"; then
        echo "✅ Complete four-arm output already exists for plan {arm_inputs['plan_fingerprint']}: {out_prefix}"
        echo "Skipping (use --force to rerun)"
        exit 0
    fi
    echo "❌ ERROR: existing four-arm output belongs to a different comparison plan" >&2
    echo "Current plan: {arm_inputs['plan_fingerprint']} ({arm_inputs['candidate_set']})" >&2
    echo "Rerun with --force to replace only this isolated arm output." >&2
    exit 1
fi
if {any_artifact}; then
    echo "❌ ERROR: incomplete/stale four-arm artifacts exist without a matching completion contract: {out_prefix}" >&2
    echo "Rerun with --force to replace only this isolated arm output." >&2
    exit 1
fi
'''
        # Four-arm completion is checked before output-side assignment links
        # are created, so a dry reuse cannot mutate a completed result bundle.
        skip_block = ""

    # Expose only the native input bundle needed by the selected mode. A
    # reconciliation export cannot be linked directly because unchanged rows
    # may carry "NA" in the numeric LLR column. Four-arm comparison overlays
    # already carry the original demux LLR for every cell; legacy reconciled
    # runs retain their historical score-recovery behavior.
    if assignment_basis == "reconciled":
        assignment_input_block = f'''prepared_assignments="{out_prefix}.assignments"
prepared_tmp="${{prepared_assignments}}.tmp.${{SLURM_JOB_ID:-$$}}"
rm -f "${{prepared_tmp}}"
if ! awk '
BEGIN {{ FS="[[:space:]]+"; OFS="\\t" }}
function numeric(x) {{
    return x ~ /^[-+]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$/
}}
NR == FNR {{
    if (NF >= 4 && numeric($4) && ($4 + 0) > 0) original_llr[$1] = $4
    next
}}
NF != 4 {{
    printf "ERROR: reconciled assignment line %d has %d columns; expected 4\\n", FNR, NF > "/dev/stderr"
    bad = 1
    next
}}
{{
    score = $4
    if (!numeric(score) || (score + 0) <= 0) {{
        if (!($1 in original_llr)) {{
            printf "ERROR: no positive original demux LLR for reconciled barcode %s (line %d)\\n", $1, FNR > "/dev/stderr"
            bad = 1
            next
        }}
        score = original_llr[$1]
        inherited++
    }} else {{
        reconciled_score++
    }}
    # The compatibility export can use A+A to retain a post-hoc biological
    # homotetraploid classification. CellBouncer assignments encode donor
    # genotype, not biological ploidy, so pass A/S rather than A+A/D. Preserve
    # true heterotypic A+B identities as D.
    model_identity = $2
    n_components = split($2, identity_components, "+")
    if (n_components == 2 && identity_components[1] == identity_components[2]) {{
        model_identity = identity_components[1]
    }}
    assignment_type = (index(model_identity, "+") > 0) ? "D" : "S"
    if ($2 != model_identity || $3 != assignment_type) normalized_type++
    print $1, model_identity, assignment_type, score
    written++
}}
END {{
    if (written == 0) {{
        print "ERROR: no usable reconciled assignment rows were produced" > "/dev/stderr"
        bad = 1
    }}
    if (bad) exit 42
    printf "Prepared %d reconciled assignments: %d reconciliation scores, %d inherited demux LLRs, %d genotype-type normalizations\\n", written, reconciled_score, inherited, normalized_type > "/dev/stderr"
}}
' "{demux_assignments}" "{selected_assignments}" > "${{prepared_tmp}}"; then
    rm -f "${{prepared_tmp}}"
    exit 1
fi
mv -f "${{prepared_tmp}}" "${{prepared_assignments}}"'''
        if (assignment_source == "reconciled" and
                cond["mode"] in (1, 3, "1+SR", core.LEGACY2C_MODE)):
            reconciled_expected = out_prefix + ".reconciled_expected_lines.txt"
            assignment_input_block += f'''
prepared_expected="{reconciled_expected}"
expected_tmp="${{prepared_expected}}.tmp.${{SLURM_JOB_ID:-$$}}"
rm -f "${{expected_tmp}}"
{{
    awk 'NF && $1 !~ /^#/ {{ print $1 }}' "{el}"
    awk 'NF >= 2 {{ print $2 }}' "${{prepared_assignments}}"
}} | awk 'NF && !seen[$0]++' > "${{expected_tmp}}"
if [[ ! -s "${{expected_tmp}}" ]]; then
    echo "ERROR: reconciled receiver expected-lines roster is empty" >&2
    rm -f "${{expected_tmp}}"
    exit 1
fi
mv -f "${{expected_tmp}}" "${{prepared_expected}}"
echo "Prepared reconciled receiver roster: $(wc -l < "${{prepared_expected}}") identities" >&2'''
    else:
        assignment_input_block = (
            f'ln -sf "{selected_assignments}" "{out_prefix}.assignments"')

    symlink_cmds = []
    if cond["mode"] in (2, 4, 5):
        symlink_cmds.extend(core.legacy.contam_species_symlink_commands(
            prefix, out_prefix, assignment_input_block))
    else:
        symlink_cmds.append(assignment_input_block)
        for ext in [".counts", ".condf", ".samples"]:
            src = prefix + ext
            dst = out_prefix + ext
            symlink_cmds.append(f'ln -sf "{src}" "{dst}"')
        if cond["mode"] == "1+SR":
            symlink_cmds.extend(core.legacy.contam_species_regularization_links(
                prefix, out_prefix))
    symlink_block = "\n".join(symlink_cmds)

    command = core.build_contam_command(
        lib_num, cond, assignment_source=assignment_source)

    # --force must remove stale estimator outputs before launching.
    # Both estimator binaries refuse to overwrite existing .contam_prof/.contam_rate
    # when it is running from already-counted demux files, so orchestrator-level
    # force has to clean only output artifacts while preserving input symlinks
    # such as .counts/.condf/.samples/.species_counts/.species_condf.
    force_cleanup_block = ""
    if force:
        cleanup_targets = [
            out_prefix + ".contam_prof",
            out_prefix + ".contam_rate",
            out_prefix + ".species_prof",
            out_prefix + ".allele_ratios",
            out_prefix + ".allele_ratios.tsv",
            out_prefix + ".allele_ratios.tsv.gz",
            out_prefix + ".cell_contam.tsv",
            out_prefix + ".cell_contam.tsv.gz",
            out_prefix + ".diagnostics.tsv",
            out_prefix + ".diagnostics.tsv.gz",
            out_prefix + ".pass1.contam_prof",
            out_prefix + ".pass1.contam_rate",
            out_prefix + ".pass1.decontam.assignments",
            out_prefix + ".pass1.species_prof",
            out_prefix + ".model_fit.tsv",
            out_prefix + ".profile_fit_diagnostics.tsv",
            out_prefix + ".condf_coverage.tsv",
            out_prefix + ".contam_diagnostics.tsv",
            out_prefix + ".contam_diagnostics.tsv.gz",
            out_prefix + ".class_residuals.tsv",
            out_prefix + ".class_residuals.tsv.gz",
            out_prefix + ".cell_source_profile.tsv",
            out_prefix + ".cell_source_profile.tsv.gz",
            out_prefix + ".run_contract.json",
            out_prefix + ".decontam.assignments",
            out_prefix + ".legacy2c_candidates.txt",
            out_prefix + ".legacy2c_diagnostics.tsv",
            out_prefix + ".geometry_gate_audit.tsv",
            out_prefix + ".allele_ratio",
            out_prefix + ".identity_ambient_arm.tsv",
        ]
        quoted = " ".join(f'"{x}"' for x in cleanup_targets)
        endpoint_cleanup = ""
        if cond.get("runner") == "geometry_gated":
            endpoint_cleanup = (
                f'rm -f "{out_prefix}.geometry_base_endpoint".*\n'
                f'rm -f "{out_prefix}.geometry_fallback_endpoint".*\n'
            )
        force_cleanup_block = (
            'echo "=== FORCE CLEANUP: stale contamination-estimator outputs ==="\n'
            f'rm -f {quoted}\n'
            f'{endpoint_cleanup}'
        )

    # Output validation
    expected_outputs = [out_prefix + ".contam_rate", out_prefix + ".contam_prof"]
    if cond.get("runner") == "geometry_gated":
        expected_outputs.extend([
            out_prefix + ".allele_ratio",
            out_prefix + ".contam_diagnostics.tsv",
            out_prefix + ".profile_fit_diagnostics.tsv",
            out_prefix + ".condf_coverage.tsv",
            out_prefix + ".run_contract.json",
            out_prefix + ".geometry_gate_audit.tsv",
        ])
    if cond.get("final_ck_condition") and cond.get("runner") != "geometry_gated":
        expected_outputs.extend([
            out_prefix + ".allele_ratio",
            out_prefix + ".contam_diagnostics.tsv",
            out_prefix + ".profile_fit_diagnostics.tsv",
            out_prefix + ".condf_coverage.tsv",
            out_prefix + ".run_contract.json",
        ])
    expected_outputs.extend(core.legacy.contam_legacy_expected_outputs(cond, out_prefix))
    if arm_inputs:
        expected_outputs.extend([
            out_prefix + ".allele_ratio",
            out_prefix + ".contam_diagnostics.tsv",
            out_prefix + ".cell_source_profile.tsv",
            out_prefix + ".profile_fit_diagnostics.tsv",
            out_prefix + ".condf_coverage.tsv",
            out_prefix + ".run_contract.json",
            out_prefix + ".decontam.assignments",
            arm_contract_path,
        ])
        if cond.get("runner") == "geometry_gated":
            expected_outputs.append(out_prefix + ".geometry_gate_audit.tsv")
        expected_outputs = list(dict.fromkeys(expected_outputs))
    out_check_lines = []
    output_test = "-s" if arm_inputs else "-f"
    for ef in expected_outputs:
        out_check_lines.append(
            f'if [[ ! {output_test} "{ef}" ]]; then\n'
            f'    echo "❌ ERROR: Expected output missing or empty: {ef}"\n'
            f'    MISSING=$((MISSING + 1))\n'
            f'fi')
    out_check_block = "\n".join(out_check_lines)

    info = core.LIB_INFO.get(lib_num, {})
    mode_desc = {1: "Interindividual", 3: "Interindividual+WS",
                 **core.legacy.CONTAM_MODE_DESCRIPTIONS}
    if cond.get("runner") == "geometry_gated":
        mode_desc[1] = "Interindividual CK geometry-gated"

    # For native species outputs, create an explicit .species_prof alias after
    # tet_contam_estimate writes the native profile to .contam_prof.
    species_alias_block = ""
    if cond["mode"] in (2, 4, 5, "1+SR"):
        species_alias_block = core.species_profile_alias_block(out_prefix)

    arm_plan_guard_function = ""
    arm_plan_guard_call = ""
    arm_validation_block = ""
    arm_echo_block = ""
    if arm_inputs:
        assignment_context_key = (
            "demux_assignments"
            if arm_inputs["assignment_basis"] == "demux" else
            "reconciled_assignments")
        if assignment_source in {"demux_original", "demux_augmented"}:
            receiver_context_key = "original_receiver_lines"
        elif assignment_source == "reconciled_augmented":
            receiver_context_key = "augmented_receiver_lines"
        else:
            receiver_context_key = "replacement_receiver_lines"
        candidate_context_key = (
            "original_ambient_candidates"
            if assignment_source == "demux_original" else
            "augmented_ambient_candidates"
            if assignment_source in {
                "demux_augmented", "reconciled_augmented"} else
            "replacement_ambient_candidates")
        arm_plan_guard_function = f'''
validate_identity_ambient_plan() {{
    python3 - "{arm_inputs['context_path']}" \
        "{arm_inputs['candidate_set']}" "{arm_inputs['plan_fingerprint']}" \
        "{assignment_context_key}" "{selected_assignments}" \
        "{receiver_context_key}" "{arm_inputs['receiver_lines']}" \
        "{candidate_context_key}" "{arm_inputs['ambient_candidates']}" \
        "{arm_inputs['scrutiny_cells']}" <<'PY'
import hashlib
import json
import os
import sys

(context_path, candidate_set, fingerprint, assignment_key, assignments,
 receiver_key, receivers, candidate_key, candidates, scrutiny) = sys.argv[1:]
with open(context_path, "r", encoding="utf-8") as handle:
    context = json.load(handle)
if context.get("candidate_set") != candidate_set:
    raise SystemExit("ERROR: four-arm context candidate set changed after submission")
if context.get("plan_fingerprint") != fingerprint:
    raise SystemExit("ERROR: four-arm context fingerprint changed after submission")
for key, expected in (
    (assignment_key, assignments),
    (receiver_key, receivers),
    (candidate_key, candidates),
    ("scrutiny_cells", scrutiny),
):
    observed = str(context.get(key, ""))
    if os.path.abspath(observed) != os.path.abspath(expected):
        raise SystemExit(
            f"ERROR: four-arm context {{key}} path changed: "
            f"{{observed!r}} != {{expected!r}}")

def digest(path):
    value = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()

for group in ("input_records", "plan_artifact_records"):
    records = context.get(group)
    if not isinstance(records, dict) or not records:
        raise SystemExit(f"ERROR: four-arm context lacks {{group}}")
    for name, record in records.items():
        if not isinstance(record, dict):
            raise SystemExit(f"ERROR: malformed {{group}} record {{name}}")
        path = str(record.get("path", ""))
        if (not os.path.isfile(path) or
                os.path.getsize(path) != int(record.get("size_bytes", -1)) or
                digest(path) != record.get("sha256")):
            raise SystemExit(
                f"ERROR: four-arm plan input/artifact changed: {{name}}: {{path}}")
PY
}}
'''
        arm_plan_guard_call = "validate_identity_ambient_plan"
        arm_echo_block = (
            f'echo "  Comparison arm: {arm_inputs["arm"]} '
            f'({arm_inputs["label"]})"\n'
            f'echo "  Receiver roster: {arm_inputs["receiver_lines"]}"\n'
            f'echo "  Ambient donor roster: {arm_inputs["ambient_candidates"]}"'
        )
        arm_validation_block = f'''
validate_identity_ambient_plan
echo "=== FOUR-ARM CONTRACT VALIDATION ==="
comparison_tmp=$(mktemp -d "${{SLURM_TMPDIR:-/tmp}}/identity-ambient-${{SLURM_JOB_ID:-$$}}.XXXXXX")
trap 'rm -rf "$comparison_tmp"' EXIT
awk 'NF >= 2 {{print $1 "\\t" $2}}' "{out_prefix}.assignments" | LC_ALL=C sort > "$comparison_tmp/input.tsv"
awk 'NF >= 2 {{print $1 "\\t" $2}}' "{out_prefix}.decontam.assignments" | LC_ALL=C sort > "$comparison_tmp/final.tsv"
if ! cmp -s "$comparison_tmp/input.tsv" "$comparison_tmp/final.tsv"; then
    echo "❌ ERROR: --freeze_assignments invariant failed; output identities differ from the supplied arm assignments" >&2
    diff -u "$comparison_tmp/input.tsv" "$comparison_tmp/final.tsv" | head -80 >&2 || true
    exit 1
fi
if ! awk '
NR == FNR {{ if (NF && $1 !~ /^#/) allowed[$1] = 1; next }}
NF >= 2 && !($1 in allowed) {{
    printf "ERROR: contamination profile donor %s is absent from arm roster\\n", $1 > "/dev/stderr"
    bad = 1
}}
NF >= 2 {{ observed[$1] = 1 }}
END {{
    for (source in allowed) if (!(source in observed)) {{
        printf "ERROR: arm donor %s is absent from contamination profile\\n", source > "/dev/stderr"
        bad = 1
    }}
    exit bad
}}
' "{arm_inputs['ambient_candidates']}" "{out_prefix}.contam_prof"; then
    exit 1
fi
python3 - "{out_prefix}.run_contract.json" "{out_prefix}.assignments" "{arm_inputs['receiver_lines']}" "{arm_inputs['ambient_candidates']}" "{demux_assignments}" "{out_prefix}.contam_rate" <<'PY'
import json
import math
import os
import sys

contract_path, assignments, receivers, candidates, demux_assignments, rate_path = sys.argv[1:]
with open(contract_path, "r", encoding="utf-8") as handle:
    contract = json.load(handle)
endpoint = contract
if endpoint.get("assignment_update_mode") != "iterative_frozen":
    raise SystemExit(
        "ERROR: run contract does not prove iterative frozen assignments: "
        + repr(endpoint.get("assignment_update_mode")))
if endpoint.get("freeze_assignments") is not True:
    raise SystemExit("ERROR: run contract lacks freeze_assignments=true")
if endpoint.get("production_contract_pass") is not True:
    raise SystemExit("ERROR: run contract lacks production_contract_pass=true")
for basis_field in (
        "assignments_basis", "expected_lines_basis",
        "ambient_candidates_basis"):
    if endpoint.get(basis_field) != "library":
        raise SystemExit(
            f"ERROR: run contract {{basis_field}} is not library: "
            + repr(endpoint.get(basis_field)))
def recorded_path(name):
    value = endpoint.get(name)
    return value.get("path", "") if isinstance(value, dict) else str(value or "")
for name, expected in (
    ("assignments", assignments),
    ("expected_lines", receivers),
    ("ambient_candidates", candidates),
):
    observed = recorded_path(name)
    if os.path.abspath(observed) != os.path.abspath(expected):
        raise SystemExit(
            f"ERROR: run contract {{name}} path mismatch: {{observed!r}} != {{expected!r}}")

def assignment_scores(path):
    result = {{}}
    with open(path, "r", encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, 1):
            parts = raw.split()
            if not parts:
                continue
            if len(parts) != 4:
                raise SystemExit(
                    f"ERROR: malformed assignment row {{line_number}} in {{path}}")
            try:
                score = float(parts[3])
            except ValueError as exc:
                raise SystemExit(
                    f"ERROR: nonnumeric assignment score for {{parts[0]}} in {{path}}") from exc
            if not math.isfinite(score):
                raise SystemExit(
                    f"ERROR: nonfinite assignment score for {{parts[0]}} in {{path}}")
            result[parts[0]] = score
    return result

arm_scores = assignment_scores(assignments)
demux_scores = assignment_scores(demux_assignments)
if set(arm_scores) != set(demux_scores):
    raise SystemExit("ERROR: four-arm assignment barcode universe differs from demux")
for barcode, expected_score in demux_scores.items():
    if not math.isclose(
            arm_scores[barcode], expected_score, rel_tol=1e-12, abs_tol=1e-12):
        raise SystemExit(
            f"ERROR: four-arm LLR weight differs from demux for {{barcode}}: "
            f"{{arm_scores[barcode]}} != {{expected_score}}")

rate_barcodes = set()
with open(rate_path, "r", encoding="utf-8") as handle:
    for line_number, raw in enumerate(handle, 1):
        parts = raw.split()
        if not parts:
            continue
        if len(parts) < 2:
            raise SystemExit(
                f"ERROR: malformed contamination-rate row {{line_number}} in {{rate_path}}")
        if parts[0] in rate_barcodes:
            raise SystemExit(
                f"ERROR: duplicate contamination-rate barcode {{parts[0]}}")
        try:
            rate = float(parts[1])
        except ValueError as exc:
            raise SystemExit(
                f"ERROR: nonnumeric contamination rate for {{parts[0]}}") from exc
        if not math.isfinite(rate):
            raise SystemExit(
                f"ERROR: nonfinite contamination rate for {{parts[0]}}")
        rate_barcodes.add(parts[0])
if rate_barcodes != set(arm_scores):
    missing = sorted(set(arm_scores) - rate_barcodes)[:10]
    extra = sorted(rate_barcodes - set(arm_scores))[:10]
    raise SystemExit(
        f"ERROR: contamination-rate barcode universe mismatch; "
        f"missing={{missing}}, extra={{extra}}")
PY
arm_tmp="{arm_contract_path}.tmp.${{SLURM_JOB_ID:-$$}}"
printf 'library\tcondition\tarm\tarm_key\tassignment_basis\troster_basis\tcandidate_set\tplan_fingerprint\tassignment_path\treceiver_lines\tambient_candidates\tscrutiny_cells\tcontext_path\tassignment_update_mode\tassignment_score_basis\n' > "$arm_tmp"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \\
    'lib{lib_num}' '{abbrev}' '{arm_inputs['arm']}' '{assignment_source}' \\
    '{arm_inputs['assignment_basis']}' '{arm_inputs['roster_basis']}' \\
    '{arm_inputs['candidate_set']}' '{arm_inputs['plan_fingerprint']}' \\
    '{selected_assignments}' '{arm_inputs['receiver_lines']}' \\
    '{arm_inputs['ambient_candidates']}' '{arm_inputs['scrutiny_cells']}' \\
    '{arm_inputs['context_path']}' 'iterative_frozen' \\
    'original_demux_all_arms' >> "$arm_tmp"
mv -f "$arm_tmp" "{arm_contract_path}"
echo "✅ Four-arm identity/roster contract validated"
'''

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_contam_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_contam_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
#SBATCH --chdir={core.AGGREGATE_ROOT}
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}

{arm_plan_guard_function}

echo "================================================================"
echo "STAGE 4 CONTAM: Contamination estimation"
echo "  Condition: {abbrev}"
echo "  Assignment source: {assignment_source}"
echo "  Assignment basis: {assignment_basis}"
{arm_echo_block}
echo "  Assignments: {selected_assignments}"
echo "  Mode: {mode_desc.get(cond['mode'], cond['mode'])}"
echo "  Library: lib{lib_num} (Batch {info.get('batch', '?')}, {info.get('lib_type', '?')})"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "  Output prefix: {out_prefix}"
echo "================================================================"
echo ""

# Create output directory and symlinks
mkdir -p "{out_dir}"
{arm_plan_guard_call}
{early_arm_completion_block}
{symlink_block}

# Validate upstream files
{validation_block}

# Skip if output exists
{skip_block}
{force_cleanup_block}
echo "Running: {command}"
echo ""

{command}

{species_alias_block}

{arm_validation_block}

echo ""
echo "=== OUTPUT VALIDATION ==="
MISSING=0
{out_check_block}
if [[ "${{MISSING}}" -gt 0 ]]; then
    echo "❌ ERROR: {abbrev}/lib{lib_num} failed: ${{MISSING}} output files missing"
    exit 1
fi

echo "✅ {abbrev}/lib{lib_num} completed successfully"
echo "Finished: $(date)"
"""

    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_ploidy_nn_script(lib_nums, force, args):
    """Generate one sbatch script for NN ploidy inference over requested libraries."""
    libs = sorted(set(lib_nums))
    label = f"lib{libs[0]}" if len(libs) == 1 else f"lib{libs[0]}_{libs[-1]}"
    job_name = f"ploidy_nn_{label}"
    log_dir = os.path.join(core.get_log_dir(), "PLOIDY_NN")
    script_dir = core.get_script_dir()

    helper = core.resolve_process_script("run_ploidy_nn_inference.py")
    h5ad = args.ploidy_nn_h5ad if args else core.PLOIDY_NN_H5AD
    weights = args.ploidy_nn_weights if args else core.PLOIDY_NN_WEIGHTS
    scaler = weights[:-3] + "_scaler.npz" if weights.endswith(".pt") else weights + "_scaler.npz"
    out_dir = args.ploidy_calls_root if args else core.get_ploidy_calls_root()
    ploidy_module = args.ploidy_nn_module if args else core.PLOIDY_NN_MODULE
    qc_only = bool(args.ploidy_nn_qc_only) if args else False
    lib_range = core._lib_range_for_ploidy_nn(libs)

    cmd = (
        f'python3 "{helper}" '
        f'--h5ad "{h5ad}" '
        f'--weights "{weights}" '
        f'--output_dir "{out_dir}" '
        f'--lib_range "{lib_range}"'
    )
    if qc_only:
        cmd += " --qc_only"
    if force:
        cmd += " --force"

    output_checks = "\n".join(
        f'if [[ ! -f "{os.path.join(out_dir, f"lib{lib}.ploidy_calls_nn.tsv")}" ]]; then\n'
        f'    echo "❌ ERROR: Expected ploidy output missing: {os.path.join(out_dir, f"lib{lib}.ploidy_calls_nn.tsv")}"\n'
        f'    MISSING=$((MISSING + 1))\n'
        f'fi'
        for lib in libs
    )

    ploidy_module_block = ""
    if ploidy_module:
        ploidy_module_block = f"""
# Load the module prerequisite and then the cluster-provided ploidy inference
# module. Do not activate conda here; Lmod requires miniforge/3 as a parent
# module for ploidy-inference/latest on this cluster.
module load miniforge/3
module load "{ploidy_module}"
"""

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ploidy_nn_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ploidy_nn_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
module purge
{ploidy_module_block}

mkdir -p "{log_dir}" "{out_dir}"

echo "================================================================"
echo "STAGE 5 PLOIDY_NN: optional homotypic/tetraploid NN ploidy inference"
echo "  Libraries: {lib_range}"
echo "  h5ad: {h5ad}"
echo "  weights: {weights}"
echo "  output_dir: {out_dir}"
echo "  helper: {helper}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "================================================================"

for f in "{helper}" "{h5ad}" "{weights}" "{scaler}"; do
    if [[ ! -f "$f" ]]; then
        echo "❌ ERROR: Required PLOIDY_NN input missing: $f"
        exit 1
    fi
done


echo "Running: {cmd}"
{cmd}

MISSING=0
{output_checks}
if [[ "$MISSING" -gt 0 ]]; then
    exit 1
fi

echo "✅ PLOIDY_NN completed for libraries: {lib_range}"
echo "Finished: $(date)"
"""
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_tetra_refine_script(lib_num, dep_job_ids, force, args):
    """Generate sbatch script for tetra_refine for one library."""
    job_name = f"tetra_refine_lib{lib_num}"
    log_dir = os.path.join(core.get_log_dir(), "TETRA_REFINE")
    script_dir = core.get_script_dir()
    helper = core.resolve_process_script("run_tetra_refine_for_library.py")
    output_root = core.TETRA_REFINE_ROOT
    ploidy_root = args.ploidy_calls_root if args else core.get_ploidy_calls_root()
    contam_condition = args.refine_contam_condition if args else core.REFINE_CONTAM_CONDITION
    external_min_prob = args.refine_external_ploidy_min_prob if args else core.REFINE_EXTERNAL_PLOIDY_MIN_PROB
    demux_prefix = core.get_demux_prefix(lib_num)
    expected_lines = core.get_expected_lines(lib_num)

    deps = [str(x) for x in (dep_job_ids or []) if x]
    dep_line = f"#SBATCH --dependency=afterok:{':'.join(deps)}" if deps else ""

    cmd = (
        f'python3 "{helper}" '
        f'--lib {lib_num} '
        f'--demux_prefix "{demux_prefix}" '
        f'--expected "{expected_lines}" '
        f'--output_root "{output_root}" '
        f'--ploidy_calls_root "{ploidy_root}" '
        f'--quant_root "{core.CONDITION_INDEX_ROOT}" '
        f'--contam_condition "{contam_condition or ""}" '
        f'--external_ploidy_min_prob {external_min_prob}'
    )
    if contam_condition:
        cmd += (
            f' --contam_rate "{core.get_contam_prefix(lib_num, contam_condition)}'
            '.contam_rate"')
    if args and args.require_refine_external_ploidy:
        cmd += " --require_external_ploidy"
    if args and args.require_refine_contam_rate:
        cmd += " --require_contam_rate"
    if args and args.refine_scoring_only:
        cmd += " --scoring_only"

    refined = core.get_refined_assignments_path(lib_num)
    refined_simple = core.get_refined_simple_assignments_path(lib_num)
    summary = core.get_refine_summary_path(lib_num)

    force_clean = ""
    if force:
        out_prefix = os.path.join(output_root, f"lib{lib_num}", f"lib{lib_num}")
        force_clean = f"""
# --force means remove stale tetra_refine outputs only, not demux inputs.
rm -f "{out_prefix}.refined_assignments" \
      "{out_prefix}.refined_changed" \
      "{out_prefix}.assignments_refined" \
      "{out_prefix}.refine_summary"
"""

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_tetra_refine_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_tetra_refine_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
export PATH="{core.SOFTWARE_BIN}:$PATH"

mkdir -p "{log_dir}" "{os.path.join(output_root, f'lib{lib_num}')}"

echo "================================================================"
echo "STAGE 6 TETRA_REFINE: optional biological assignment refinement"
echo "  Library: lib{lib_num}"
echo "  demux_prefix: {demux_prefix}"
echo "  expected_lines: {expected_lines}"
echo "  output_root: {output_root}"
echo "  ploidy_calls_root: {ploidy_root}"
echo "  contam_condition: {contam_condition}"
echo "  external_ploidy_min_prob: {external_min_prob}"
echo "  helper: {helper}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "================================================================"

if [[ ! -f "{helper}" ]]; then
    echo "❌ ERROR: Required TETRA_REFINE helper script missing: {helper}"
    exit 1
fi
if [[ ! -x "{os.path.join(core.SOFTWARE_BIN, 'tetra_refine')}" ]]; then
    echo "❌ ERROR: tetra_refine binary missing or not executable: {os.path.join(core.SOFTWARE_BIN, 'tetra_refine')}"
    exit 1
fi
{force_clean}

echo "Running: {cmd}"
{cmd}

if [[ ! -f "{refined}" ]]; then
    echo "❌ ERROR: Expected tetra_refine output missing: {refined}"
    exit 1
fi
if [[ ! -f "{summary}" ]]; then
    echo "❌ ERROR: Expected tetra_refine summary missing: {summary}"
    exit 1
fi
if [[ ! -f "{refined_simple}" ]]; then
    echo "❌ ERROR: Expected simple refined assignments missing: {refined_simple}"
    exit 1
fi

echo "✅ TETRA_REFINE output: {refined}"
echo "Finished: $(date)"
"""
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_posthoc_script(lib_num, dep_job_id, force):
    """Generate sbatch script for per-cell scoring and swap audit for one library."""
    job_name = f"posthoc_lib{lib_num}"
    log_dir = os.path.join(core.get_log_dir(), "POSTHOC")
    script_dir = core.get_script_dir()
    audit_root = core.get_audit_root()
    audit_lib_dir = core.get_audit_lib_dir(lib_num)
    prefix = core.get_demux_prefix(lib_num)
    samples = core.get_default_vcf_samples_for_audit(lib_num)
    expected_meta = core.get_expected_pool_metadata()
    allowed = core.get_allowed_identities()

    dep_line = f"#SBATCH --dependency=afterok:{dep_job_id}" if dep_job_id is not None else ""

    val_files = [
        prefix + ".counts", prefix + ".condf", prefix + ".samples",
        prefix + ".assignments", prefix + ".diagnostics.gz", prefix + ".runner_ups.gz",
        prefix + ".species_counts", prefix + ".species_condf", prefix + ".species_samples",
        samples, expected_meta, core.PANEL_METADATA,
    ]
    if allowed:
        val_files.append(allowed)
    val_lines = []
    for vf in val_files:
        val_lines.append(
            f'if [[ ! -f "{vf}" ]]; then\n'
            f'    echo "❌ ERROR: Required POSTHOC file missing: {vf}"\n'
            f'    exit 1\n'
            f'fi')
    validation_block = "\n".join(val_lines)

    skip_block = ""
    if not force:
        skip_block = (
            f'if [[ -f "{core.get_call_qc_path(lib_num)}" ]] && '
            f'[[ -f "{core.get_species_qc_path(lib_num)}" ]] && '
            f'[[ -f "{core.get_swap_report_path(lib_num)}" ]]; then\n'
            f'    echo "✅ POSTHOC outputs already exist for lib{lib_num}"\n'
            f'    echo "Skipping (use --force to rerun)"\n'
            f'    exit 0\n'
            f'fi\n'
        )

    allowed_args = ""
    if allowed:
        allowed_args = f' --allowed_identities "{allowed}" --allowed_identities_source file'

    swap_audit_prepare = core.resolve_process_script("swap_audit_prepare.py")
    swap_audit_summarize = core.resolve_process_script("swap_audit_summarize.py")
    swap_audit_aggregate = core.resolve_process_script("swap_audit_aggregate.py")

    prep_cmd = (
        f'python3 "{swap_audit_prepare}" '
        f'--vcf_samples "{samples}" '
        f'--expected_pool_metadata "{expected_meta}" '
        f'--demux_root "{core.get_demux_dir(lib_num)}" '
        f'--audit_root "{audit_root}" '
        f'--refined_assignments_root "{core.TETRA_REFINE_ROOT}" '
        f'--libraries lib{lib_num} '
        f'--panel_metadata "{core.PANEL_METADATA}" '
        f'--overwrite{allowed_args}'
    )
    summarize_cmd = (
        f'python3 "{swap_audit_summarize}" '
        f'--lib lib{lib_num} '
        f'--capabilities_manifest "{os.path.join(audit_lib_dir, f"lib{lib_num}.capabilities.json")}" '
        f'--audit_root "{audit_root}" '
        f'--expected_metadata "{expected_meta}" '
        f'--panel_metadata "{core.PANEL_METADATA}" '
        f'--out_prefix "{os.path.join(audit_lib_dir, f"lib{lib_num}")}" '
        f'--overwrite'
    )
    capabilities_manifest = os.path.join(audit_lib_dir, f"lib{lib_num}.capabilities.json")
    per_lib_score_commands = os.path.join(audit_lib_dir, f"lib{lib_num}.run_tetra_score_calls_commands.sh")
    per_lib_audit_commands = os.path.join(audit_lib_dir, f"lib{lib_num}.run_audit_demux_parallel_commands.sh")

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_posthoc_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_posthoc_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
export PATH="{core.SOFTWARE_BIN}:$PATH"
export OMP_NUM_THREADS="${{SLURM_CPUS_PER_TASK}}"

mkdir -p "{log_dir}" "{audit_root}"

echo "================================================================"
echo "STAGE 7 POSTHOC: tetra_score_calls + sample-swap audit"
echo "  Library: lib{lib_num}"
echo "  Demux prefix: {prefix}"
echo "  Audit root: {audit_root}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "================================================================"

# Validate helper scripts resolved by orchestrator at job-generation time
for helper in "{swap_audit_prepare}" "{swap_audit_summarize}" "{swap_audit_aggregate}"; do
    if [[ ! -f "$helper" ]]; then
        echo "❌ ERROR: Required helper script missing: $helper"
        exit 1
    fi
done

{validation_block}

{skip_block}

echo "=== Preparing audit manifest and commands ==="
echo "Running: {prep_cmd}"
{prep_cmd}

manifest="{capabilities_manifest}"
score_commands="{per_lib_score_commands}"
audit_commands="{per_lib_audit_commands}"

if [[ ! -s "$manifest" ]]; then
    echo "❌ ERROR: swap_audit_prepare did not create capabilities manifest: $manifest"
    echo "POSTHOC preflight failed; refusing to run tetra_score_calls, audit demux, summarize, or aggregate."
    exit 1
fi

if [[ ! -s "$score_commands" ]]; then
    echo "❌ ERROR: swap_audit_prepare did not create per-library tetra_score_calls commands: $score_commands"
    exit 1
fi

if [[ ! -s "$audit_commands" ]]; then
    echo "❌ ERROR: swap_audit_prepare did not create per-library audit demux commands: $audit_commands"
    exit 1
fi

echo "=== Running tetra_score_calls ==="
bash "$score_commands"

echo "=== Running demux reuse-count swap audit ==="
bash "$audit_commands"

echo "=== Summarizing swap audit ==="
echo "Running: {summarize_cmd}"
{summarize_cmd}

MISSING=0
for f in \
    "{core.get_call_qc_path(lib_num)}" \
    "{core.get_species_qc_path(lib_num)}" \
    "{core.get_swap_report_path(lib_num)}"; do
    if [[ ! -f "$f" ]]; then
        echo "❌ ERROR: Expected POSTHOC output missing: $f"
        MISSING=$((MISSING + 1))
    else
        echo "✅ $f"
    fi
done
if [[ "$MISSING" -gt 0 ]]; then
    exit 1
fi

echo "Finished POSTHOC lib{lib_num}: $(date)"
"""
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_posthoc_summary_script(lib_num, dep_job_id):
    """Generate a small SLURM job that reruns only swap_audit_summarize.py."""
    job_name = f"posthoc_summary_lib{lib_num}"
    log_dir = os.path.join(core.get_log_dir(), "POSTHOC_SUMMARY")
    script_dir = core.get_script_dir()
    audit_root = core.get_audit_root()
    audit_lib_dir = core.get_audit_lib_dir(lib_num)
    expected_meta = core.get_expected_pool_metadata()
    manifest = os.path.join(audit_lib_dir, f"lib{lib_num}.capabilities.json")
    out_prefix = os.path.join(audit_lib_dir, f"lib{lib_num}")
    swap_audit_summarize = core.resolve_process_script("swap_audit_summarize.py")

    dep_line = f"#SBATCH --dependency=afterok:{dep_job_id}" if dep_job_id is not None else ""
    summarize_cmd = (
        f'python3 "{swap_audit_summarize}" '
        f'--lib lib{lib_num} '
        f'--capabilities_manifest "{manifest}" '
        f'--audit_root "{audit_root}" '
        f'--expected_metadata "{expected_meta}" '
        f'--panel_metadata "{core.PANEL_METADATA}" '
        f'--out_prefix "{out_prefix}" '
        f'--overwrite'
    )
    swap_report = core.get_swap_report_path(lib_num)

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_posthoc_summary_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_posthoc_summary_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
export PATH="{core.SOFTWARE_BIN}:$PATH"
mkdir -p "{log_dir}" "{audit_lib_dir}"

echo "================================================================"
echo "POSTHOC_SUMMARY: existing audit outputs -> refreshed verdicts"
echo "  Library: lib{lib_num}"
echo "  Audit root: {audit_root}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "================================================================"

if [[ ! -f "{swap_audit_summarize}" ]]; then
    echo "ERROR: Required summary helper missing: {swap_audit_summarize}"
    exit 1
fi
if [[ ! -f "{manifest}" ]]; then
    echo "ERROR: Capabilities manifest missing: {manifest}"
    exit 1
fi

echo "Running summary-only refresh. No demux_parallel or tetra_score_calls will run."
echo "Command: {summarize_cmd}"
{summarize_cmd} &
summary_pid=$!
while kill -0 "$summary_pid" 2>/dev/null; do
    echo "  lib{lib_num} summary still running: $(date)"
    sleep 60
done
wait "$summary_pid"

if [[ ! -f "{swap_report}" ]]; then
    echo "ERROR: Expected refreshed swap report missing: {swap_report}"
    exit 1
fi

echo "POSTHOC_SUMMARY complete for lib{lib_num}: $(date)"
echo "  {swap_report}"
"""

    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_unexpected_component_nn_script(lib_num, dep_job_id):
    """Generate one analysis-only SLURM job for a library NN cross-check."""
    job_name = f"unexpected_component_nn_lib{lib_num}"
    log_dir = os.path.join(core.get_log_dir(), "UNEXPECTED_COMPONENT_NN")
    script_dir = core.get_script_dir()
    audit_root = core.get_audit_root()
    out_root = core.get_unexpected_component_nn_root()
    libname = f"lib{lib_num}"
    helper = core.resolve_process_script("analyze_unexpected_component_nn.py")
    dep_line = f"#SBATCH --dependency=afterok:{dep_job_id}" if dep_job_id is not None else ""

    swap_report = core.get_swap_report_path(lib_num)
    swap_scores = os.path.join(core.get_audit_lib_dir(lib_num), f"{libname}.swap_scores.tsv")
    call_qc = core.get_call_qc_path(lib_num)
    nn_calls = core.get_ploidy_calls_path(lib_num)
    summary_out = os.path.join(out_root, libname, f"{libname}.unexpected_component_nn_summary.tsv")

    cmd = (
        f'python3 "{helper}" '
        f'--lib {libname} '
        f'--audit-root "{audit_root}" '
        f'--nn-root "{core.get_ploidy_calls_root()}" '
        f'--out-root "{out_root}"'
    )

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_unexpected_component_nn_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_unexpected_component_nn_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
export PATH="{core.SOFTWARE_BIN}:$PATH"
mkdir -p "{log_dir}" "{out_root}/{libname}"

echo "================================================================"
echo "UNEXPECTED_COMPONENT_NN: POSTHOC genotype signal x NN P(tet)"
echo "  Library: {libname}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "================================================================"

for f in "{helper}" "{swap_report}" "{swap_scores}" "{call_qc}" "{nn_calls}"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: Required input missing: $f"
        exit 1
    fi
done

echo "Analysis only: no demux, NN inference, tetra_refine, or POSTHOC recomputation."
echo "Running: {cmd}"
{cmd}

if [[ ! -f "{summary_out}" ]]; then
    echo "ERROR: Expected summary missing: {summary_out}"
    exit 1
fi

echo "UNEXPECTED_COMPONENT_NN complete for {libname}: $(date)"
"""

    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_unexpected_component_nn_aggregate_script(dep_job_ids, libraries):
    """Aggregate per-library NN cross-check outputs after all jobs finish."""
    job_name = "unexpected_component_nn_aggregate"
    log_dir = os.path.join(core.get_log_dir(), "UNEXPECTED_COMPONENT_NN")
    script_dir = core.get_script_dir()
    out_root = core.get_unexpected_component_nn_root()
    helper = core.resolve_process_script("analyze_unexpected_component_nn.py")
    deps = [str(x) for x in (dep_job_ids or []) if x]
    dep_line = f"#SBATCH --dependency=afterok:{':'.join(deps)}" if deps else ""
    default_libraries = (
        f"{core.ALL_LIBRARIES[0]}-{core.ALL_LIBRARIES[-1]}"
        if core.ALL_LIBRARIES == list(range(core.ALL_LIBRARIES[0], core.ALL_LIBRARIES[-1] + 1))
        else " ".join(str(x) for x in core.ALL_LIBRARIES))
    lib_spec = " ".join(str(x) for x in (libraries or [])) or default_libraries
    cmd = (
        f'python3 "{helper}" --aggregate '
        f'--libraries "{lib_spec}" '
        f'--audit-root "{core.get_audit_root()}" '
        f'--nn-root "{core.get_ploidy_calls_root()}" '
        f'--out-root "{out_root}"'
    )
    aggregate_out = os.path.join(out_root, "all_libraries.unexpected_component_nn_summary.tsv")

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_unexpected_component_nn_aggregate_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_unexpected_component_nn_aggregate_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
export PATH="{core.SOFTWARE_BIN}:$PATH"
mkdir -p "{log_dir}" "{out_root}"

if [[ ! -f "{helper}" ]]; then
    echo "ERROR: Required helper missing: {helper}"
    exit 1
fi

echo "=== Aggregate unexpected-component x NN cross-check ==="
echo "Running: {cmd}"
{cmd}

if [[ ! -f "{aggregate_out}" ]]; then
    echo "ERROR: Expected aggregate missing: {aggregate_out}"
    exit 1
fi

echo "Aggregate complete: {aggregate_out}"
"""

    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_posthoc_aggregate_script(dep_job_ids):
    """Generate one final all-library swap-audit aggregation job."""
    job_name = "posthoc_aggregate"
    log_dir = os.path.join(core.get_log_dir(), "POSTHOC")
    script_dir = core.get_script_dir()
    audit_root = core.get_audit_root()
    swap_audit_aggregate = core.resolve_process_script("swap_audit_aggregate.py")

    deps = [str(x) for x in (dep_job_ids or []) if x]
    dep_line = f"#SBATCH --dependency=afterok:{':'.join(deps)}" if deps else ""

    aggregate_cmd = (
        f'python3 "{swap_audit_aggregate}" '
        f'--audit_root "{audit_root}" '
        f'--refined_assignments_root "{core.TETRA_REFINE_ROOT}" '
        f'--overwrite'
    )
    aggregate_output = os.path.join(audit_root, "all_libraries.swap_audit.tsv")

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_posthoc_aggregate_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_posthoc_aggregate_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
export PATH="{core.SOFTWARE_BIN}:$PATH"
mkdir -p "{log_dir}" "{audit_root}"

if [[ ! -f "{swap_audit_aggregate}" ]]; then
    echo "ERROR: Required POSTHOC aggregation helper missing: {swap_audit_aggregate}"
    exit 1
fi

echo "=== Final all-library POSTHOC aggregation ==="
echo "Running: {aggregate_cmd}"
{aggregate_cmd}

if [[ ! -f "{aggregate_output}" ]]; then
    echo "ERROR: Expected POSTHOC aggregate missing: {aggregate_output}"
    exit 1
fi

echo "POSTHOC aggregate complete: {aggregate_output}"
"""

    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_mt_fusion_script(lib_num, dep_job_ids, force, args, prefer_future_refined):
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "tet_mito_ratio_workflow", os.path.join(core.TET_MITO_BIN, "mt_ratio_workflow.py"))
    worker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(worker)
    return worker.generate_mt_fusion_script(
        lib_num, dep_job_ids, force, args, prefer_future_refined,
        context=core._mt_ratio_context())


def generate_mt_population_script(lib_nums, dep_job_ids, force, args):
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "tet_mito_ratio_workflow", os.path.join(core.TET_MITO_BIN, "mt_ratio_workflow.py"))
    worker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(worker)
    return worker.generate_mt_population_script(
        lib_nums, dep_job_ids, force, args, context=core._mt_ratio_context())


def _write_identity_sbatch(job_name, body, dep_job_ids, cpus, mem, time, modules, commands):
    log_dir = os.path.join(core.get_log_dir(), "IDENTITY_RECONCILIATION")
    script_dir = core.get_script_dir()
    dep_line = core._identity_deps(dep_job_ids)
    if modules is None:
        modules = (
            "miniforge/3", "genomics-base/latest",
            "htslib/1.20", "cellbouncer/dev")
    module_lines = "\n".join(f"module load {module}" for module in modules)
    command_checks = "\n".join(
        f"command -v {shlex.quote(command)} >/dev/null"
        for command in commands)
    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
module purge
{module_lines}
module list 2>&1
{command_checks}
export PATH="{core.SOFTWARE_BIN}:$PATH"
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
free -h || true
{body}
"""
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(path, "w") as handle:
        handle.write(script)
    os.chmod(path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP | stat.S_IROTH | stat.S_IXOTH)
    return path


def generate_identity_metadata_script(lib_nums, args, dep_job_ids):
    root = os.path.abspath(args.identity_reconciliation_root)
    metadata = core.get_identity_subdir(args, "metadata")
    helper = core._identity_helper("identity_reconciliation.py")
    distinguishability = os.path.join(metadata, "nuclear_panel_distinguishability.tsv")
    panel_utility = os.path.join(core.SOFTWARE_BIN, "nuclear_panel_distinguishability")
    body = f'''mkdir -p "{root}" "{metadata}"
echo "IDENTITY_METADATA: workbook -> deterministic genotype/UID contracts"
python3 "{helper}" metadata --xlsx "{core.IDENTITY_LIBRARY_CONVERSIONS_XLSX}" --panel-metadata "{core.PANEL_METADATA}" --output-root "{metadata}"
test -s "{os.path.join(metadata, 'library_expected_genotypes.tsv')}"
test -s "{os.path.join(metadata, 'global_biological_lines.tsv')}"
test -s "{os.path.join(metadata, 'global_donors.tsv')}"
echo "IDENTITY_METADATA: deployed NoMito nuclear-panel distinguishability context"
"{panel_utility}" --vcf "{core.VCF_SOURCE_PATHS['interindiv_20M']}" --output "{distinguishability}"
test -s "{distinguishability}"
'''
    return core._write_identity_sbatch(
        "identity_metadata", body, dep_job_ids, cpus=1, mem="4G")


def generate_identity_candidates_script(lib_num, args, dep_job_ids):
    """Generate candidate hypotheses for one library only.

    Candidate construction is library-local once the shared metadata contract
    exists. Run the helper in a private per-library output directory because it
    also emits an all_libraries.identity_events_candidates.tsv summary; direct
    parallel writes to the shared candidate root would otherwise race.
    """
    out = core.get_identity_subdir(args, "candidates")
    job_out = os.path.join(out, ".per_library", f"lib{lib_num}")
    helper = core._identity_helper("identity_reconciliation.py")
    refined_arg = f'--refined-root "{core.TETRA_REFINE_ROOT}"' if core.TETRA_REFINE_ROOT else ""
    body = f"""mkdir -p "{out}" "{job_out}"
echo "IDENTITY_CANDIDATES lib{lib_num}: sparse hypotheses only; no ambient-RNA inputs"
python3 "{helper}" candidates --libraries {lib_num} --demux-root "{core.get_demux_mapping_root()}" --audit-root "{args.identity_audit_root}" {refined_arg} --nn-root "{core.PLOIDY_CALLS_ROOT}" --metadata-root "{core.get_identity_subdir(args, 'metadata')}" --output-root "{job_out}" --top-k {args.identity_candidate_top_k} --max-candidates {args.identity_max_candidates}

# Publish only this library's products into the canonical shared candidate root.
# The helper's all-library event summary remains isolated for the aggregate job.
for f in "{job_out}"/lib{lib_num}.*; do
    [[ -e "$f" ]] || continue
    mv -f "$f" "{out}/"
done
test -s "{core.get_identity_candidate_path(lib_num, args)}"
"""
    return core._write_identity_sbatch(
        f"identity_candidates_lib{lib_num}", body, dep_job_ids,
        cpus=1, mem="12G")


def generate_identity_candidates_aggregate_script(lib_nums, args, dep_job_ids):
    """Combine per-library candidate-event summaries after parallel generation."""
    out = core.get_identity_subdir(args, "candidates")
    per_root = os.path.join(out, ".per_library")
    final_path = os.path.join(out, "all_libraries.identity_events_candidates.tsv")
    libs = " ".join(str(x) for x in lib_nums)
    body = f"""mkdir -p "{out}"
echo "IDENTITY_CANDIDATES_AGGREGATE: combine per-library event summaries"
tmp="{final_path}.tmp.$$"
rm -f "$tmp"
first=1
for n in {libs}; do
    f="{per_root}/lib${{n}}/all_libraries.identity_events_candidates.tsv"
    if [[ ! -s "$f" ]]; then
        echo "ERROR: missing per-library candidate event summary: $f"
        exit 1
    fi
    if [[ "$first" -eq 1 ]]; then
        cat "$f" > "$tmp"
        first=0
    else
        tail -n +2 "$f" >> "$tmp"
    fi
done
mv -f "$tmp" "{final_path}"
test -s "{final_path}"
"""
    return core._write_identity_sbatch(
        "identity_candidates_aggregate", body, dep_job_ids,
        cpus=1, mem="2G", time="1:00:00")


def generate_identity_doublet_context_script(lib_nums, args, dep_job_ids):
    out = core.get_identity_subdir(args, "doublet_context")
    helper = core._identity_helper("identity_reconciliation.py")
    libs = " ".join(str(x) for x in lib_nums)
    dragon = os.path.join(core.SOFTWARE_BIN, "doublet_dragon")
    body = f'''mkdir -p "{out}"
echo "IDENTITY_DOUBLET_CONTEXT: Doublet Dragon on diploid-resolvable subset; real biological fusions excluded"
python3 "{helper}" doublet-context --libraries {libs} --metadata-root "{core.get_identity_subdir(args, 'metadata')}" --demux-root "{core.get_demux_mapping_root()}" --doublet-dragon "{dragon}" --output-root "{out}"
'''
    return core._write_identity_sbatch(
        "identity_doublet_context", body, dep_job_ids, cpus=1, mem="4G")


def generate_identity_nuclear_script(lib_num, args, dep_job_ids):
    outdir = core.get_identity_subdir(args, "nuclear")
    prefix = core.get_demux_prefix(lib_num)
    cand = core.get_identity_candidate_path(lib_num, args)
    score = core.get_identity_nuclear_score_path(lib_num, args)
    folds = os.path.join(outdir, f"lib{lib_num}.identity_site_fold_scores.tsv.gz")
    cmd = (
        f'"{os.path.join(core.SOFTWARE_BIN, "tetra_score_calls")}" '
        f'--counts "{prefix}.counts" --samples "{prefix}.samples" --assignments "{prefix}.assignments" '
        f'--candidate_manifest "{cand}" --output "{score}" --site-fold-output "{folds}" '
        f'--pileup-sites "{prefix}.pileup_sites.tsv.gz" --pileup-observations "{prefix}.pileup_obs.tsv.gz" '
        f'--pileup-molecules "{prefix}.pileup_molecules.tsv.gz" '
        f'--site-folds {args.identity_site_folds}')
    body = f'''mkdir -p "{outdir}"
echo "NUCLEAR_IDENTITY_SCORE lib{lib_num}: reconciliation hypothesis likelihoods and site folds"
echo "Pair probabilities are deliberately deferred until reconciliation nominates an exact swap."
{cmd}
test -s "{score}"
'''
    return core._write_identity_sbatch(
        f"identity_nuclear_lib{lib_num}", body, dep_job_ids,
        cpus=1, mem="32G")


def _write_candidate_axis_sbatch(job_name, body, args, dep_job_ids, logical_dependencies, cpus, mem, modules, commands):
    paths = core._candidate_axis_paths(args)
    os.makedirs(paths["logs"], exist_ok=True)
    dependency = core._identity_deps(dep_job_ids)
    logical = ",".join(logical_dependencies or ()) or "NONE"
    module_lines = "\n".join(f"module load {name}" for name in modules)
    command_lines = "\n".join(
        f"command -v {name} >/dev/null" for name in commands)
    python_check = (
        "python3 -c 'import argparse,csv,gzip,math,pathlib'"
        if "python3" in commands else "")
    script = f'''#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={paths["logs"]}/{job_name}_%j.out
#SBATCH --error={paths["logs"]}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dependency}
# Candidate-axis logical-dependency: {logical}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
export LC_ALL=C
export LANG=C
module purge
{module_lines}
module list
{command_lines}
{python_check}
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
{body}
'''
    path = os.path.join(paths["logs"], f"{job_name}.sbatch")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(script)
    os.chmod(
        path,
        stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
        stat.S_IROTH | stat.S_IXOTH,
    )
    syntax = subprocess.run(
        ["bash", "-n", path], capture_output=True, text=True, check=False)
    if syntax.returncode != 0:
        raise RuntimeError(
            f"candidate-axis sbatch syntax validation failed for {path}: "
            f"{syntax.stderr.strip()}")
    return path


def generate_identity_candidate_axis_pairs_script(lib_num, args, dep_job_ids):
    paths = core._candidate_axis_paths(args)
    helper = core._identity_helper("identity_reconciliation.py")
    prefix = core.get_demux_prefix(lib_num)
    parameters = core._candidate_axis_frozen_parameters(args, lib_num)
    frozen_v3_lines = []
    for option, path in (
            ("frozen-v3-probability",
             core.get_identity_probability_path(lib_num, args)),
            ("frozen-v3-provenance",
             core.get_identity_probability_provenance_path(lib_num, args))):
        if os.path.isfile(path):
            frozen_v3_lines.append(
                f"  --{option} {shlex.quote(path)} \\")
    frozen_v3 = "\n".join(frozen_v3_lines)
    if frozen_v3:
        frozen_v3 += "\n"
    validation = os.path.join(
        core.get_identity_subdir(args, "validation"), "validation_summary.tsv")
    v6_source = core._identity_helper("identity_probability_aggregate.py")
    frozen_v6 = ""
    if args.identity_candidate_axis_v6_3_root:
        v6_root = os.path.abspath(args.identity_candidate_axis_v6_3_root)
        v6_cell = os.path.join(v6_root, "cell_swap_identity_scores.tsv.gz")
        v6_review = os.path.join(v6_root, "review_only_identity_scores.tsv.gz")
        if os.path.isfile(v6_cell) and os.path.isfile(v6_review):
            frozen_v6 = (
                f' --frozen-v6-3-cell {shlex.quote(v6_cell)}'
                f' --frozen-v6-3-review-only {shlex.quote(v6_review)}'
            )
    targeted = ""
    if args.identity_candidate_axis_event_id:
        targeted = (
            f' --event-id {shlex.quote(args.identity_candidate_axis_event_id)}'
            f' --proposed-identity {shlex.quote(args.identity_candidate_axis_proposal)}'
        )
    body = f'''mkdir -p {shlex.quote(paths["pairs"])}
python3 -B {shlex.quote(helper)} candidate-axis-pairs \\
  --libraries {lib_num} \\
  --decisions-root {shlex.quote(core.get_identity_subdir(args, "decisions"))} \\
  --metadata-root {shlex.quote(core.get_identity_subdir(args, "metadata"))} \\
  --validation-summary {shlex.quote(validation)} \\
  --output-root {shlex.quote(paths["pairs"])} \\
  --samples {shlex.quote(prefix + ".samples")} \\
  --pileup-sites {shlex.quote(prefix + ".pileup_sites.tsv.gz")} \\
  --pileup-observations {shlex.quote(prefix + ".pileup_obs.tsv.gz")} \\
{frozen_v3}  --v6-3-source {shlex.quote(v6_source)} \\
  --min-evidence {parameters["min_evidence"]} \\
  --min-evidence-source {shlex.quote(parameters["min_evidence_source"])} \\
  --poor-fit-residual {parameters["poor_fit_residual"]}{targeted}{frozen_v6}
test -s {shlex.quote(os.path.join(paths["pairs"], f"lib{lib_num}.candidate_axis_pair_source_audit.tsv"))}
test -s {shlex.quote(os.path.join(paths["pairs"], f"lib{lib_num}.candidate_axis_pairs.tsv.gz"))}
test -s {shlex.quote(os.path.join(paths["pairs"], f"lib{lib_num}.candidate_axis_pair_exclusions.tsv.gz"))}
test -s {shlex.quote(os.path.join(paths["pairs"], f"lib{lib_num}.candidate_axis_pair_summary.tsv"))}
'''
    return core._write_candidate_axis_sbatch(
        f"IDENTITY_CANDIDATE_AXIS_PAIRS_lib{lib_num}", body, args, dep_job_ids,
        cpus=1, mem="4G")


def generate_identity_candidate_axis_score_script(lib_num, args, dep_job_ids):
    paths = core._candidate_axis_paths(args)
    aggregate_helper = core._identity_helper("identity_candidate_axis_aggregate.py")
    scorer = os.path.join(core.SOFTWARE_BIN, "tetra_score_calls")
    prefix = core.get_demux_prefix(lib_num)
    parameters = core._candidate_axis_frozen_parameters(args, lib_num)
    pair_manifest = os.path.join(
        paths["pairs"], f"lib{lib_num}.candidate_axis_pairs.tsv.gz")
    pair_summary = os.path.join(
        paths["pairs"], f"lib{lib_num}.candidate_axis_pair_summary.tsv")
    raw_output = os.path.join(
        paths["scorer"], f"lib{lib_num}.candidate_axis_scores.tsv.gz")
    provenance = os.path.join(
        paths["scorer"], f"lib{lib_num}.candidate_axis_score_provenance.tsv")
    body = f'''mkdir -p {shlex.quote(paths["scorer"])}
test -s {shlex.quote(pair_manifest)}
test -s {shlex.quote(pair_summary)}
temp_parent="${{SLURM_TMPDIR:-/dev/shm}}"
if [[ "$temp_parent" != /* || ! -d "$temp_parent" || ! -w "$temp_parent" ]]; then
  echo "ERROR: candidate-axis temp parent must be an absolute writable directory: $temp_parent" >&2
  exit 1
fi
temp_parent=$(realpath -e -- "$temp_parent")
job_tmp=$(mktemp -d -- "$temp_parent/identity_candidate_axis_${{SLURM_JOB_ID:-manual}}_XXXXXX")
if [[ "$(dirname -- "$job_tmp")" != "$temp_parent" || ! -d "$job_tmp" ]]; then
  echo "ERROR: unsafe candidate-axis temporary child: $job_tmp" >&2
  exit 1
fi
cleanup_candidate_axis_tmp() {{
  if [[ -n "${{job_tmp:-}}" && -d "$job_tmp" && "$(dirname -- "$job_tmp")" == "$temp_parent" && "$(basename -- "$job_tmp")" == identity_candidate_axis_* ]]; then
    rm -rf -- "$job_tmp"
  fi
}}
trap cleanup_candidate_axis_tmp EXIT
score_command=(
  {shlex.quote(scorer)}
  --samples {shlex.quote(prefix + ".samples")}
  --candidate_manifest {shlex.quote(pair_manifest)}
  --pileup-sites {shlex.quote(prefix + ".pileup_sites.tsv.gz")}
  --pileup-observations {shlex.quote(prefix + ".pileup_obs.tsv.gz")}
  --candidate-axis-output {shlex.quote(raw_output)}
  --candidate-axis-temp-dir "$job_tmp"
  --libname lib{lib_num}
  --error_ref {parameters["error_ref"]}
  --error_alt {parameters["error_alt"]}
  --min_evidence {parameters["min_evidence"]}
  --poor-fit-residual {parameters["poor_fit_residual"]}
)
printf -v score_command_text '%q ' "${{score_command[@]}}"
provenance_common=(
  --output {shlex.quote(provenance)}
  --library lib{lib_num}
  --command "$score_command_text"
  --input {shlex.quote("pair_manifest=" + pair_manifest)}
  --input {shlex.quote("pair_summary=" + pair_summary)}
  --input {shlex.quote("samples=" + prefix + ".samples")}
  --input {shlex.quote("pileup_sites=" + prefix + ".pileup_sites.tsv.gz")}
  --input {shlex.quote("pileup_observations=" + prefix + ".pileup_obs.tsv.gz")}
  --scorer-binary {shlex.quote(scorer)}
  --temp-root "$job_tmp"
  --error-ref {parameters["error_ref"]}
  --error-alt {parameters["error_alt"]}
  --min-evidence {parameters["min_evidence"]}
  --poor-fit-residual {parameters["poor_fit_residual"]}
)
"${{score_command[@]}}"
python3 -B {shlex.quote(aggregate_helper)} score-provenance \\
  "${{provenance_common[@]}}" --raw-output {shlex.quote(raw_output)}
test -s {shlex.quote(raw_output)}
test -s {shlex.quote(provenance)}
'''
    return core._write_candidate_axis_sbatch(
        f"IDENTITY_CANDIDATE_AXIS_SCORE_lib{lib_num}", body, args, dep_job_ids,
        logical_dependencies=(f"IDENTITY_CANDIDATE_AXIS_PAIRS_lib{lib_num}",),
        cpus=1, mem="64G",
        modules=("miniforge/3", "genomics-base/latest", "htslib/1.20", "cellbouncer/dev"),
        commands=(
            "tetra_score_calls", "python3", "realpath", "mktemp",
            "dirname", "basename", "rm"))


def generate_identity_candidate_axis_aggregate_script(lib_nums, args, dep_job_ids):
    paths = core._candidate_axis_paths(args)
    helper = core._identity_helper("identity_candidate_axis_aggregate.py")
    v6_arg = ""
    if args.identity_candidate_axis_v6_3_root:
        v6_root = os.path.abspath(args.identity_candidate_axis_v6_3_root)
        if all(os.path.isfile(os.path.join(v6_root, name)) for name in (
                "cell_swap_identity_scores.tsv.gz",
                "review_only_identity_scores.tsv.gz")):
            v6_arg = " --v6-3-root " + shlex.quote(v6_root)
    targeted = ""
    if args.identity_candidate_axis_event_id:
        targeted = (
            f' --event-id {shlex.quote(args.identity_candidate_axis_event_id)}'
            f' --proposed-identity {shlex.quote(args.identity_candidate_axis_proposal)}'
        )
    libraries = " ".join(str(value) for value in lib_nums)
    body = f'''python3 -B {shlex.quote(helper)} \\
  --identity-root {shlex.quote(os.path.abspath(args.identity_reconciliation_root))} \\
  --libraries {libraries} \\
  --pair-root {shlex.quote(paths["pairs"])} \\
  --score-root {shlex.quote(paths["scorer"])} \\
  --output-root {shlex.quote(paths["aggregate"])}{targeted}{v6_arg}
for output in \\
  candidate_axis_cell_scores.tsv.gz \\
  candidate_axis_event_summary.tsv \\
  candidate_axis_event_strata_summary.tsv \\
  candidate_axis_event_scope_summary.tsv \\
  candidate_axis_applied_vs_retained_contrast.tsv \\
  candidate_axis_pair_exclusions.tsv.gz \\
  candidate_axis_provenance.tsv \\
  candidate_axis_run_summary.tsv \\
  candidate_axis_output_manifest.tsv; do
  test -s {shlex.quote(paths["aggregate"])}"/$output"
done
'''
    return core._write_candidate_axis_sbatch(
        "IDENTITY_CANDIDATE_AXIS_AGGREGATE", body, args, dep_job_ids,
        logical_dependencies=tuple(
            [f"IDENTITY_CANDIDATE_AXIS_PAIRS_lib{value}" for value in lib_nums]
            + [f"IDENTITY_CANDIDATE_AXIS_SCORE_lib{value}" for value in lib_nums]
        ),
        cpus=1, mem="4G")


def generate_identity_mt_script(lib_num, args, dep_job_ids):
    outdir = core.get_identity_subdir(args, "mt")
    outprefix = os.path.join(outdir, f"lib{lib_num}")
    score = core.get_mt_identity_score_path(lib_num, args)
    cand = core.get_identity_candidate_path(lib_num, args)
    bam = core.get_bam_path(lib_num) or os.path.join(core.get_lib_dir(lib_num), "gex.bam")
    binary = os.path.join(core.SOFTWARE_BIN, "mt_identity_score")
    optional = core._identity_helper("identity_reconciliation.py")
    required = "1" if args.identity_require_mt else "0"
    cmd = (
        f'"{binary}" --bam "{bam}" --vcf "{args.mt_panel}" --candidate_manifest "{cand}" '
        f'--library_id "lib{lib_num}" --site_manifest "{args.mt_site_manifest}" '
        f'--haplotype_groups "{args.mt_haplotype_groups}" --haplotype_pairwise "{args.mt_haplotype_pairwise}" '
        f'--output_prefix "{outprefix}" --threads "${{SLURM_CPUS_PER_TASK}}"')
    body = f'''mkdir -p "{outdir}"
required={required}
missing=0
for f in "{binary}" "{bam}" "{args.mt_panel}" "{args.mt_site_manifest}" "{args.mt_haplotype_pairwise}"; do
    [[ -s "$f" ]] || missing=1
done
if [[ "$missing" -ne 0 ]]; then
    if [[ "$required" -eq 1 ]]; then echo "ERROR: required mitochondrial identity evidence input missing"; exit 1; fi
    python3 "{optional}" optional-status --candidate-manifest "{cand}" --modality mt --status MT_UNAVAILABLE --output "{score}"
    exit 0
fi
echo "MT_IDENTITY_SCORE lib{lib_num}: one RNA chrM pass; ambient RNA is not an input"
{cmd}
test -s "{score}"
'''
    return core._write_identity_sbatch(
        f"identity_mt_lib{lib_num}", body, dep_job_ids,
        cpus=4, mem=args.identity_mt_memory, time="1-00:00:00")


def generate_identity_atac_script(lib_num, args, dep_job_ids):
    outdir = core.get_identity_subdir(args, "atac")
    cand = core.get_identity_candidate_path(lib_num, args)
    final_score = core.get_atac_identity_score_path(lib_num, args)
    optional = core._identity_helper("identity_reconciliation.py")
    if args.identity_evidence_mode == "rna":
        body = f'''mkdir -p "{outdir}"
python3 "{optional}" optional-status --candidate-manifest "{cand}" --modality atac --status ATAC_NOT_REQUESTED --output "{final_score}"
'''
        return core._write_identity_sbatch(f"identity_atac_not_requested_lib{lib_num}", body, dep_job_ids, cpus=1, mem="2G", time="1:00:00")

    atac_bam = core.get_identity_atac_bam(lib_num, args)
    atac_panel = args.atac_panel or ""
    demux_prefix = core.get_demux_prefix(lib_num)
    count_prefix = os.path.join(outdir, f"lib{lib_num}.atac_count")
    raw_score = os.path.join(outdir, f"lib{lib_num}.atac_identity_scores.raw.tsv.gz")
    qc = count_prefix + ".atac_qc.tsv"
    explicit_map = core._identity_expand_path(args.atac_barcode_map, lib_num) if args.atac_barcode_map else ""
    auto_map = ""
    rna_w = ""
    atac_w = ""
    if not explicit_map and args.rna_barcode_whitelist and args.atac_barcode_whitelist:
        auto_map = os.path.join(outdir, f"lib{lib_num}.atac_to_rna_barcodes.tsv")
        rna_w = core._identity_expand_path(args.rna_barcode_whitelist, lib_num)
        atac_w = core._identity_expand_path(args.atac_barcode_whitelist, lib_num)

    main_panel = core.VCF_SOURCE_PATHS["interindiv_20M"]
    rna_bam = core.get_bam_path(lib_num) or os.path.join(core.get_lib_dir(lib_num), "gex.bam")
    filtered = core.get_filtered_barcodes(lib_num)
    demux = os.path.join(core.SOFTWARE_BIN, "demux_parallel")
    scorer = os.path.join(core.SOFTWARE_BIN, "tetra_score_calls")
    finalizer = core._identity_helper("identity_reconciliation.py")
    het_arg = f'--atac_het_vcf "{args.atac_het_panel}"' if args.atac_het_panel else ""
    base_cmd = (
        f'"{demux}" -b "{rna_bam}" -o "{count_prefix}" --vcf "{main_panel}" -f '
        f'--barcodes "{filtered}" --atac_bam "{atac_bam}" --atac_vcf "{atac_panel}" '
        f'{het_arg} --reuse_counts --skip_assignment -t "${{SLURM_CPUS_PER_TASK}}"'
    )
    direct_or_mapped = ""
    final_map_arg = ""
    if explicit_map:
        final_map_arg = f'--barcode-map "{explicit_map}"'
        direct_or_mapped = f'''if [[ ! -s "{explicit_map}" ]]; then
    python3 "{optional}" optional-status --candidate-manifest "{cand}" --modality atac --status ATAC_UNAVAILABLE --output "{final_score}"
    exit 0
fi
if ! {base_cmd} --atac_barcode_map "{explicit_map}"; then
    echo "ERROR: demux_parallel failed while counting requested ATAC evidence for lib{lib_num}" >&2
    exit 1
fi'''
    elif auto_map:
        final_map_arg = f'--barcode-map "{auto_map}"'
        direct_or_mapped = f'''# Auto mode: try the expected direct RNA barcode namespace first. If that
# overlap is inadequate, deterministically construct the paired-whitelist map
# and retry in mapped mode. A final counting failure is a failed job.
if ! {base_cmd}; then
    rm -f "{count_prefix}.atac.counts" "{qc}"
    if [[ ! -s "{rna_w}" || ! -s "{atac_w}" ]] || \\
       ! python3 "{core._identity_helper("identity_reconciliation.py")}" atac-barcode-map --rna-whitelist "{rna_w}" --atac-whitelist "{atac_w}" --output "{auto_map}"; then
        python3 "{optional}" optional-status --candidate-manifest "{cand}" --modality atac --status ATAC_UNAVAILABLE --output "{final_score}"
        exit 0
    fi
    if ! {base_cmd} --atac_barcode_map "{auto_map}"; then
        echo "ERROR: demux_parallel failed while counting mapped ATAC evidence for lib{lib_num}" >&2
        exit 1
    fi
fi'''
    else:
        direct_or_mapped = f'''if ! {base_cmd}; then
    echo "ERROR: demux_parallel failed while counting requested ATAC evidence for lib{lib_num}" >&2
    exit 1
fi'''

    body = f'''mkdir -p "{outdir}"
if [[ -z "{atac_panel}" || ! -s "{atac_bam}" || ! -s "{main_panel}" || ! -s "{filtered}" ]]; then
    python3 "{optional}" optional-status --candidate-manifest "{cand}" --modality atac --status ATAC_UNAVAILABLE --output "{final_score}"
    exit 0
fi
ln -sfn "{demux_prefix}.counts" "{count_prefix}.counts"
ln -sfn "{demux_prefix}.samples" "{count_prefix}.samples"
{direct_or_mapped}
if ! "{scorer}" --counts "{count_prefix}.atac.counts" --samples "{demux_prefix}.samples" --assignments "{demux_prefix}.assignments" --candidate_manifest "{cand}" --score-prefix atac --output "{raw_score}"; then
    python3 "{optional}" optional-status --candidate-manifest "{cand}" --modality atac --status ATAC_INSUFFICIENT --output "{final_score}"
    exit 0
fi
python3 "{finalizer}" atac-finalize --scores "{raw_score}" --qc "{qc}" --output "{final_score}" {final_map_arg}
test -s "{final_score}"
'''
    return core._write_identity_sbatch(f"identity_atac_lib{lib_num}", body, dep_job_ids, cpus=8, mem="64G", time="1-00:00:00")


def generate_identity_reconcile_script(lib_nums, args, dep_job_ids):
    helper = core._identity_helper("identity_reconciliation.py")
    libs = " ".join(str(x) for x in lib_nums)
    decisions = core.get_identity_subdir(args, "decisions")
    reports = core.get_identity_subdir(args, "reports")
    auto = "--auto-apply" if args.identity_auto_apply else ""
    atac_arg = (
        f'--atac-root "{core.get_identity_subdir(args, "atac")}" '
        if args.identity_evidence_mode == "rna-atac" else ""
    )
    body = f'''mkdir -p "{decisions}" "{reports}"
echo "IDENTITY_RECONCILE: two-pass event context then one decision pass"
python3 "{helper}" reconcile --libraries {libs} --metadata-root "{core.get_identity_subdir(args, 'metadata')}" --candidate-root "{core.get_identity_subdir(args, 'candidates')}" --doublet-context-root "{core.get_identity_subdir(args, 'doublet_context')}" --nuclear-root "{core.get_identity_subdir(args, 'nuclear')}" --mt-root "{core.get_identity_subdir(args, 'mt')}" {atac_arg}--nn-root "{core.PLOIDY_CALLS_ROOT}" --refined-root "{core.TETRA_REFINE_ROOT}" --refined-optional --audit-root "{args.identity_audit_root}" --demux-root "{core.get_demux_mapping_root()}" --panel-metadata "{core.PANEL_METADATA}" --panel-distinguishability "{os.path.join(core.get_identity_subdir(args, 'metadata'), 'nuclear_panel_distinguishability.tsv')}" --output-root "{decisions}" --reports-root "{reports}" --evidence-mode {args.identity_evidence_mode} --write-reconciled-assignments {auto}
test -s "{os.path.join(decisions, 'all_libraries.reconciled_cells.tsv.gz')}"
'''
    return core._write_identity_sbatch(
        "identity_reconcile", body, dep_job_ids, cpus=1, mem="16G")


def generate_identity_validate_script(lib_nums, args, dep_job_ids):
    helper = core._identity_helper("validate_identity_reconciliation.py")
    libs = " ".join(str(x) for x in lib_nums)
    validation = core.get_identity_subdir(args, "validation")
    atac_root = (
        core.get_identity_subdir(args, "atac")
        if args.identity_evidence_mode == "rna-atac" else "")
    body = f'''mkdir -p "{validation}"
echo "IDENTITY_VALIDATE: structural invariants; unresolved scientific evidence is nonfatal"
python3 "{helper}" --libraries {libs} --demux-root "{core.get_demux_mapping_root()}" --metadata-root "{core.get_identity_subdir(args, 'metadata')}" --candidate-root "{core.get_identity_subdir(args, 'candidates')}" --doublet-context-root "{core.get_identity_subdir(args, 'doublet_context')}" --nuclear-root "{core.get_identity_subdir(args, 'nuclear')}" --mt-root "{core.get_identity_subdir(args, 'mt')}" --atac-root "{atac_root}" --decisions-root "{core.get_identity_subdir(args, 'decisions')}" --reports-root "{core.get_identity_subdir(args, 'reports')}" --evidence-mode {args.identity_evidence_mode} --output-root "{validation}"
'''
    return core._write_identity_sbatch(
        "identity_validate", body, dep_job_ids, cpus=1, mem="12G")


def generate_identity_finalize_script(lib_nums, args, candidate_axis_root, frozen_ambient_root, four_arm_root, dep_job_ids, checkpoint_only):
    helper = core._identity_helper("identity_reconciliation.py")
    validator = core._identity_helper("validate_identity_reconciliation.py")
    libraries = " ".join(str(value) for value in lib_nums)
    final_root = os.path.abspath(args.identity_reconciliation_root)
    aggregate = os.path.join(final_root, "aggregate")
    final_assignments = os.path.join(final_root, "final_assignments")
    validation = core.get_identity_subdir(args, "validation")
    atac_root = (
        core.get_identity_subdir(args, "atac")
        if args.identity_evidence_mode == "rna-atac" else "")
    optional = ""
    for option, value in (
            ("candidate-axis-root", candidate_axis_root),
            ("frozen-ambient-root", frozen_ambient_root),
            ("four-arm-root", four_arm_root),
            ("review-input", args.identity_review_input)):
        if value:
            optional += f" --{option} {shlex.quote(os.path.abspath(value))}"
    if checkpoint_only:
        optional += " --checkpoint-only"
    assignment_tests = "\n".join(
        f'test -s {shlex.quote(os.path.join(final_assignments, f"lib{value}.reconciled.assignments"))}'
        for value in lib_nums)
    body = f'''export MPLCONFIGDIR="${{SLURM_TMPDIR:-/tmp}}/matplotlib-${{SLURM_JOB_ID:-$$}}"
mkdir -p "$MPLCONFIGDIR" {shlex.quote(aggregate)} {shlex.quote(final_assignments)}
python3 - <<'PY'
import matplotlib
PY
echo "IDENTITY_FINALIZE: three-state assignment contract and canonical exports"
python3 -B {shlex.quote(helper)} finalize \\
  --libraries {libraries} \\
  --demux-root {shlex.quote(core.get_demux_mapping_root())} \\
  --candidate-root {shlex.quote(core.get_identity_subdir(args, "candidates"))} \\
  --decisions-root {shlex.quote(core.get_identity_subdir(args, "decisions"))} \\
  --evidence-mode {shlex.quote(args.identity_evidence_mode)} \\
  --run-id {shlex.quote(core.ORCHESTRATOR_RELEASE)} \\
  --output-root {shlex.quote(aggregate)} \\
  --figure-root {shlex.quote(os.path.abspath(args.reconciliation_figure_root))}{optional}
for output in \\
  identity_reconciliation_final_cells.tsv.gz \\
  identity_assignments.tsv.gz \\
  identity_assignment_status_summary.tsv \\
  identity_applied_changes.tsv \\
  identity_review_needed.tsv.gz \\
  identity_review_transition_summary.tsv \\
  identity_reconciliation_downstream_safe_cells.tsv.gz \\
  identity_reconciliation_held_changed_audit.tsv.gz \\
  identity_reconciliation_held_changed_transition_summary.tsv \\
  identity_reconciliation_joint_supported_held_transitions.tsv \\
  identity_reconciliation_candidate_audit.tsv.gz \\
  identity_reconciliation_final_events.tsv \\
  identity_reconciliation_review_queue.tsv.gz \\
  identity_reconciliation_run_summary.tsv; do
  test -s {shlex.quote(aggregate)}/"$output"
done
{assignment_tests}
test -s {shlex.quote(os.path.join(os.path.abspath(args.reconciliation_figure_root), "identity_reconciliation_joint_supported_held_transitions.png"))}
test -s {shlex.quote(os.path.join(os.path.abspath(args.reconciliation_figure_root), "identity_assignment_status.png"))}
test -s {shlex.quote(os.path.join(os.path.abspath(args.reconciliation_figure_root), "identity_line_changes.png"))}
echo "IDENTITY_FINALIZE_VALIDATE: verify three-state derivation and canonical exports"
python3 -B {shlex.quote(validator)} \\
  --libraries {libraries} \\
  --demux-root {shlex.quote(core.get_demux_mapping_root())} \\
  --metadata-root {shlex.quote(core.get_identity_subdir(args, "metadata"))} \\
  --candidate-root {shlex.quote(core.get_identity_subdir(args, "candidates"))} \\
  --doublet-context-root {shlex.quote(core.get_identity_subdir(args, "doublet_context"))} \\
  --nuclear-root {shlex.quote(core.get_identity_subdir(args, "nuclear"))} \\
  --mt-root {shlex.quote(core.get_identity_subdir(args, "mt"))} \\
  --atac-root {shlex.quote(atac_root)} \\
  --decisions-root {shlex.quote(core.get_identity_subdir(args, "decisions"))} \\
  --reports-root {shlex.quote(core.get_identity_subdir(args, "reports"))} \\
  --evidence-mode {shlex.quote(args.identity_evidence_mode)} \\
  --final-root {shlex.quote(final_root)} \\
  --figure-root {shlex.quote(os.path.abspath(args.reconciliation_figure_root))} \\
  --output-root {shlex.quote(validation)}
'''
    return core._write_identity_sbatch(
        "identity_finalize", body, dep_job_ids, cpus=1, mem="64G",
        modules=("miniforge/3", "genomics-base/latest"),
        commands=("python3",))


def generate_identity_final_evidence_planner_script(lib_nums, args, dep_job_ids, reuse_only, fill_missing, fill_scope_libraries):
    worker_args = dict(vars(args))
    if args.identity_evidence_mode == "rna":
        for field in (
                "identity_atac_root", "identity_atac_bam_template",
                "atac_panel", "atac_het_panel", "atac_barcode_map",
                "rna_barcode_whitelist", "atac_barcode_whitelist"):
            worker_args[field] = None
    payload = json.dumps({
        "libraries": list(lib_nums),
        "args": worker_args,
        "reuse_only": bool(reuse_only),
        "fill_missing": bool(fill_missing),
        "fill_scope_libraries": [
            int(value) for value in (fill_scope_libraries or ())],
    }, sort_keys=True, separators=(",", ":"))
    stage_name = (
        "IDENTITY_FINAL_EVIDENCE_ONLY" if reuse_only
        else "IDENTITY_FINAL_EVIDENCE")
    body = f'''echo "{stage_name}: enumerate validated events and submit only applicable evidence jobs"
python3 -B {shlex.quote(os.path.abspath(core.__file__))} \\
  --_identity-final-evidence-worker {shlex.quote(payload)}
'''
    return core._write_identity_sbatch(
        stage_name.lower(), body, dep_job_ids,
        cpus=1, mem="4G",
        modules=("miniforge/3", "genomics-base/latest"),
        commands=("python3", "sbatch"))


def generate_ambient_validation_profile_script(lib_num, plan, force):
    """Generate the single production-roster empty-drop profile job."""
    binary = os.path.join(core.SOFTWARE_BIN, "tet_ambient_profile")
    job_name = f"ambV_profile_lib{lib_num}"
    log_dir = os.path.join(
        core.get_log_dir(), "AMBIENT_VALIDATE", f"lib{lib_num}")
    script_path = os.path.join(core.get_script_dir(), f"{job_name}.sbatch")
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(core.get_script_dir(), exist_ok=True)
    os.makedirs(plan["profile_dir"], exist_ok=True)
    skip_block = ""
    if not force and core.ambient_validation_profile_outputs_complete(plan):
        skip_block = (
            'echo "Matching fixed empty-drop profile already exists; skipping"\n'
            "exit 0")
    production_run = f'''echo "Fitting deterministic production empty-drop profile"
rm -f "{plan['fixed_profile']}" "{plan['fixed_diagnostics']}"
"{binary}" -o "{plan['raw_prefix']}" \\
  --filtered_barcodes "{core.get_filtered_barcodes(lib_num)}" \\
  --interindividual --condf "{plan['raw_prefix']}.condf" \\
  --ids "{plan['production_roster']}" \\
  --max_empty {core.AMBIENT_VALIDATION_PROFILE_MAX_EMPTY} \\
  --seed {core.AMBIENT_VALIDATION_PROFILE_SEED} \\
  --profile_starts {core.AMBIENT_VALIDATION_PROFILE_STARTS} \\
  --bootstrap 0 --output "{plan['fixed_profile']}" \\
  --diagnostics "{plan['fixed_diagnostics']}" \\
  -T "${{SLURM_CPUS_PER_TASK}}"'''
    script = f'''#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --chdir={core.AGGREGATE_ROOT}
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_validation_profile_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_validation_profile_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block(core.AMBIENT_PYTHON_MODULES + ("htslib/1.20", "cellbouncer/dev"))}
mkdir -p "{plan['profile_dir']}"
{core._ambient_validation_plan_guard_shell(plan)}
{skip_block}

"{binary}" --help 2>&1 | grep -F -- "--profile_starts" >/dev/null || {{
    echo "ERROR: deployed tet_ambient_profile lacks --profile_starts" >&2
    exit 2
}}
"{binary}" --version 2>&1 | grep -F "v{core.AMBIENT_PROFILE_REQUIRED_VERSION}" >/dev/null || {{
    echo "ERROR: deployed tet_ambient_profile must be v{core.AMBIENT_PROFILE_REQUIRED_VERSION}" >&2
    exit 2
}}

{production_run}
awk '
    NR == FNR {{if (NF && $1 !~ /^#/) allowed[$1]=1; next}}
    NF >= 2 {{
        if (!($1 in allowed)) {{
            printf "ERROR: non-production donor %s entered fixed profile\\n", $1 > "/dev/stderr"
            bad=1
        }}
        observed[$1]=1
        mass += $2
    }}
    END {{
        for (donor in allowed) if (!(donor in observed)) {{
            printf "ERROR: production donor %s is absent from fixed profile\\n", donor > "/dev/stderr"
            bad=1
        }}
        if (!(mass > 0.999 && mass < 1.001)) {{
            printf "ERROR: fixed profile mass sum is %.12g, expected 1\\n", mass > "/dev/stderr"
            bad=1
        }}
        exit bad
    }}
' "{plan['production_roster']}" "{plan['fixed_profile']}"

test -s "{plan['fixed_profile']}"
test -s "{plan['fixed_diagnostics']}"
profile_starts_successful=$(awk -F '\t' \
  '$1 == "profile_starts_successful" {{print int($2); exit}}' \
  "{plan['fixed_diagnostics']}")
if [[ -z "$profile_starts_successful" ]] || \
   (( profile_starts_successful < {core.AMBIENT_VALIDATION_PROFILE_MIN_SUCCESSFUL_STARTS} )); then
    echo "ERROR: no successful ambient-profile optimization start was recorded" >&2
    exit 1
fi
if (( profile_starts_successful < {core.AMBIENT_VALIDATION_PROFILE_STARTS} )); then
    echo "WARNING: ambient profile completed with $profile_starts_successful of {core.AMBIENT_VALIDATION_PROFILE_STARTS} requested starts; using the best successful fit" >&2
fi
echo "AMBIENT_VALIDATE fixed profile complete for lib{lib_num}"
'''
    core._ambient_write_text(script_path, script, executable=True)
    return script_path


def generate_ambient_validation_fixed_script(lib_num, cond, args, plan, dep_job_id, force):
    if cond["mode"] not in (1, 3):
        raise ValueError(
            f"AMBIENT_VALIDATE supports individual modes 1/3; "
            f"{cond['abbrev']} has mode {cond['mode']}")
    job_name = f"ambV_fixed_{cond['abbrev']}_lib{lib_num}"
    log_dir = os.path.join(
        core.get_log_dir(), "AMBIENT_VALIDATE", cond["abbrev"], f"lib{lib_num}")
    script_path = os.path.join(core.get_script_dir(), f"{job_name}.sbatch")
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(core.get_script_dir(), exist_ok=True)
    dep_line = (
        f"#SBATCH --dependency=afterok:{dep_job_id}"
        if dep_job_id else "")
    blocks = []
    for arm_key, fixed_spec in core.AMBIENT_VALIDATION_FIXED_ARMS.items():
        source_arm = fixed_spec["source_arm"]
        arm_inputs = core.identity_ambient_arm_inputs(lib_num, source_arm)
        prefix = core.get_ambient_validation_fixed_prefix(
            lib_num, cond["abbrev"], arm_key,
            args.reconciliation_candidate_set)
        command = core.build_contam_command(
            lib_num, cond, assignment_source=source_arm,
            out_prefix_override=prefix,
            fixed_ambient=plan["fixed_profile"])
        required_suffixes = [
            ".contam_prof", ".contam_rate", ".allele_ratio",
            ".contam_diagnostics.tsv", ".cell_source_profile.tsv",
            ".profile_fit_diagnostics.tsv", ".condf_coverage.tsv",
            ".run_contract.json", ".decontam.assignments", ".model_fit.tsv",
        ]
        if cond.get("runner") == "geometry_gated":
            required_suffixes.append(".geometry_gate_audit.tsv")
        completion_tests = " && ".join(
            f'[[ -s "{prefix}{suffix}" ]]'
            for suffix in required_suffixes)
        required_output_tests = "\n".join(
            f'test -s "{prefix}{suffix}"'
            for suffix in required_suffixes)
        cleanup = (
            f'rm -f {core._ambient_validation_output_cleanup(prefix)}\n'
            f'rm -f "{prefix}.geometry_base_endpoint".* '
            f'"{prefix}.geometry_fallback_endpoint".*')
        contract = prefix + ".fixed_ambient_validation_arm.tsv"
        run_body = f'''{cleanup}
ln -sfn "{plan['demux_prefix']}.counts" "{prefix}.counts"
ln -sfn "{plan['demux_prefix']}.condf" "{prefix}.condf"
ln -sfn "{plan['demux_prefix']}.samples" "{prefix}.samples"
ln -sfn "{arm_inputs['assignments']}" "{prefix}.assignments"
{command}
grep -q $'^ambient_profile_fixed\\ttrue$' "{prefix}.model_fit.tsv" || {{
    echo "ERROR: fixed ambient profile was not retained for {fixed_spec['arm']}" >&2
    exit 3
}}
fixed_profile_sha256=$(sha256sum "{plan['fixed_profile']}" | awk '{{print $1}}')
printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \
  'library' 'condition' 'arm' 'arm_key' 'fixed_profile' 'fixed_profile_sha256' 'validation_plan_fingerprint' \
  'lib{lib_num}' '{cond['abbrev']}' '{fixed_spec['arm']}' '{arm_key}' \
  '{plan['fixed_profile']}' "$fixed_profile_sha256" '{plan['plan_fingerprint']}' > "{contract}"
{required_output_tests}
'''
        if force:
            execution = run_body
        else:
            execution = f'''if {completion_tests} && \
   [[ -s "{prefix}.fixed_ambient_validation_arm.tsv" ]] && \
   grep -q $'^ambient_profile_fixed\\ttrue$' "{prefix}.model_fit.tsv"; then
    current_fixed_sha256=$(sha256sum "{plan['fixed_profile']}" | awk '{{print $1}}')
    if awk -F '\\t' -v sha="$current_fixed_sha256" '
        NR == 1 {{for (i=1; i<=NF; i++) col[$i]=i; next}}
        NR == 2 {{
            rows++
            ok=(col["fixed_profile_sha256"] &&
                $(col["fixed_profile_sha256"]) == sha)
        }}
        NR > 2 {{rows++}}
        END {{exit !(ok && rows == 1)}}
    ' "{contract}"; then
        echo "Complete {fixed_spec['short_label']} output uses the same frozen profile; skipping"
    else
        echo "Existing {fixed_spec['short_label']} output uses a stale profile; rebuilding"
{run_body}
    fi
else
{run_body}
fi
'''
        block = f'''echo "Running {fixed_spec['label']}"
mkdir -p "{os.path.dirname(prefix)}"
{execution}
'''
        blocks.append(block)
    script = f'''#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --chdir={core.AGGREGATE_ROOT}
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_validation_fixed_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_validation_fixed_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
test -s "{plan['fixed_profile']}"
{core._ambient_validation_plan_guard_shell(plan)}
{chr(10).join(blocks)}
echo "AMBIENT_VALIDATE frozen-profile rescoring complete for {cond['abbrev']} lib{lib_num}"
'''
    core._ambient_write_text(script_path, script, executable=True)
    return script_path


def generate_ambient_validation_aggregate_script(args, cond_list, plans, fixed_job_ids):
    output_root = os.path.join(
        core.get_ambient_plot_run_dir(args, cond_list), "fixed_profile_validation")
    libraries = []
    applicability = []
    for lib_num, plan in sorted(plans.items()):
        applicable = bool(plan.get("applicable"))
        applicability.append({
            "library": f"lib{lib_num}",
            "applicable": "yes" if applicable else "no",
            "targets": ";".join(plan.get("targets_list", ())) or "NA",
            "reason": plan.get("skip_reason", "") or "applied donor addition",
            "fixed_profile": plan.get("fixed_profile", "") or "NA",
            "plan_fingerprint": plan.get("plan_fingerprint", "") or "NA",
        })
        if not applicable:
            continue
        conditions = {}
        for cond in cond_list:
            condition = cond["abbrev"]
            conditions[condition] = {
                "E": core.get_ambient_validation_fixed_prefix(
                    lib_num, condition, "demux_fixed_empty") + ".contam_rate",
                "F": core.get_ambient_validation_fixed_prefix(
                    lib_num, condition, "reconciled_fixed_empty") + ".contam_rate",
            }
        libraries.append({
            "library": lib_num,
            "targets": plan["targets_list"],
            "scrutiny_cells": plan["scrutiny_cells"],
            "fixed_profile": plan["fixed_profile"],
            "plan_fingerprint": plan["plan_fingerprint"],
            "conditions": conditions,
        })
    spec = {
        "worker_kind": "ambient_validation",
        "output_root": output_root,
        "libraries": libraries,
        "applicability": applicability,
    }
    slug = hashlib.sha256(json.dumps(
        spec, sort_keys=True).encode("utf-8")).hexdigest()[:10]
    spec_path = os.path.join(
        core.get_script_dir(), f"ambient_validate_{slug}.worker.json")
    core._ambient_write_json(spec_path, spec)
    job_name = f"ambV_aggregate_{slug}"
    log_dir = os.path.join(core.get_log_dir(), "AMBIENT_VALIDATE")
    script_path = os.path.join(core.get_script_dir(), f"{job_name}.sbatch")
    dep_line = core._ambient_dependency_line(fixed_job_ids)
    script = f'''#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --chdir={core.AGGREGATE_ROOT}
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_validation_aggregate_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_validation_aggregate_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
module purge
{chr(10).join(f'module load {module}' for module in core.AMBIENT_PYTHON_MODULES)}
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
free -h || true
export MPLCONFIGDIR="${{SLURM_TMPDIR:-/tmp}}/matplotlib-${{SLURM_JOB_ID:-$$}}"
mkdir -p "$MPLCONFIGDIR"
python3 "{core.AMBIENT_FIGURES_SCRIPT}" --spec "{spec_path}"
test -s "{os.path.join(output_root, 'fixed_profile_validation_summary.json')}"
test -d "{os.path.join(output_root, 'figures')}"
python3 "{os.path.abspath(core.__file__)}" --_publish-figure-shortcut \
  ambient_validation "{os.path.join(output_root, 'figures')}" \
  "{os.path.abspath(core.AGGREGATE_ROOT)}"
'''
    os.makedirs(log_dir, exist_ok=True)
    core._ambient_write_text(script_path, script, executable=True)
    return {
        "script": script_path, "spec": spec_path,
        "output_root": output_root,
    }


def generate_ambient_swap_profile_script(lib_num, plan, force):
    """Generate one candidate-roster empty-drop profile job."""
    binary = os.path.join(core.SOFTWARE_BIN, "tet_ambient_profile")
    job_name = f"ambS_profile_lib{lib_num}"
    log_dir = os.path.join(
        core.get_log_dir(), "AMBIENT_SWAP_TEST", f"lib{lib_num}")
    script_path = os.path.join(core.get_script_dir(), f"{job_name}.sbatch")
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(core.get_script_dir(), exist_ok=True)
    os.makedirs(plan["profile_dir"], exist_ok=True)
    skip_block = ""
    if not force and core.ambient_validation_profile_outputs_complete(plan):
        skip_block = (
            'echo "Matching candidate-roster profile already exists; skipping"\n'
            "exit 0")
    script = f'''#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --chdir={core.AGGREGATE_ROOT}
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_swap_profile_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_swap_profile_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block(core.AMBIENT_PYTHON_MODULES + ("htslib/1.20", "cellbouncer/dev"))}
mkdir -p "{plan['profile_dir']}"
{core._ambient_validation_plan_guard_shell(plan)}
{skip_block}

"{binary}" --help 2>&1 | grep -F -- "--profile_starts" >/dev/null || {{
    echo "ERROR: deployed tet_ambient_profile lacks --profile_starts" >&2
    exit 2
}}
"{binary}" --version 2>&1 | grep -F "v{core.AMBIENT_PROFILE_REQUIRED_VERSION}" >/dev/null || {{
    echo "ERROR: deployed tet_ambient_profile must be v{core.AMBIENT_PROFILE_REQUIRED_VERSION}" >&2
    exit 2
}}

echo "Fitting deterministic candidate-roster empty-drop profile"
rm -f "{plan['fixed_profile']}" "{plan['fixed_diagnostics']}"
"{binary}" -o "{plan['raw_prefix']}" \
  --filtered_barcodes "{core.get_filtered_barcodes(lib_num)}" \
  --interindividual --condf "{plan['raw_prefix']}.condf" \
  --ids "{plan['production_roster']}" \
  --max_empty {core.AMBIENT_VALIDATION_PROFILE_MAX_EMPTY} \
  --seed {core.AMBIENT_VALIDATION_PROFILE_SEED} \
  --profile_starts {core.AMBIENT_VALIDATION_PROFILE_STARTS} \
  --bootstrap 0 --output "{plan['fixed_profile']}" \
  --diagnostics "{plan['fixed_diagnostics']}" \
  -T "${{SLURM_CPUS_PER_TASK}}"

awk '
    NR == FNR {{if (NF && $1 !~ /^#/) allowed[$1]=1; next}}
    NF >= 2 {{
        if (!($1 in allowed)) {{
            printf "ERROR: non-roster donor %s entered fixed profile\\n", $1 > "/dev/stderr"
            bad=1
        }}
        observed[$1]=1
        mass += $2
    }}
    END {{
        for (donor in allowed) if (!(donor in observed)) {{
            printf "ERROR: roster donor %s is absent from fixed profile\\n", donor > "/dev/stderr"
            bad=1
        }}
        if (!(mass > 0.999 && mass < 1.001)) {{
            printf "ERROR: fixed profile mass sum is %.12g, expected 1\\n", mass > "/dev/stderr"
            bad=1
        }}
        exit bad
    }}
' "{plan['production_roster']}" "{plan['fixed_profile']}"

test -s "{plan['fixed_profile']}"
test -s "{plan['fixed_diagnostics']}"
profile_starts_successful=$(awk -F '\t' \
  '$1 == "profile_starts_successful" {{print int($2); exit}}' \
  "{plan['fixed_diagnostics']}")
if [[ -z "$profile_starts_successful" ]] || \
   (( profile_starts_successful < {core.AMBIENT_VALIDATION_PROFILE_MIN_SUCCESSFUL_STARTS} )); then
    echo "ERROR: no successful ambient-profile optimization start was recorded" >&2
    exit 1
fi
if (( profile_starts_successful < {core.AMBIENT_VALIDATION_PROFILE_STARTS} )); then
    echo "WARNING: ambient profile completed with $profile_starts_successful of {core.AMBIENT_VALIDATION_PROFILE_STARTS} requested starts; using the best successful fit" >&2
fi
echo "AMBIENT_SWAP_TEST fixed profile complete for lib{lib_num}"
'''
    core._ambient_write_text(script_path, script, executable=True)
    return script_path


def generate_ambient_swap_arm_script(lib_num, cond, plan, dep_job_id, force):
    if cond["mode"] not in (1, 3):
        raise ValueError(
            f"AMBIENT_SWAP_TEST supports individual modes 1/3; "
            f"{cond['abbrev']} has mode {cond['mode']}")
    job_name = f"ambS_arms_{cond['abbrev']}_lib{lib_num}"
    log_dir = os.path.join(
        core.get_log_dir(), "AMBIENT_SWAP_TEST", cond["abbrev"],
        f"lib{lib_num}")
    script_path = os.path.join(core.get_script_dir(), f"{job_name}.sbatch")
    os.makedirs(log_dir, exist_ok=True)
    dep_line = (
        f"#SBATCH --dependency=afterok:{dep_job_id}"
        if dep_job_id else "")
    blocks = []
    input_overrides = {
        "receiver_lines": plan["receiver_lines"],
        "ambient_candidates": plan["production_roster"],
    }
    for arm_key, arm_spec in core.AMBIENT_SWAP_TEST_ARMS.items():
        prefix = core.get_ambient_swap_test_arm_prefix(
            lib_num, cond["abbrev"], arm_key, plan["discovery_id"])
        assignments = plan[arm_spec["assignment_key"]]
        profile_mode = arm_spec["profile_mode"]
        fixed_ambient = (
            plan["fixed_profile"] if profile_mode == "fixed" else None)
        expected_fixed_flag = "true" if profile_mode == "fixed" else "false"
        command = core.build_contam_command(
            lib_num, cond, assignment_source="demux",
            out_prefix_override=prefix,
            fixed_ambient=fixed_ambient,
            input_overrides=input_overrides)
        required_suffixes = [
            ".contam_prof", ".contam_rate", ".allele_ratio",
            ".contam_diagnostics.tsv", ".cell_source_profile.tsv",
            ".profile_fit_diagnostics.tsv", ".condf_coverage.tsv",
            ".run_contract.json", ".decontam.assignments",
            ".model_fit.tsv",
        ]
        if cond.get("runner") == "geometry_gated":
            required_suffixes.append(".geometry_gate_audit.tsv")
        completion_tests = " && ".join(
            f'[[ -s "{prefix}{suffix}" ]]'
            for suffix in required_suffixes)
        required_output_tests = "\n".join(
            f'test -s "{prefix}{suffix}"'
            for suffix in required_suffixes)
        cleanup = (
            f'rm -f {core._ambient_validation_output_cleanup(prefix)} '
            f'"{prefix}.ambient_swap_test_arm.tsv"\n'
            f'rm -f "{prefix}.geometry_base_endpoint".* '
            f'"{prefix}.geometry_fallback_endpoint".*')
        contract = prefix + ".ambient_swap_test_arm.tsv"
        run_body = f'''{cleanup}
ln -sfn "{plan['demux_prefix']}.counts" "{prefix}.counts"
ln -sfn "{plan['demux_prefix']}.condf" "{prefix}.condf"
ln -sfn "{plan['demux_prefix']}.samples" "{prefix}.samples"
ln -sfn "{assignments}" "{prefix}.assignments"
{command}
grep -q $'^ambient_profile_fixed\\t{expected_fixed_flag}$' "{prefix}.model_fit.tsv" || {{
    echo "ERROR: unexpected ambient-profile mode for {arm_spec['arm']} ({profile_mode})" >&2
    exit 3
}}
fixed_profile_sha256=$(sha256sum "{plan['fixed_profile']}" | awk '{{print $1}}')
printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \
  'library' 'condition' 'arm' 'arm_key' 'profile_mode' 'reference_fixed_profile' 'reference_fixed_profile_sha256' 'swap_test_plan_fingerprint' \
  'lib{lib_num}' '{cond['abbrev']}' '{arm_spec['arm']}' '{arm_key}' '{profile_mode}' \
  '{plan['fixed_profile']}' "$fixed_profile_sha256" '{plan['plan_fingerprint']}' > "{contract}"
{required_output_tests}
'''
        if force:
            execution = run_body
        else:
            execution = f'''if {completion_tests} && \
   [[ -s "{contract}" ]] && \
   grep -q $'^ambient_profile_fixed\\t{expected_fixed_flag}$' "{prefix}.model_fit.tsv"; then
    current_fixed_sha256=$(sha256sum "{plan['fixed_profile']}" | awk '{{print $1}}')
    if awk -F '\t' -v sha="$current_fixed_sha256" \
        -v mode="{profile_mode}" -v fingerprint="{plan['plan_fingerprint']}" '
        NR == 1 {{for (i=1; i<=NF; i++) col[$i]=i; next}}
        NR == 2 {{
            rows++
            profile_col=(col["reference_fixed_profile_sha256"] ?
                         col["reference_fixed_profile_sha256"] :
                         col["fixed_profile_sha256"])
            mode_ok=(col["profile_mode"] ?
                     $(col["profile_mode"]) == mode : mode == "fixed")
            ok=(mode_ok && profile_col && $(profile_col) == sha &&
                col["swap_test_plan_fingerprint"] &&
                $(col["swap_test_plan_fingerprint"]) == fingerprint)
        }}
        NR > 2 {{rows++}}
        END {{exit !(ok && rows == 1)}}
    ' "{contract}"; then
        echo "Complete {arm_spec['short_label']} output uses the same plan; skipping"
    else
        echo "Existing {arm_spec['short_label']} output uses a stale plan; rebuilding"
{run_body}
    fi
else
{run_body}
fi
'''
        blocks.append(f'''echo "Running {arm_spec['label']}"
mkdir -p "{os.path.dirname(prefix)}"
{execution}
''')
    script = f'''#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --chdir={core.AGGREGATE_ROOT}
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_swap_arm_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_swap_arm_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
test -s "{plan['fixed_profile']}"
{core._ambient_validation_plan_guard_shell(plan)}
{chr(10).join(blocks)}
echo "AMBIENT_SWAP_TEST rescoring complete for {cond['abbrev']} lib{lib_num}"
'''
    core._ambient_write_text(script_path, script, executable=True)
    return script_path


def generate_ambient_swap_aggregate_script(args, cond_list, plans, discovery, arm_job_ids):
    discovery_id = core.ambient_swap_discovery_id(discovery)
    run_root = core.get_ambient_swap_test_output_root(
        args, cond_list, discovery_id)
    output_root = os.path.join(run_root, "identity_reconciliation_figures")
    libraries = []
    applicability = []
    for lib_num, plan in sorted(plans.items()):
        applicable = bool(plan.get("applicable"))
        applicability.append({
            "library": f"lib{lib_num}",
            "applicable": "yes" if applicable else "no",
            "candidates": ";".join(
                plan.get("candidate_identities", ())) or "NA",
            "reason": plan.get("skip_reason", "") or "supported events discovered",
            "plan_fingerprint": plan.get("plan_fingerprint", "") or "NA",
        })
        if not applicable:
            continue
        conditions = {}
        for cond in cond_list:
            condition = cond["abbrev"]
            conditions[condition] = {
                arm_spec["arm"]: core.get_ambient_swap_test_arm_prefix(
                    lib_num, condition, arm_key, discovery_id)
                    + ".contam_rate"
                for arm_key, arm_spec in core.AMBIENT_SWAP_TEST_ARMS.items()
            }
        libraries.append({
            "library": lib_num,
            "candidate_cells": plan["candidate_cells"],
            "cell_strata": plan["cell_strata"],
            "event_discovery": plan["event_discovery"],
            "fixed_profile": plan["fixed_profile"],
            "plan_fingerprint": plan["plan_fingerprint"],
            "conditions": conditions,
        })
    spec = {
        "schema_version": "ambient_swap_figure_input_V2",
        "output_root": output_root,
        "run_root": run_root,
        "condition_short_names": {
            condition["abbrev"]: core.AMBIENT_CONDITION_SHORT_NAMES.get(
                condition["abbrev"], condition["abbrev"])
            for condition in cond_list
        },
        "identity_event_path": discovery["event_path"],
        "reconciliation_manifest": discovery["manifest_path"],
        "discovery_id": discovery_id,
        "libraries": libraries,
        "applicability": applicability,
    }
    slug = hashlib.sha256(json.dumps(
        spec, sort_keys=True).encode("utf-8")).hexdigest()[:10]
    spec_path = os.path.join(
        core.get_script_dir(), f"ambient_swap_test_{slug}.worker.json")
    core._ambient_write_json(spec_path, spec)
    job_name = f"ambS_aggregate_{slug}"
    log_dir = os.path.join(core.get_log_dir(), "AMBIENT_SWAP_TEST")
    script_path = os.path.join(core.get_script_dir(), f"{job_name}.sbatch")
    dep_line = core._ambient_dependency_line(arm_job_ids)
    script = f'''#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --chdir={core.AGGREGATE_ROOT}
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_swap_aggregate_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_ambient_swap_aggregate_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
module purge
{chr(10).join(f'module load {module}' for module in core.AMBIENT_PYTHON_MODULES)}
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
free -h || true
export MPLCONFIGDIR="${{SLURM_TMPDIR:-/tmp}}/matplotlib-${{SLURM_JOB_ID:-$$}}"
mkdir -p "$MPLCONFIGDIR"
STAGING_ROOT="{output_root}.staging.${{SLURM_JOB_ID:-$$}}"
python3 - "{run_root}" "{output_root}" "$STAGING_ROOT" <<'PY'
import shutil
import sys
from pathlib import Path

run_root = Path(sys.argv[1]).resolve()
output_root = Path(sys.argv[2])
staging_root = Path(sys.argv[3])
for candidate in (output_root, staging_root):
    if candidate.parent.resolve() != run_root:
        raise SystemExit("ERROR: swap-test figure path escaped the current run root")
    if candidate.is_symlink():
        raise SystemExit("ERROR: refusing a symlinked swap-test figure path")
if staging_root.exists():
    shutil.rmtree(staging_root)
staging_root.mkdir(parents=True)
PY
python3 "{core.IDENTITY_RECONCILIATION_FIGURES}" \
  --ambient-swap-spec "{spec_path}" \
  --output-dir "$STAGING_ROOT"
test -s "$STAGING_ROOT/ambient_swap_figure_summary.json"
test -s "$STAGING_ROOT/data/ambient_swap_figure_manifest.tsv"
python3 - "{run_root}" "{output_root}" "$STAGING_ROOT" <<'PY'
import os
import shutil
import sys
from pathlib import Path

run_root = Path(sys.argv[1]).resolve()
output_root = Path(sys.argv[2])
staging_root = Path(sys.argv[3])
for candidate in (output_root, staging_root):
    if candidate.parent.resolve() != run_root or candidate.is_symlink():
        raise SystemExit("ERROR: unsafe swap-test figure promotion path")
backup_root = output_root.with_name(
    output_root.name + ".previous." + os.environ.get("SLURM_JOB_ID", str(os.getpid())))
if backup_root.exists():
    if backup_root.is_symlink():
        raise SystemExit("ERROR: refusing a symlinked swap-test figure backup")
    shutil.rmtree(backup_root)
had_previous = output_root.exists()
if had_previous:
    os.replace(output_root, backup_root)
try:
    os.replace(staging_root, output_root)
except Exception:
    if had_previous and backup_root.exists() and not output_root.exists():
        os.replace(backup_root, output_root)
    raise
if backup_root.exists():
    shutil.rmtree(backup_root)
PY
test -s "{output_root}/ambient_swap_figure_summary.json"
test -s "{output_root}/data/ambient_swap_figure_manifest.tsv"
python3 "{os.path.abspath(core.__file__)}" --_publish-figure-shortcut \
  ambient_swap_test "{output_root}" "{os.path.abspath(core.AGGREGATE_ROOT)}"
'''
    os.makedirs(log_dir, exist_ok=True)
    core._ambient_write_text(script_path, script, executable=True)
    return {
        "script": script_path,
        "spec": spec_path,
        "output_root": output_root,
    }


def generate_cleanup_results_script(lib_nums):
    """Generate one all-stage cleanup job for the production result tree."""
    payload = {
        "schema_version": 1,
        "aggregate_root": core.AGGREGATE_ROOT,
        "mapping_root": core.BEEGFS_ROOT,
        "ambient_root": core.AMBIENT_PLOT_ROOT,
        "figure_root": core.FIGURE_ROOT,
        "log_root": core.get_log_dir(),
        "script_root": core.get_script_dir(),
        "libraries": sorted(set(int(value) for value in lib_nums)),
        "library_prefix": core.LIB_PREFIX,
        "demux_subdir": core.DEMUX_SUBDIR,
        "condition_names": core.ALL_CONDITION_ABBREVS,
    }
    spec_path = os.path.join(core.get_script_dir(), "cleanup_results.worker.json")
    core._ambient_write_json(spec_path, payload)
    log_dir = os.path.join(core.get_log_dir(), "CLEANUP_RESULTS")
    script_path = os.path.join(core.get_script_dir(), "cleanup_results.sbatch")
    script = f'''#!/bin/bash
#SBATCH --job-name=cleanup_results
#SBATCH --output={log_dir}/cleanup_results_%j.out
#SBATCH --error={log_dir}/cleanup_results_%j.err
#SBATCH --chdir={core.AGGREGATE_ROOT}
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_cleanup_results_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_cleanup_results_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block(core.AMBIENT_PYTHON_MODULES)}
python3 "{os.path.abspath(core.__file__)}" \
  --_cleanup-results-worker "{spec_path}"
test -s "{os.path.join(core.AGGREGATE_ROOT, 'cleanup_results_summary.tsv')}"
test -s "{os.path.join(core.AGGREGATE_ROOT, 'cleanup_results_state.json')}"
'''
    os.makedirs(log_dir, exist_ok=True)
    core._ambient_write_text(script_path, script, executable=True)
    return {"script": script_path, "spec": spec_path}


def generate_gex_auto_cluster_script(lib_num, args, force):
    """Generate one RNA/H5AD-derived numbered-cluster job per library."""
    output = core.get_gex_cluster_path(lib_num, args)
    qc_output = core.get_gex_auto_cluster_qc_path(lib_num, args)
    contract_output = core.get_gex_auto_cluster_contract_path(lib_num, args)
    summary_dir = core.get_gex_ambient_summary_dir(args)
    spec_dir = os.path.join(summary_dir, "cluster_specs")
    os.makedirs(spec_dir, exist_ok=True)
    spec_path = os.path.join(spec_dir, f"lib{lib_num}.auto_cluster_spec.json")
    core._ambient_write_json(spec_path, {
        "schema_version": 2,
        "library": lib_num,
        "source_mode": args.gex_cluster_source,
        "h5ad": (os.path.abspath(args.ploidy_nn_h5ad)
                 if args.gex_cluster_source == "h5ad" else None),
        "mex_barcodes": core.get_filtered_barcodes(lib_num),
        "mex_features": core.get_filtered_features(lib_num),
        "mex_matrix": core.get_filtered_matrix(lib_num),
        "feature_type": args.gex_feature_type,
        "output": output,
        "qc_output": qc_output,
        "contract_output": contract_output,
        "h5ad_cluster_column": args.gex_h5ad_cluster_column,
        "marker_genes": os.path.abspath(args.gex_marker_genes)
        if args.gex_marker_genes else None,
        "data_features": args.gex_auto_data_features,
        "minimum_genes": args.gex_auto_min_genes,
        "neighbors": args.gex_auto_neighbors,
        "pca_components": args.gex_auto_pca_components,
        "resolution_grid": args.gex_auto_resolution_grid,
        "stability_repeats": args.gex_auto_stability_repeats,
        "clustering_exclude_regex": args.gex_auto_exclude_genes_regex,
        "random_seed": args.gex_auto_random_seed,
        "minimum_cells": args.gex_min_cluster_cells,
        "cluster_labels_are_semantic": False,
    })
    analysis = core._gex_safe_name(args.gex_analysis_name)
    log_dir = os.path.join(core.get_log_dir(), "GEX_AMBIENT", analysis, "clusters")
    script_path = os.path.join(
        core.get_script_dir(), f"gex_auto_clusters_{analysis}_lib{lib_num}.sbatch")
    force_note = "regenerate" if force else "create"
    script = f'''#!/bin/bash
#SBATCH --job-name=gexcl_{analysis[:20]}_l{lib_num}
#SBATCH --output={log_dir}/gex_auto_clusters_lib{lib_num}_%j.out
#SBATCH --error={log_dir}/gex_auto_clusters_lib{lib_num}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_gex_auto_cluster_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_gex_auto_cluster_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block(core.AMBIENT_PYTHON_MODULES)}
mkdir -p "{log_dir}" "{os.path.dirname(output)}"
echo "GEX_AMBIENT {args.gex_cluster_source} clustering: {force_note} lib{lib_num} numbered groups"
python3 {core._ambient_shell(os.path.abspath(core.__file__))} --_gex-auto-cluster-worker {core._ambient_shell(spec_path)}
test -s {core._ambient_shell(output)}
test -s {core._ambient_shell(qc_output)}
test -s {core._ambient_shell(contract_output)}
'''
    core._ambient_write_text(script_path, script, executable=True)
    return script_path


def generate_gex_ambient_script(lib_num, cond, assignment_source, args, dep_job_ids, force):
    """Generate one isolated ambient_rna_gex run over filtered RNA counts."""
    abbrev = cond["abbrev"]
    analysis = core._gex_safe_name(args.gex_analysis_name)
    source_prefix = core.get_contam_prefix(lib_num, abbrev, assignment_source)
    out_prefix = core.get_gex_ambient_prefix(lib_num, abbrev, assignment_source, args)
    out_dir = os.path.dirname(out_prefix)
    cluster_path = core.get_gex_cluster_path(lib_num, args)
    eligible_cluster_path = out_prefix + ".eligible_clusters.tsv"
    eligible_mex_dir = out_prefix + ".eligible_mtx"
    eligible_barcodes_path = eligible_mex_dir + "/barcodes.tsv.gz"
    eligible_matrix_path = eligible_mex_dir + "/matrix.mtx.gz"
    input_qc_path = out_prefix + ".gex_input_qc.tsv"
    intersection_spec_path = out_prefix + ".gex_input_spec.json"
    barcodes = core.get_filtered_barcodes(lib_num)
    features = core.get_filtered_features(lib_num)
    matrix = core.get_filtered_matrix(lib_num)
    binary = os.path.join(core.SOFTWARE_BIN, "tet_contam_estimate")
    source_suffix = "" if assignment_source == "demux" else f"_{assignment_source}"
    job_name = f"gex_{analysis[:18]}_{abbrev[:18]}{source_suffix}_l{lib_num}"
    log_dir = os.path.join(core.get_log_dir(), "GEX_AMBIENT", analysis, abbrev,
                           assignment_source)
    dep_line = core._ambient_dependency_line(dep_job_ids)
    skip_regex = shlex.quote(args.gex_skip_genes_regex)
    round_flag = "" if args.gex_round_counts else "--noround"
    command = (
        f'"{binary}" -o "{out_prefix}" --interindividual '
        f'--barcodes "{eligible_barcodes_path}" --features "{features}" '
        f'--matrix "{eligible_matrix_path}" '
        f'--feature_type {shlex.quote(args.gex_feature_type)} '
        f'--clusts "{eligible_cluster_path}" --cellranger {round_flag} '
        f'--skip_genes_regex {skip_regex} -T "${{SLURM_CPUS_PER_TASK}}"')
    contract = {
        "schema_version": 1, "library": lib_num, "condition": abbrev,
        "assignment_source": assignment_source, "analysis_name": analysis,
        "source_prefix": source_prefix, "output_prefix": out_prefix,
        "barcodes": barcodes, "features": features, "matrix": matrix,
        "source_clusters": cluster_path,
        "eligible_clusters": eligible_cluster_path,
        "eligible_barcodes": eligible_barcodes_path,
        "eligible_matrix": eligible_matrix_path,
        "feature_type": args.gex_feature_type,
        "cluster_source": args.gex_cluster_source,
        "skip_genes_regex": args.gex_skip_genes_regex,
        "round_counts": bool(args.gex_round_counts),
        "scientific_scope": "gene-level ambient mass; not SNP opportunity or ASE",
    }
    os.makedirs(out_dir, exist_ok=True)
    planned_contract = out_prefix + ".gex_run_contract.planned.json"
    final_contract = out_prefix + ".gex_run_contract.json"
    core._ambient_write_json(planned_contract, contract)
    core._ambient_write_json(intersection_spec_path, {
        "schema_version": 1,
        "library": lib_num,
        "condition": abbrev,
        "assignment_source": assignment_source,
        "source_clusters": cluster_path,
        "mex_barcodes": barcodes,
        "mex_matrix": matrix,
        "contam_rate": source_prefix + ".contam_rate",
        "output": eligible_cluster_path,
        "subset_barcodes": eligible_barcodes_path,
        "subset_matrix": eligible_matrix_path,
        "qc_output": input_qc_path,
        "minimum_cells": args.gex_min_cluster_cells,
    })

    force_block = ""
    if force:
        force_block = f'''echo "Removing only prior GEX_AMBIENT products for this analysis namespace"
rm -f "{out_prefix}.gex_profile" \
      "{final_contract}" \
      "{out_prefix}_mtx/barcodes.tsv.gz" \
      "{out_prefix}_mtx/features.tsv.gz" \
      "{out_prefix}_mtx/matrix.mtx.gz"
'''
    script = f'''#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={args.gex_cpus}
#SBATCH --mem={args.gex_memory_gb}G
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
#SBATCH --chdir={core.AGGREGATE_ROOT}
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
mkdir -p "{out_dir}" "{log_dir}" "{out_prefix}_mtx" "{eligible_mex_dir}"

echo "================================================================"
echo "GEX_AMBIENT: ambient gene-expression profile"
echo "  Library: lib{lib_num}"
echo "  Condition: {abbrev}"
echo "  Assignment source: {assignment_source}"
echo "  Analysis namespace: {analysis}"
echo "  Source prefix: {source_prefix}"
echo "  Source clusters: {cluster_path}"
echo "  Eligible clusters: {eligible_cluster_path}"
echo "  Skip-gene regex: {args.gex_skip_genes_regex or '<empty; include all genes>'}"
echo "  Corrected counts: {'integer stochastic rounding' if args.gex_round_counts else 'fractional deterministic output'}"
echo "================================================================"

for path in "{binary}" "{source_prefix}.contam_rate" "{source_prefix}.contam_prof" \
            "{source_prefix}.assignments" "{source_prefix}.samples" \
            "{barcodes}" "{features}" "{matrix}" "{cluster_path}"; do
    [[ -s "$path" ]] || {{ echo "ERROR: required GEX_AMBIENT input missing or empty: $path" >&2; exit 1; }}
done

link_input() {{
    local source="$1" destination="$2"
    if [[ -e "$destination" && ! -L "$destination" ]]; then
        echo "ERROR: refusing to replace non-symlink input sidecar: $destination" >&2
        exit 1
    fi
    ln -sfn "$source" "$destination"
}}
link_input "{source_prefix}.contam_rate" "{out_prefix}.contam_rate"
link_input "{source_prefix}.contam_prof" "{out_prefix}.contam_prof"
link_input "{source_prefix}.assignments" "{out_prefix}.assignments"
link_input "{source_prefix}.samples" "{out_prefix}.samples"

python3 {core._ambient_shell(os.path.abspath(core.__file__))} \
    --_gex-cluster-intersection-worker {core._ambient_shell(intersection_spec_path)}
test -s "{eligible_cluster_path}"
test -s "{eligible_barcodes_path}"
test -s "{eligible_matrix_path}"
test -s "{input_qc_path}"

if [[ -s "{out_prefix}.gex_profile" ]] && \
   [[ -s "{out_prefix}_mtx/barcodes.tsv.gz" ]] && \
   [[ -s "{out_prefix}_mtx/features.tsv.gz" ]] && \
   [[ -s "{out_prefix}_mtx/matrix.mtx.gz" ]] && \
   [[ -s "{final_contract}" ]] && [[ "{1 if force else 0}" == "0" ]]; then
    echo "Complete GEX_AMBIENT outputs already exist; skipping"
    exit 0
fi
if [[ "{1 if force else 0}" == "0" ]] && \
   {{ [[ -e "{out_prefix}.gex_profile" ]] || [[ -e "{out_prefix}_mtx/matrix.mtx.gz" ]]; }}; then
    echo "ERROR: partial GEX_AMBIENT output exists; use --force or a new --gex-analysis-name" >&2
    exit 1
fi
{force_block}

echo "Running: {command}"
{command}

for path in "{out_prefix}.gex_profile" "{out_prefix}_mtx/barcodes.tsv.gz" \
            "{out_prefix}_mtx/features.tsv.gz" "{out_prefix}_mtx/matrix.mtx.gz"; do
    [[ -s "$path" ]] || {{ echo "ERROR: expected GEX_AMBIENT output missing or empty: $path" >&2; exit 1; }}
done
install -m 0644 "{planned_contract}" "{final_contract}.tmp.${{SLURM_JOB_ID:-$$}}"
mv -f "{final_contract}.tmp.${{SLURM_JOB_ID:-$$}}" "{final_contract}"
echo "GEX_AMBIENT complete: {out_prefix}"
'''
    os.makedirs(log_dir, exist_ok=True)
    script_path = os.path.join(
        core.get_script_dir(), f"{job_name}_{hashlib.sha1(out_prefix.encode()).hexdigest()[:8]}.sbatch")
    core._ambient_write_text(script_path, script, executable=True)
    return script_path


def generate_gex_ambient_summary_script(args, runs, dep_job_ids):
    analysis = core._gex_safe_name(args.gex_analysis_name)
    summary_dir = core.get_gex_ambient_summary_dir(args)
    os.makedirs(summary_dir, exist_ok=True)
    spec_path = os.path.join(summary_dir, "gex_ambient_summary_spec.json")
    core._ambient_write_json(spec_path, {
        "schema_version": 1, "analysis_name": analysis,
        "summary_dir": summary_dir, "top_n": args.gex_top_n, "runs": runs,
        "interpretation_note": (
            "These tables describe inferred gene-level ambient mass. They do not "
            "measure SNP detectability, allelic imbalance, intronic/exonic origin, "
            "or prove that the corrected matrix is unbiased for DE/ASE."),
    })
    log_dir = os.path.join(core.get_log_dir(), "GEX_AMBIENT", analysis)
    dep_line = core._ambient_dependency_line(dep_job_ids)
    script_path = os.path.join(core.get_script_dir(), f"gex_ambient_{analysis}_summary.sbatch")
    script = f'''#!/bin/bash
#SBATCH --job-name=gexsum_{analysis[:24]}
#SBATCH --output={log_dir}/gex_ambient_summary_%j.out
#SBATCH --error={log_dir}/gex_ambient_summary_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_gex_ambient_summary_script']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_gex_ambient_summary_script']['memory']}
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
module purge
module load miniforge/3
mkdir -p "{log_dir}" "{summary_dir}"
python3 {core._ambient_shell(os.path.abspath(core.__file__))} --_gex-ambient-summary-worker {core._ambient_shell(spec_path)}
test -s {core._ambient_shell(os.path.join(summary_dir, 'gex_ambient_profile_metrics.tsv'))}
test -s {core._ambient_shell(os.path.join(summary_dir, 'gex_ambient_top_genes.tsv'))}
echo "GEX_AMBIENT summary complete: {summary_dir}"
'''
    core._ambient_write_text(script_path, script, executable=True)
    return script_path, spec_path


def ambient_generate_plot_job_bundle(*, orchestrator_path, mapping_root, aggregate_root, plot_root, libraries, r_libraries, conditions, assignment_sources, script_dir, log_dir, upstream_job_ids, partition, library_prefix, demux_subdir, contamination_subdir, deployed_contam_r, r_array_parallelism, plot_formats, reference_condition, identity_ambient_candidate_set):
    """Generate the R array, aggregate worker spec, and aggregate sbatch.

    Missing optional inputs are recorded as SKIP in per-task status files.
    Contract mismatches and contam.R execution/output-validation failures are
    recorded as FAIL and exit nonzero, so Slurm dependencies cannot silently
    accept a broken R array task. The aggregate output's
    ``data/contam_r_status.tsv`` retains the per-task audit trail.

    Returns a dictionary with ``r_manifest``, ``worker_spec``, ``r_sbatch``,
    and ``aggregate_sbatch``.  It does not submit anything.
    """
    libraries = core._ambient_unique(int(x) for x in libraries)
    r_libraries = core._ambient_unique(
        int(x) for x in (libraries if r_libraries is None else r_libraries))
    conditions = core._ambient_unique(
        str(x) for x in (conditions or [core.AMBIENT_PLOT_DEFAULT_CONDITION])
    )
    assignment_sources = core._ambient_unique(str(x) for x in assignment_sources)
    if not libraries:
        raise ValueError("AMBIENT_PLOTS needs at least one library")
    if not r_libraries:
        raise ValueError("AMBIENT_PLOTS needs at least one R-task library")
    unknown_r_libraries = sorted(set(r_libraries) - set(libraries))
    if unknown_r_libraries:
        raise ValueError(
            "AMBIENT_PLOTS R-task libraries must be a subset of aggregate "
            f"libraries, got {unknown_r_libraries}")
    if not conditions:
        raise ValueError("AMBIENT_PLOTS needs at least one condition")
    valid_assignment_sources = set(core.CONTAM_ASSIGNMENT_SOURCES) | set(
        core.IDENTITY_AMBIENT_ARMS)
    if not assignment_sources or any(
            source not in valid_assignment_sources
            for source in assignment_sources):
        raise ValueError(
            "AMBIENT_PLOTS assignment sources must be demux, reconciled, or "
            "one of the reconciliation four-arm keys")
    four_arm_mode = all(
        source in core.IDENTITY_AMBIENT_ARMS for source in assignment_sources)
    identity_ambient_candidate_set = core._identity_ambient_candidate_set(
        identity_ambient_candidate_set)
    if any(source in core.IDENTITY_AMBIENT_ARMS for source in assignment_sources) and not four_arm_mode:
        raise ValueError(
            "AMBIENT_PLOTS cannot mix legacy demux/reconciled series with "
            "reconciliation four-arm series in one report")
    if any(x < 1 for x in libraries):
        raise ValueError(f"invalid library list: {libraries}")
    if len(libraries) > 40:
        raise ValueError(
            f"AMBIENT_PLOTS supports at most 40 libraries, got {len(libraries)}"
        )
    if len(conditions) > 8:
        raise ValueError(
            f"AMBIENT_PLOTS supports at most 8 conditions, got {len(conditions)}"
        )
    if reference_condition is not None and reference_condition not in conditions:
        raise ValueError("ambient reference condition must be selected")
    if any("\t" in value or "\n" in value or "\r" in value for value in conditions):
        raise ValueError("condition names cannot contain tabs or newlines")
    series = []
    for condition in conditions:
        for assignment_source in assignment_sources:
            key = (condition if assignment_source == "demux" and
                   len(assignment_sources) == 1
                   else f"{condition}__{assignment_source}")
            arm_spec = core.IDENTITY_AMBIENT_ARMS.get(assignment_source, {})
            label = (
                arm_spec.get("short_label")
                if arm_spec else
                condition if len(assignment_sources) == 1 else
                f"{condition} [{assignment_source}]"
            )
            item = {
                "key": key,
                "label": label,
                "condition": condition,
                "assignment_source": assignment_source,
                "arm_key": assignment_source if arm_spec else "",
                "arm": arm_spec.get("arm", ""),
                "assignment_basis": arm_spec.get(
                    "assignment_basis", assignment_source),
                "roster_basis": arm_spec.get("roster_basis", "legacy"),
                "candidate_set": (
                    identity_ambient_candidate_set if arm_spec else "legacy"),
            }
            series.append(item)
    condition_slugs = [
        core._ambient_condition_slug(item["key"]) for item in series]
    if len(condition_slugs) != len(set(condition_slugs)):
        raise ValueError("ambient plot series collapse to duplicate output slugs")
    reference_series = None
    if reference_condition is not None:
        candidates = [
            item["key"] for item in series
            if item["condition"] == reference_condition and
            item["assignment_source"] == "demux"
        ] or [
            item["key"] for item in series
            if item["condition"] == reference_condition
        ]
        reference_series = candidates[0]

    requested_formats = core._ambient_unique(str(x).lower() for x in plot_formats)
    unsupported_formats = set(requested_formats) - {"pdf", "png"}
    if unsupported_formats:
        raise ValueError(
            "AMBIENT_PLOTS plot formats must be pdf and/or png, got "
            f"{sorted(unsupported_formats)}"
        )
    if not requested_formats:
        requested_formats = ["pdf"]
    validation_format = "pdf" if "pdf" in requested_formats else requested_formats[0]

    orchestrator_path = os.path.abspath(orchestrator_path)
    mapping_root = os.path.abspath(mapping_root)
    aggregate_root = os.path.abspath(aggregate_root)
    script_dir = os.path.abspath(script_dir)
    log_dir = os.path.abspath(log_dir)
    plot_root = os.path.abspath(
        plot_root or os.path.join(core.FIGURE_ROOT, "ambient_RNA"))
    data_dir = os.path.join(plot_root, "data")
    status_dir = os.path.join(plot_root, "contam_r", "status")
    os.makedirs(script_dir, exist_ok=True)
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(data_dir, exist_ok=True)
    os.makedirs(status_dir, exist_ok=True)
    run_name = core._ambient_condition_slug(os.path.basename(plot_root))
    run_token = (
        run_name[:36] + "_" + hashlib.sha1(plot_root.encode("utf-8")).hexdigest()[:8]
    )

    identity_arm_applicability = {}
    if four_arm_mode:
        for library in libraries:
            context_path = os.path.join(
                mapping_root, f"{library_prefix}{library}", demux_subdir,
                core.IDENTITY_AMBIENT_DIRNAME, identity_ambient_candidate_set,
                "plan", f"lib{library}.comparison_context.json",
            )
            try:
                with open(context_path, "r", encoding="utf-8") as handle:
                    context = json.load(handle)
            except (OSError, json.JSONDecodeError) as exc:
                raise ValueError(
                    f"AMBIENT_PLOTS cannot load current four-arm context "
                    f"for lib{library}: {context_path}: {exc}") from exc
            plan_fingerprint = str(
                context.get("plan_fingerprint", "")).strip()
            if (str(context.get("candidate_set", "")) !=
                    identity_ambient_candidate_set or not plan_fingerprint):
                raise ValueError(
                    f"AMBIENT_PLOTS current context candidate set/fingerprint "
                    f"is invalid for lib{library}: {context_path}")
            identity_arm_applicability[str(library)] = {
                "candidate_set": identity_ambient_candidate_set,
                "context_path": context_path,
                "plan_fingerprint": plan_fingerprint,
                "replacement_arm_eligible": bool(
                    context.get("replacement_arm_eligible", False)),
                "replacement_arm_skip_reason": str(
                    context.get("replacement_arm_skip_reason", "")),
            }

    manifest_path = os.path.join(data_dir, "contam_r_tasks.tsv")
    manifest_lines = [
        "library\tseries_key\tcondition\tassignment_source\tarm\tarm_key"
        "\tassignment_basis\troster_basis\tcandidate_set\tplan_fingerprint"
        "\tcondition_slug\tprimary_prefix"
        "\tcompat_prefix\tdemux_prefix\toutput_prefix"
    ]
    for library in r_libraries:
        for item in series:
            condition = item["condition"]
            assignment_source = item["assignment_source"]
            if (assignment_source == "reconciled_replacement" and
                    not identity_arm_applicability[str(library)][
                        "replacement_arm_eligible"]):
                # A stale D output from a previous plan must never be plotted.
                continue
            slug = core._ambient_condition_slug(item["key"])
            prefixes = core.ambient_condition_prefix_candidates(
                mapping_root,
                library,
                condition,
                assignment_source=assignment_source,
                library_prefix=library_prefix,
                demux_subdir=demux_subdir,
                contamination_subdir=contamination_subdir,
                identity_ambient_candidate_set=(
                    identity_ambient_candidate_set),
            )
            output_prefix = os.path.join(
                plot_root, "contam_r", slug, f"lib{library}"
            )
            demux_prefix = os.path.join(
                mapping_root, f"{library_prefix}{library}", demux_subdir,
                f"lib{library}_demuxed")
            # Do not write empty tab fields: Bash treats tab as IFS whitespace
            # and would collapse adjacent empty columns in the array worker.
            values = [
                library, item["key"], condition, assignment_source,
                item.get("arm") or "NA", item.get("arm_key") or "NA",
                item.get("assignment_basis") or "NA",
                item.get("roster_basis") or "NA",
                (identity_ambient_candidate_set
                 if item.get("arm_key") else "NA"),
                (identity_arm_applicability[str(library)]["plan_fingerprint"]
                 if item.get("arm_key") else "NA"),
                slug, prefixes[0],
                prefixes[1], demux_prefix, output_prefix,
            ]
            manifest_lines.append("\t".join(str(x) for x in values))
    core._ambient_write_text(manifest_path, "\n".join(manifest_lines) + "\n")

    worker_spec_path = os.path.join(data_dir, "ambient_plot_worker_spec.json")
    core._ambient_write_json(
        worker_spec_path,
        {
            "schema_version": 3,
            "mapping_root": mapping_root,
            "aggregate_root": aggregate_root,
            "plot_root": plot_root,
            "libraries": libraries,
            "conditions": conditions,
            "assignment_sources": assignment_sources,
            "series": series,
            "library_prefix": library_prefix,
            "demux_subdir": demux_subdir,
            "contamination_subdir": contamination_subdir,
            "plot_formats": requested_formats,
            "reference_condition": reference_series,
            "comparison_mode": (
                core.IDENTITY_AMBIENT_SELECTOR if four_arm_mode else "legacy"),
            "identity_ambient_candidate_set": (
                identity_ambient_candidate_set),
            "identity_arm_applicability": identity_arm_applicability,
        },
    )

    r_script_path = os.path.join(
        script_dir, f"ambient_plots_{run_token}_contam_r.sbatch")
    n_tasks = len(manifest_lines) - 1
    if n_tasks < 1:
        raise ValueError("AMBIENT_PLOTS generated no applicable contam.R tasks")
    array_limit = ""
    if r_array_parallelism is not None:
        r_array_parallelism = max(1, min(int(r_array_parallelism), n_tasks))
        array_limit = f"%{r_array_parallelism}"
    r_dep_line = core._ambient_dependency_line(upstream_job_ids)
    r_script = f'''#!/bin/bash
#SBATCH --job-name=ambR_{run_token}
#SBATCH --output={log_dir}/ambient_contam_r_%A_%a.out
#SBATCH --error={log_dir}/ambient_contam_r_%A_%a.err
#SBATCH --chdir={core.AGGREGATE_ROOT}
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['ambient_generate_plot_job_bundle.r_array']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['ambient_generate_plot_job_bundle.r_array']['memory']}
#SBATCH --partition={partition}
#SBATCH --nodes=1
#SBATCH --array=1-{n_tasks}{array_limit}
{r_dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
module purge
module load {core.AMBIENT_R_MODULE}
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}} array task ${{SLURM_ARRAY_TASK_ID:-not-set}}"
free -h || true

MANIFEST={core._ambient_shell(manifest_path)}
CONTAM_R={core._ambient_shell(os.path.abspath(deployed_contam_r))}
PLOT_ROOT={core._ambient_shell(plot_root)}
STATUS_DIR={core._ambient_shell(status_dir)}
FOUR_ARM_MODE={1 if four_arm_mode else 0}

row=$(awk -F '\t' -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1 {{print; exit}}' "$MANIFEST")
if [ -z "$row" ]; then
    echo "No manifest row for array task $SLURM_ARRAY_TASK_ID" >&2
    exit 1
fi
IFS=$'\t' read -r library series_key condition assignment_source_key arm arm_key assignment_basis roster_basis candidate_set plan_fingerprint condition_slug primary_prefix compat_prefix demux_prefix output_prefix <<< "$row"
mkdir -p "$STATUS_DIR" "$(dirname "$output_prefix")" "$PLOT_ROOT/.staging"
status_file="$STATUS_DIR/${{condition_slug}}.lib${{library}}.tsv"

write_status() {{
    local state="$1"
    local reason="$2"
    local source="${{3:-}}"
    local tmp="${{status_file}}.tmp.${{SLURM_ARRAY_JOB_ID}}.${{SLURM_ARRAY_TASK_ID}}"
    printf 'library\tcondition\tassignment_source\tseries_key\tstatus\treason\tsource_prefix\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$library" "$condition" "$assignment_source_key" "$series_key" "$state" "$reason" "$source" > "$tmp"
    mv -f "$tmp" "$status_file"
}}

skip_task() {{
    echo "SKIP $condition lib$library: $1"
    write_status "SKIP" "$1" "${{2:-}}"
    exit 0
}}

fail_task() {{
    echo "FAIL $condition lib$library: $1" >&2
    write_status "FAIL" "$1" "${{2:-}}"
    exit 1
}}

source_prefix="$primary_prefix"
if [ ! -s "${{source_prefix}}.contam_rate" ] && [ -s "${{compat_prefix}}.contam_rate" ]; then
    source_prefix="$compat_prefix"
fi
[ -s "$CONTAM_R" ] || fail_task "missing_deployed_contam_R" "$source_prefix"
[ -s "${{source_prefix}}.contam_rate" ] || skip_task "missing_contam_rate" "$source_prefix"
[ -s "${{source_prefix}}.contam_prof" ] || skip_task "missing_individual_contam_prof" "$source_prefix"

assignment_suffix=""
assignment_source=""
if [ "$FOUR_ARM_MODE" -eq 1 ]; then
    # Four-arm estimators are run with --freeze_assignments.  contam.R must
    # therefore consume the exact estimator input, never an incidental legacy
    # fallback.  The Python worker separately verifies that the frozen final
    # assignment sidecar is byte-for-byte equivalent in identity calls.
    [ -s "${{source_prefix}}.assignments" ] || skip_task "missing_exact_arm_assignments" "$source_prefix"
    [ -s "${{source_prefix}}.decontam.assignments" ] || skip_task "missing_frozen_arm_assignments" "$source_prefix"
    [ -s "${{source_prefix}}.identity_ambient_arm.tsv" ] || skip_task "missing_identity_ambient_arm_contract" "$source_prefix"
    [ -s "${{source_prefix}}.cell_source_profile.tsv" ] || skip_task "missing_cell_source_profile" "$source_prefix"
    awk -F '\t' -v ec="$condition" -v ea="$arm" -v ek="$arm_key" \
        -v eb="$assignment_basis" -v er="$roster_basis" \
        -v ecs="$candidate_set" -v epf="$plan_fingerprint" '
        {{sub(/\r$/, "", $NF)}}
        NR == 1 {{
            for (i=1; i<=NF; i++) col[$i]=i
            header_ok=(col["condition"] && col["arm"] &&
                col["arm_key"] && col["assignment_basis"] &&
                col["roster_basis"] && col["candidate_set"] &&
                col["plan_fingerprint"] &&
                col["assignment_update_mode"] &&
                col["assignment_score_basis"])
            next
        }}
        {{
            rows++
            if ($(col["condition"]) != ec || $(col["arm"]) != ea ||
                $(col["arm_key"]) != ek ||
                $(col["assignment_basis"]) != eb ||
                $(col["roster_basis"]) != er ||
                $(col["candidate_set"]) != ecs ||
                $(col["plan_fingerprint"]) != epf ||
                $(col["assignment_update_mode"]) != "iterative_frozen" ||
                $(col["assignment_score_basis"]) != "original_demux_all_arms") bad=1
        }}
        END {{exit !(header_ok && rows == 1 && !bad)}}
    ' "${{source_prefix}}.identity_ambient_arm.tsv" || \
        fail_task "identity_ambient_arm_contract_mismatch" "$source_prefix"
    assignment_suffix=".assignments"
    assignment_source="${{source_prefix}}.assignments"
elif [ -s "${{source_prefix}}.decontam.assignments" ]; then
    assignment_suffix=".decontam.assignments"
    assignment_source="${{source_prefix}}.decontam.assignments"
elif [ -s "${{source_prefix}}.assignments" ]; then
    assignment_suffix=".assignments"
    assignment_source="${{source_prefix}}.assignments"
elif [ -s "${{demux_prefix}}.assignments" ]; then
    assignment_suffix=".assignments"
    assignment_source="${{demux_prefix}}.assignments"
else
    skip_task "missing_assignment_sidecar" "$source_prefix"
fi

awk 'NF {{seen=1; if (NF != 3) bad=1}} END {{exit !(seen && !bad)}}' \
    "${{source_prefix}}.contam_rate" || skip_task "contam_rate_not_three_columns" "$source_prefix"
awk 'NF {{seen=1; if (NF != 4) bad=1}} END {{exit !(seen && !bad)}}' \
    "$assignment_source" || skip_task "assignments_not_four_columns" "$source_prefix"
awk 'NF {{seen=1; if (NF < 2) bad=1}} END {{exit !(seen && !bad)}}' \
    "${{source_prefix}}.contam_prof" || skip_task "contam_prof_not_two_columns" "$source_prefix"

# Native species-only profiles are handled by the Python species plots.  The
# R script's ambient-vs-cell panel assumes individual profile keys.
if ! awk -F '\t' '$1 != "H" && $1 != "C" && $1 != "B" && $1 != "O" && $1 != "Hy" && $1 != "other_species" {{found=1}} END {{exit !found}}' \
    "${{source_prefix}}.contam_prof"; then
    skip_task "species_only_profile_not_valid_for_contam_R" "$source_prefix"
fi

if ! Rscript -e 'for (p in c("ggplot2", "ggsci", "cowplot")) if (!requireNamespace(p, quietly=TRUE)) stop(p); if (!capabilities("cairo")) stop("R lacks cairo capability")'; then
    fail_task "missing_R_plot_dependency" "$source_prefix"
fi

stage_dir="$PLOT_ROOT/.staging/${{condition_slug}}.lib${{library}}.${{SLURM_ARRAY_JOB_ID}}.${{SLURM_ARRAY_TASK_ID}}"
rm -rf "$stage_dir"
mkdir -p "$stage_dir"
trap 'rm -rf "$stage_dir"' EXIT
stage_prefix="$stage_dir/lib${{library}}"
ln -s "${{source_prefix}}.contam_rate" "${{stage_prefix}}.contam_rate"
ln -s "${{source_prefix}}.contam_prof" "${{stage_prefix}}.contam_prof"
ln -s "$assignment_source" "${{stage_prefix}}${{assignment_suffix}}"

if ! Rscript "$CONTAM_R" "$stage_prefix"; then
    fail_task "contam_R_nonzero_exit" "$source_prefix"
fi
for suffix in .contam.pdf .contam.png .contam.stats; do
    [ -s "${{stage_prefix}}${{suffix}}" ] || fail_task "missing_or_empty_output_${{suffix#.}}" "$source_prefix"
done

for suffix in .contam.pdf .contam.png .contam.stats; do
    publish_tmp="${{output_prefix}}${{suffix}}.tmp.${{SLURM_ARRAY_JOB_ID}}.${{SLURM_ARRAY_TASK_ID}}"
    install -m 0644 "${{stage_prefix}}${{suffix}}" "$publish_tmp"
    mv -f "$publish_tmp" "${{output_prefix}}${{suffix}}"
done
write_status "PASS" "validated" "$source_prefix"
echo "PASS $condition lib$library"
'''
    core._ambient_write_text(r_script_path, r_script, executable=True)

    aggregate_script_path = os.path.join(
        script_dir, f"ambient_plots_{run_token}_aggregate.sbatch")
    python_module_lines = "\n".join(
        f"module load {module}" for module in core.AMBIENT_PYTHON_MODULES
    )
    aggregate_script = f'''#!/bin/bash
#SBATCH --job-name=ambP_{run_token}
#SBATCH --output={log_dir}/ambient_plots_%j.out
#SBATCH --error={log_dir}/ambient_plots_%j.err
#SBATCH --chdir={core.AGGREGATE_ROOT}
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['ambient_generate_plot_job_bundle.aggregate']['cpus']}
#SBATCH --mem={core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['ambient_generate_plot_job_bundle.aggregate']['memory']}
#SBATCH --partition={partition}
#SBATCH --nodes=1

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
module purge
{python_module_lines}
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
free -h || true
export MPLCONFIGDIR="${{SLURM_TMPDIR:-/tmp}}/matplotlib-${{SLURM_JOB_ID}}"
mkdir -p "$MPLCONFIGDIR"

python3 {core._ambient_shell(core.AMBIENT_FIGURES_SCRIPT)} --spec {core._ambient_shell(worker_spec_path)}
test -s {core._ambient_shell(os.path.join(data_dir, 'ambient_rate_metrics.tsv'))}
test -s {core._ambient_shell(os.path.join(plot_root, 'kde', f'kde_all_libraries.{validation_format}'))}
{chr(10).join('test -s ' + core._ambient_shell(path) for path in ([
    os.path.join(data_dir, 'reconciliation_arm_contracts.tsv'),
    os.path.join(data_dir, 'reconciliation_rate_metrics.tsv'),
    os.path.join(data_dir, 'reconciliation_receiver_identity_metrics.tsv'),
    os.path.join(data_dir, 'reconciliation_normalized_profiles.tsv'),
    os.path.join(data_dir, 'reconciliation_exact_donor_burden.tsv'),
    os.path.join(data_dir, 'reconciliation_planned_contrasts.tsv'),
    os.path.join(data_dir, 'reconciliation_assignment_switch_summary.tsv'),
    os.path.join(data_dir, 'reconciliation_diagnostics.tsv'),
    os.path.join(plot_root, 'kde', f'reconciliation_arms_stratified.{validation_format}'),
] if four_arm_mode else []))}
test -s {core._ambient_shell(os.path.join(data_dir, 'plot_manifest.tsv'))}
python3 {core._ambient_shell(orchestrator_path)} --_publish-figure-shortcut \
  ambient_plots {core._ambient_shell(plot_root)} \
  {core._ambient_shell(os.path.abspath(aggregate_root))}
echo "AMBIENT_PLOTS aggregate outputs validated: {plot_root}"
'''
    core._ambient_write_text(aggregate_script_path, aggregate_script, executable=True)

    return {
        "r_manifest": manifest_path,
        "worker_spec": worker_spec_path,
        "r_sbatch": r_script_path,
        "aggregate_sbatch": aggregate_script_path,
        "plot_root": plot_root,
        "n_r_tasks": n_tasks,
    }


def _asatac_script(root, config, stage, commands, imports, dependencies, array, native, hal, hal_stats, script_name, dependency_kind):
    """Compatibility entry; ASATAC owns its job template."""
    return core._load_asatac_backend()._asatac_script(root, config, stage, commands, imports, dependencies, array, native, hal, hal_stats, script_name, dependency_kind)
