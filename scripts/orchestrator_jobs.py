#!/usr/bin/env python3
"""SLURM job builders for the current tetraploid workflow.

Implementation module for orchestrate_tetraploid_swap.py. The public orchestrator
owns live run configuration and preserves the established command interface.
"""
import argparse
import atexit
import csv
import gzip
import hashlib
import inspect
import json
import math
import os
import re
import shlex
import stat
import time as clock
import subprocess
import tempfile
import sys
from datetime import datetime, timezone
from pathlib import Path

from identity_ploidy_candidates import model_tetraploid_cutoff, score_tetraploid_cutoff

# Bound once by the public entry point. Reading that live module avoids stale
# copies of paths changed by configure_runtime_roots() and run().
core = None


def bind_context(context):
    global core
    core = context


def add_legacy_benchmark_arguments(parser):
    # Frozen worker payloads and recovery admission keys include these defaults.
    # Keep their types and values without exposing a retired benchmark in help.
    from run_parameters import load_parameter_file
    legacy = load_parameter_file('legacy_workflow_defaults.json')['legacy_arguments']
    parser.add_argument('--benchmark-pilot-root', default=legacy['benchmark_pilot_root'], help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-identity-root', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-output-root', default=legacy['benchmark_output_root'], help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-full-profile', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-cache-locator', help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-matched-subset', help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-cells', type=int, default=32, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-barcodes', nargs='+', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-assessment-script', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-scorer', default=os.path.join(core.SOFTWARE_BIN, 'tetra_score_calls'), help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-baseline', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-candidate', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-compare-folds', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-control', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-source-root', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-cpus', type=int, default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-memory', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-memory-mb', type=int, default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-partition', default=core.SLURM_PARTITION, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-nodelist', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-timeout-seconds', type=int, default=900, help=argparse.SUPPRESS)
    parser.add_argument('--benchmark-repeats', type=int, default=None, help=argparse.SUPPRESS)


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


def watch_vcf_holders(holders, consumers, sentinel, cleanup_wait, *, query=None,
                      pause=None, clock=None):
    """Watch one run's scalar holder and consumer allocations."""
    import os
    import pwd
    import subprocess
    import time
    from pathlib import Path

    pause = pause or time.sleep
    clock = clock or time.monotonic
    if query is None:
        def query(argv):
            result = subprocess.run(argv, text=True, capture_output=True, check=True, timeout=60)
            return result.stdout

    owner = pwd.getpwuid(os.getuid()).pw_name
    if any(not job.isdecimal() for job in [*holders, *consumers]):
        raise ValueError("Expected scalar Slurm job IDs")
    jobs = set(holders) | set(consumers)
    terminal = {"COMPLETED", "CANCELLED", "FAILED", "TIMEOUT", "NODE_FAIL",
                "OUT_OF_MEMORY", "BOOT_FAIL", "DEADLINE", "PREEMPTED", "REVOKED"}
    settled = {}
    warned = {}

    def notice(key, text):
        now = clock()
        if now - warned.get(key, float("-inf")) >= 300:
            print(text, flush=True)
            warned[key] = now

    def snapshot():
        # A failed RPC supplies no lifecycle information. Query the account once per
        # poll; squeue -j can fail when even one of a group of old job IDs expires.
        active = {}
        try:
            queue = query(["squeue", "-h", "-u", owner, "-t", "all", "-o", "%i|%T|%r"])
            for line in queue.splitlines():
                job, state, reason = line.strip().split("|", 2)
                if job in jobs and state not in terminal:
                    active[job] = (state, reason)
                    settled.pop(job, None)
        except (OSError, subprocess.SubprocessError, ValueError) as exc:
            notice("squeue", f"Waiting for a complete Slurm queue response: {exc}")
            return None
        missing = jobs.difference(active, settled)
        if missing:
            try:
                accounting = query(["sacct", "-X", "-n", "-P", "-u", owner,
                                    "-j", ",".join(sorted(missing)), "-o", "JobID,State%40"])
                for line in accounting.splitlines():
                    job, raw_state = line.rstrip("|").strip().split("|")
                    state = raw_state.split()[0].rstrip("+")
                    if job in missing and state in terminal:
                        settled[job] = state
            except (OSError, subprocess.SubprocessError, ValueError, IndexError) as exc:
                notice("sacct", f"Waiting for terminal Slurm accounting: {exc}")
            unknown = missing - settled.keys()
            if unknown:
                notice("missing", "Awaiting accounting for " + ", ".join(sorted(unknown)))
        return active

    def cancel(job):
        try:
            query(["scancel", job])
        except (OSError, subprocess.SubprocessError) as exc:
            notice("cancel:" + job, f"Could not cancel {job}: {exc}")

    failed_holders = set()
    ended_marker = Path(sentinel).with_name("HOLDERS_ENDED")
    all_ended = False
    while True:
        active = snapshot()
        if active is not None:
            for holder in holders:
                if holder in settled and holder not in failed_holders:
                    print(f"Holder {holder} ended before teardown ({settled[holder]})", flush=True)
                    failed_holders.add(holder)
            if holders and all(job in settled for job in holders):
                if not all_ended:
                    ended_marker.touch()
                    all_ended = True
            elif all_ended and any(job in active for job in holders):
                ended_marker.unlink(missing_ok=True)
                all_ended = False
            for job in consumers:
                state, reason = active.get(job, ("", ""))
                if state == "PENDING" and reason in {"DependencyNeverSatisfied", "InvalidDependency"}:
                    print(f"Canceling pending VCF consumer {job} ({reason})", flush=True)
                    cancel(job)
            if all(job in settled for job in consumers):
                break
        pause(10)

    Path(sentinel).touch()
    print(f"All consumers have terminal Slurm states. Requested holder teardown: {sentinel}", flush=True)
    deadline = clock() + cleanup_wait
    while True:
        active = snapshot()
        if active is not None and all(job in settled for job in holders):
            return 1 if failed_holders or any(settled[job] != "COMPLETED" for job in holders) else 0
        now = clock()
        if now >= deadline + 120:
            print("Holder termination unconfirmed after teardown. Inspect Slurm accounting.", flush=True)
            return 1
        if now >= deadline and active is not None:
            for job in holders:
                if job in active:
                    notice("late:" + job, f"Canceling confirmed live holder {job} after teardown timeout")
                    cancel(job)
        pause(5)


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
    holders = [str(job) for job in holder_job_ids]
    consumers = [str(job) for job in consumer_job_ids]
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

python3 -u - <<'PY'
{inspect.getsource(watch_vcf_holders)}
raise SystemExit(watch_vcf_holders({holders!r}, {consumers!r}, {sentinel!r}, {core.VCF_DAEMON_CLEANUP_WAIT_SECONDS}))
PY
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
    condf_cpus = 24
    command = (
        f'{binary} --dump_conditional -o "{condf_prefix}" '
        f'--shared_vcf {shm_name} '
        f'-t "${{SLURM_CPUS_PER_TASK:-{condf_cpus}}}"')

    # Output validation
    out_val = (
        f'if [[ ! -s "{condf_path}" ]]; then\n'
        f'    echo "❌ ERROR: Expected output missing: {condf_path}"\n'
        f'    exit 1\n'
        f'fi\n'
        f'echo "✅ .condf generated: {condf_path}"'
    )

    daemon_node_line = f"#SBATCH --nodelist={core.DAEMON_NODELIST}" if core.DAEMON_NODELIST else ""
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

{skip_block}# Regeneration needs the live daemon before touching any old output.
{validation_block}
{force_cleanup_block}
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
{validation_block}
{skip_block}{daemon_ready_block}
echo "=== FILTERED INDIVIDUAL DEMUX ({filtered_threads} threads) ==="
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
{validation_block}
{skip_block}{daemon_ready_block}
{count_block}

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
    from atac_mate_inputs import direct_cache_key
    generation = direct_cache_key(inputs, args)
    receipt = prefix + core.ATAC_DEMUX_RECEIPT
    record = json.dumps({"routing": "template-v3", "generation": generation}, separators=(",", ":"))


    input_checks = [inputs[label] for label in (
        "bam", "bai", "whitelist", "main_vcf", "main_csi", "roster")]
    validation_block = "\n".join(
        f'if [[ ! -s {shlex.quote(path)} || ! -r {shlex.quote(path)} ]]; then\n'
        f'    echo "ERROR: Required ATAC demux input missing, empty, or unreadable: {path}" >&2\n'
        f'    exit 1\n'
        f'fi'
        for path in input_checks)
    skip_block = ""
    if not args.force:
        conditions = " && ".join(
            f"[[ -s {shlex.quote(path)} ]]" for path in expected)
        conditions += f" && grep -Fxq -- {shlex.quote(record)} {shlex.quote(receipt)}"
        skip_block = (
            f"if {conditions}; then\n"
            f'    echo "Complete ATAC demux outputs already exist for lib{lib_num}"\n'
            f'    echo "Skipping (use --force to rerun)"\n'
            f"    exit 0\n"
            f"fi\n")

    tools = os.path.dirname(inputs["demux_parallel"])
    # Slurm may start after new inputs were published. Check the same generation
    # on the worker before reuse and before publishing its completion receipt.
    cache_args = {key: value for key, value in vars(args).items() if key.startswith("atac_demux_")}
    validation = ("import json, sys; from types import SimpleNamespace; "
                  "sys.path.insert(0, sys.argv[1]); from atac_mate_inputs import direct_cache_key; "
                  "current=direct_cache_key(json.loads(sys.argv[2]), SimpleNamespace(**json.loads(sys.argv[3]))); "
                  "sys.exit(0 if current == sys.argv[4] else 'ATAC inputs changed after scheduling; regenerate this job')")
    generation_check = shlex.join(["python3", "-c", validation, tools, json.dumps(inputs),
                                   json.dumps(cache_args), generation])
    command = [
        "python3", os.path.join(tools, "atac_mate_inputs.py"),
        "--bam", inputs["bam"], "--roster", inputs["whitelist"],
        "--work", os.path.join(output_dir, "atac_scoring"),
        "--binary", os.path.join(tools, "atac_rna_cb_split"),
        "--threads", str(args.atac_demux_threads), "--",
        inputs["demux_parallel"], "--atac-templates",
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
        for path in expected if not path.endswith(core.ATAC_DEMUX_RECEIPT))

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
module load htslib/1.20 samtools/1.20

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
exec 9>{shlex.quote(prefix + ".atac_demux.lock")}
flock -x 9

{validation_block}
{generation_check}

{skip_block}rm -f -- {shlex.quote(prefix + core.ATAC_DEMUX_RECEIPT)}
{rendered_command}

echo ""
echo "=== OUTPUT VALIDATION ==="
MISSING=0
{output_checks}
if [[ "${{MISSING}}" -gt 0 ]]; then
    echo "ERROR: lib{lib_num} ATAC demux failed: ${{MISSING}} output files missing or empty" >&2
    exit 1
fi

{generation_check}
printf '%s\\n' {shlex.quote(record)} > {shlex.quote(receipt + ".tmp")}
mv -- {shlex.quote(receipt + ".tmp")} {shlex.quote(prefix + core.ATAC_DEMUX_RECEIPT)}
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
    fit_spec = None
    if arm_inputs:
        fit_spec = core._ambient_arm_fit_spec(lib_num, cond, assignment_source, inputs=arm_inputs)
        skip_block = ""
        if not force:
            early_arm_completion_block = (
                f'if {core._fit_receipt_command("reuse", fit_spec)}; then echo "Using verified '
                f'arm {arm_inputs["arm"]} fit"; exit 0; fi')
        early_arm_completion_block += f'\nfit_key=$({core._fit_receipt_command("key", fit_spec)})'

    # Expose only the native input bundle needed by the selected mode. A
    # reconciliation export cannot be linked directly because unchanged rows
    # may carry "NA" in the numeric LLR column. Four-arm comparison overlays
    # already carry the original demux LLR for every cell; legacy reconciled
    # runs retain their historical score-recovery behavior.
    if arm_inputs:
        # Preserve the exact four-column overlay and keep a stable input sidecar.
        assignment_input_block = (
            f'cp -- "{selected_assignments}" "{out_prefix}.assignments.tmp"\n'
            f'mv -fT -- "{out_prefix}.assignments.tmp" "{out_prefix}.assignments"')
    elif assignment_basis == "reconciled":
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
    if force or arm_inputs:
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
            out_prefix + ".fit_receipt.json",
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
        arm_validation_block = (
            "validate_identity_ambient_plan\n" +
            core._fit_receipt_command("seal", fit_spec) + ' "$fit_key"')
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

mkdir -p -- {shlex.quote(out_dir)}
exec 9>{shlex.quote(out_prefix + '.writer.lock')}
if ! flock -n 9; then
    echo {shlex.quote('ERROR: cannot acquire the ambient output writer lock: ' + out_prefix)} >&2
    exit 1
fi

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


def ploidy_refresh_inputs(h5ad, weights, libraries, score_archive=None):
    """Identify the small model bundle by content and the shared H5AD by generation."""
    from evidence_files import persistent_stamp, raw_digest
    weights = Path(weights).absolute()
    scaler = weights.with_name(weights.stem + "_scaler.npz")
    from ploidy_nn_input import PLOIDY_EVIDENCE_POLICY

    inputs = {"libraries": sorted(libraries), "policy": PLOIDY_EVIDENCE_POLICY,
              "weights_sha256": raw_digest(weights, nonempty=True),
              "scaler_sha256": raw_digest(scaler, nonempty=True)}
    if score_archive:
        import zipfile
        archive = Path(score_archive).resolve(strict=True)
        with zipfile.ZipFile(archive) as z:
            for name in ("score_metadata.json", "training_summary.json", "scores.tsv"):
                if z.namelist().count(name) != 1:
                    raise ValueError(f"{archive}: expected exactly one {name}")
            summary = json.loads(z.read("training_summary.json"))
            if any(summary.get(k) != inputs[k] for k in ("weights_sha256", "scaler_sha256")):
                raise ValueError(f"{archive}: desktop scores refer to different weights or scaler")
            if summary.get("tetraploid_score_min") != model_tetraploid_cutoff(weights):
                raise ValueError(f"{archive}: saved score cutoff differs from its trained model")
            metadata = json.loads(z.read("score_metadata.json"))
            if (metadata.get("format") != "cellbouncer_stage04_ploidy_scores_v1"
                    or not re.fullmatch(r"[0-9a-f]{64}", metadata.get("scores_sha256", ""))):
                raise ValueError(f"{archive}: expected Stage04 scores with cell QC metadata")
        # Bind the scientific contents, so merely repacking a ZIP does not rerun the release.
        return {**inputs, "method": "stage04_score_import_v1", "score_archive": str(archive),
                "scores_sha256": metadata["scores_sha256"]}
    h5ad = Path(h5ad).absolute()
    if not h5ad.is_file() or not h5ad.stat().st_size:
        raise ValueError(f"A nonempty full-depth H5AD is required: {h5ad}")
    return {**inputs, "method": "raw_count_ploidy_inference_v1", "h5ad": persistent_stamp(h5ad)}


def _ploidy_refresh_products(libraries):
    return ["all_libs.ploidy_calls_nn.tsv", *(f"lib{n}.ploidy_calls_nn.tsv" for n in libraries)]


def ploidy_refresh_complete(directory, inputs):
    """An inference directory appears only after all score tables are sealed."""
    from evidence_files import json_digest, persistent_stamp
    directory = Path(directory)
    if not directory.exists():
        return False
    receipt = json.loads((directory / "inference_receipt.json").read_text())
    names = _ploidy_refresh_products(inputs["libraries"])
    if (receipt.get("key") == json_digest(inputs) and receipt.get("inputs") == inputs
            and set(receipt["products"]) == set(names)
            and all(receipt["products"][n]["stamp"] == persistent_stamp(directory / n)[1:]
                    for n in names)):
        return True
    raise ValueError(f"Published ploidy inference outputs differ from their receipt: {directory}")


def import_ploidy_score_archive(inputs, weights, work):
    """Verify the scored Stage04 capture set and publish it with the native call writer."""
    import io
    import zipfile

    import numpy as np
    import pandas as pd
    import torch
    from ploidy_nn_input import INPUT_METHOD
    from run_ploidy_nn_inference import write_per_library

    checkpoint = torch.load(weights, map_location="cpu", weights_only=True)
    with zipfile.ZipFile(inputs["score_archive"]) as archive:
        summary = json.loads(archive.read("training_summary.json"))
        metadata = json.loads(archive.read("score_metadata.json"))
        if (checkpoint.get("input_method") != INPUT_METHOD or summary.get("input_method") != INPUT_METHOD
                or checkpoint["scaler_sha256"] != inputs["scaler_sha256"]
                or summary.get("original_training_manifest_sha256") != checkpoint["training_manifest_sha256"]
                or summary.get("qualified_manifest_sha256") != checkpoint["qualified_manifest_sha256"]):
            raise ValueError("Desktop scores and staged full-depth training checkpoint differ")
        witnesses = {str(k): value for k, value in checkpoint["input_witnesses"].items()}
        if (metadata.get("input_witnesses") != witnesses
                or metadata.get("normalization_genes_sha256") != checkpoint["normalization_genes_sha256"]
                or metadata.get("observation_keys_sha256") != checkpoint["observation_keys_sha256"]):
            raise ValueError("Desktop Stage04 metadata differ from the training H5AD")
        data = archive.read("scores.tsv")
    if not hashlib.sha256(data).hexdigest() == metadata["scores_sha256"] == inputs["scores_sha256"]:
        raise ValueError("Cell score table differs from the sealed desktop export")
    table = pd.read_csv(io.BytesIO(data), sep="\t", dtype={"library":"string", "barcode":"string", "qc_pass":"string"})
    required = {"library", "barcode", "prob_tetraploid", "qc_pass"}
    if not required <= set(table) or len(table) != metadata["row_count"] or not len(table):
        raise ValueError("Incomplete Stage04 score table")
    if (not table.library.str.fullmatch(r"[1-9][0-9]*", na=False).all()
            or not table.barcode.str.fullmatch(r"[ACGT]{16}-[1-9][0-9]*", na=False).all()
            or not table.qc_pass.isin(("0", "1")).all()
            or table.duplicated(["library","barcode"]).any()):
        raise ValueError("Invalid or duplicate physical capture keys or QC fields in the Stage04 scores")
    table["lib_num"] = table.library.astype(int)
    table["qc_pass"] = table.qc_pass.astype(int)
    if set(table.lib_num) != set(inputs["libraries"]):
        raise ValueError("Stage04 library set differs from the requested release")
    # The checkpoint hashes keys in numeric library and canonical barcode order.
    digest = hashlib.sha256()
    for library, barcode in table[["lib_num","barcode"]].sort_values(["lib_num","barcode"]).itertuples(index=False):
        digest.update(f"{library}\t{barcode}\n".encode("ascii"))
    if digest.hexdigest() != checkpoint["observation_keys_sha256"]:
        raise ValueError("Stage04 score rows must cover exactly the observations used by the final trainer")
    p = table.prob_tetraploid.to_numpy(dtype=np.float64)
    if not np.isfinite(p).all() or np.any((p < 0) | (p > 1)):
        raise ValueError("Non-finite or out-of-range tetraploid probability")
    p = p.astype(np.float32)
    table.index = table.barcode
    print(f"Importing {len(table):,} measured Stage04 NN scores with native QC", flush=True)
    write_per_library(np.column_stack((1.0 - p, p)), table, work, inputs["libraries"])


def score_ploidy_refresh(inputs, helper, weights, directory):
    """Score into a temporary sibling and publish only the complete pinned generation."""
    from evidence_files import atomic_json, json_digest, persistent_stamp, raw_digest
    from final_identity_assessment import owned_lock
    directory = Path(directory)
    libraries = inputs["libraries"]
    archive = inputs.get("score_archive")
    h5ad = None if archive else inputs["h5ad"][0]
    key = json_digest(inputs)
    if directory.parent.name != key or ploidy_refresh_inputs(h5ad, weights, libraries, archive) != inputs:
        raise ValueError("Ploidy inputs changed after submission")
    with owned_lock(directory.parent, key):
        if ploidy_refresh_complete(directory, inputs):
            return
        with tempfile.TemporaryDirectory(prefix=".ploidy-", dir=directory.parent) as tmp:
            work = Path(tmp) / "scores"
            work.mkdir()
            if archive:
                import_ploidy_score_archive(inputs, weights, work)
            else:
                subprocess.run([sys.executable, "-B", "-u", helper, "--require-raw-counts-model",
                                "--weights", weights, "--h5ad", h5ad, "--output_dir", str(work),
                                "--lib_range", ",".join(map(str, libraries))], check=True)
            products = {}
            for name in _ploidy_refresh_products(libraries):
                file = work / name
                products[name] = {"sha256": raw_digest(file, nonempty=True),
                                  "stamp": persistent_stamp(file)[1:]}
            if ploidy_refresh_inputs(h5ad, weights, libraries, archive) != inputs:
                raise ValueError("Ploidy inputs changed while preparing score tables")
            atomic_json(work / "inference_receipt.json",
                        {"key": key, "inputs": inputs, "products": products}, create_mode=0o666)
            work.rename(directory)
    print(f"Published verified ploidy calls for {len(libraries)} libraries in {directory}", flush=True)


def generate_ploidy_refresh_script(args, inputs, directory):
    helper = core.resolve_process_script("run_ploidy_nn_inference.py")
    command = ("import sys; sys.path.insert(0, sys.argv[1]); import json; "
               "from orchestrator_jobs import score_ploidy_refresh; "
               "score_ploidy_refresh(json.loads(sys.argv[2]), *sys.argv[3:])")
    body = shlex.join(["python3", "-B", "-u", "-c", command, core.SOFTWARE_BIN, json.dumps(inputs),
                       helper, str(Path(args.ploidy_nn_weights).absolute()), str(directory)])
    modules = ("miniforge/3", shlex.quote(args.ploidy_nn_module)) if args.ploidy_nn_module else ()
    if "score_archive" in inputs:
        return core._write_identity_sbatch("ploidy_score_import", body, cpus=1, mem="8G", modules=modules)
    resources = core._RUN_PARAMETERS["project"]["SBATCH_RESOURCES"]["generate_ploidy_nn_script"]
    return core._write_identity_sbatch("ploidy_nn_refresh", body, cpus=resources["cpus"],
                                       mem=resources["memory"], modules=modules)


def generate_identity_ploidy_refresh_script(args, libraries, scores, key, pin):
    workers = _identity_validation_workers(libraries, args)
    helper = core.resolve_process_script("refresh_identity_ploidy.py")
    body = shlex.join(["python3", "-B", "-u", helper, "--source-root", args.identity_reconciliation_root,
                       "--expected-release-sha256", pin, "--refresh-ploidy-root", str(scores),
                       "--refresh-ploidy-key", key, "--demux-root", core.get_demux_mapping_root(),
                       "--workers", str(workers)])
    model_min = model_tetraploid_cutoff(args.ploidy_nn_weights)
    if model_min is not None:
        body += f" --nn-homotypic-threshold {model_min}"
    return core._write_identity_sbatch("identity_ploidy_refresh", body, cpus=workers,
                                      mem=_identity_cohort_memory(libraries, max(64, 8 * workers), 256))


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
    model_min = score_tetraploid_cutoff(getattr(args, "ploidy_nn_weights", None), ploidy_root)
    if model_min is not None:
        external_min_prob = model_min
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


def _rna_cached_audit_command(lib_num, audit_root):
    resources = core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_posthoc_script']
    argv = ["python3", "-B", core._identity_helper("identity_reconciliation.py"), "rna-cached-audit",
            "--library", str(lib_num), "--audit-root", str(audit_root), "--counts-prefix", core.get_demux_prefix(lib_num),
            "--expected-pool-metadata", core.get_expected_pool_metadata(), "--threads", str(resources['cpus'])]
    if core.get_allowed_identities():
        argv.extend(["--allowed-identities", core.get_allowed_identities()])
    return shlex.join(argv)


def generate_rna_cached_audit_script(lib_num, audit_root, dependencies):
    resources = core._RUN_PARAMETERS['project']['SBATCH_RESOURCES']['generate_posthoc_script']
    return _write_identity_sbatch(
        f"rna_audit_repair_lib{lib_num}", _rna_cached_audit_command(lib_num, audit_root), dependencies,
        cpus=resources['cpus'], mem=resources['memory'], time=core.SLURM_TIME,
        modules=None, commands=("python3", "demux_parallel"))


def generate_posthoc_script(lib_num, dep_job_id, force, require_native=False):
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
    cached_audit = _rna_cached_audit_command(lib_num, audit_root) if require_native else ""
    if not force:
        skip_block = (
            f'if [[ -f "{core.get_call_qc_path(lib_num)}" ]] && '
            f'[[ -f "{core.get_species_qc_path(lib_num)}" ]] && '
            f'[[ -f "{core.get_swap_report_path(lib_num)}" ]]; then\n'
            f'    {cached_audit}\n'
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

{skip_block}

{validation_block}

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
{cached_audit}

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
        context=core._mt_ratio_context(prefer_future_refined))


def generate_mt_population_script(lib_nums, dep_job_ids, force, args):
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "tet_mito_ratio_workflow", os.path.join(core.TET_MITO_BIN, "mt_ratio_workflow.py"))
    worker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(worker)
    return worker.generate_mt_population_script(
        lib_nums, dep_job_ids, force, args, context=core._mt_ratio_context(getattr(args, "_mt_new_release_planned", False)))


def _write_identity_sbatch(job_name, body, dep_job_ids, cpus, mem, time, modules, commands, nodelist=None, partition=None, array=None):
    log_dir = os.path.join(core.get_log_dir(), "IDENTITY_RECONCILIATION")
    script_dir = core.get_script_dir()
    dep_line = core._identity_deps(dep_job_ids)
    if modules is None:
        modules = (
            "miniforge/3", "genomics-base/latest",
            "htslib/1.20", "cellbouncer/dev")
    module_lines = "\n".join(f"module load {module}" for module in modules)
    node_line = f"#SBATCH --nodelist={nodelist}" if nodelist else ""
    array_line = f"#SBATCH --array={array}" if array else ""
    log_name = f"{job_name}_lib%a_%A" if array else f"{job_name}_%j"
    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{log_name}.out
#SBATCH --error={log_dir}/{log_name}.err
#SBATCH --time={time or core.SLURM_TIME}
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}
#SBATCH --partition={partition or core.SLURM_PARTITION}
#SBATCH --nodes=1
{node_line}
{dep_line}
{array_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
module purge
{module_lines}
module list 2>&1
export PATH="{core.SOFTWARE_BIN}:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p -- {shlex.quote(os.path.join(core.AGGREGATE_ROOT, 'tmp'))}
TASK_TMP=$(mktemp -d -- {shlex.quote(os.path.join(core.AGGREGATE_ROOT, 'tmp'))}/identity_${{SLURM_JOB_ID:-manual}}.XXXXXX)
export TMPDIR="$TASK_TMP"
trap 'rm -rf -- "$TASK_TMP"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
free -h || true
{body}
"""
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    private = tempfile.mkdtemp(prefix=f"{job_name}_", dir=script_dir)
    path = os.path.join(private, f"{job_name}.sbatch")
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
if [[ {1 if args.force else 0} -eq 1 || ! -s "{distinguishability}" || "{core.VCF_SOURCE_PATHS['interindiv_20M']}" -nt "{distinguishability}" ]]; then
    "{panel_utility}" --vcf "{core.VCF_SOURCE_PATHS['interindiv_20M']}" --output "{distinguishability}"
else
    echo "Reusing existing NoMito panel distinguishability: {distinguishability}"
fi
test -s "{distinguishability}"
'''
    return core._write_identity_sbatch(
        "identity_metadata", body, dep_job_ids, cpus=1, mem="4G",
        commands=("python3", "nuclear_panel_distinguishability"))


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
    atac_arg = (" --require-atac-audits --atac-nominations-root " + shlex.quote(core.get_identity_atac_refresh_root(args))
                if args.identity_evidence_mode == "rna-atac" else "")
    model_min = score_tetraploid_cutoff(getattr(args, "ploidy_nn_weights", None), core.PLOIDY_CALLS_ROOT)
    nn_arg = "" if model_min is None else f" --nn-homotypic-threshold {model_min}"
    binding = f"lib{lib_num}.atac_audit_inputs.json"
    if atac_arg:
        publish_binding = f"""python3 - <<'PY_BINDING'
import sys
sys.path.insert(0, {core.SOFTWARE_BIN!r})
from identity_reconciliation import publish_candidate_audit_binding
publish_candidate_audit_binding({job_out!r}, {out!r}, {lib_num})
PY_BINDING"""
    else:
        publish_binding = f'rm -f -- "{out}/{binding}" "{job_out}/{binding}"'
    body = f"""mkdir -p "{out}" "{job_out}"
echo "IDENTITY_CANDIDATES lib{lib_num}: sparse hypotheses only; no ambient-RNA inputs"
python3 "{helper}" candidates --libraries {lib_num} --demux-root "{core.get_demux_mapping_root()}" --audit-root "{args.identity_audit_root}" {refined_arg} --nn-root "{core.PLOIDY_CALLS_ROOT}" --metadata-root "{core.get_identity_subdir(args, 'metadata')}" --output-root "{job_out}" --top-k {args.identity_candidate_top_k} --max-candidates {args.identity_max_candidates}{atac_arg}{nn_arg}

# Publish only this library's products into the canonical shared candidate root.
# The helper's all-library event summary remains isolated for the aggregate job.
for f in "{job_out}"/lib{lib_num}.*; do
    [[ -e "$f" ]] || continue
    [[ "$f" == "{job_out}/{binding}" ]] && continue
    destination="{out}/$(basename -- "$f")"
    if [[ -f "$destination" ]] && python3 - "$f" "$destination" <<'PY'
import sys
sys.path.insert(0, {core.SOFTWARE_BIN!r})
from orchestrator_workers import same_reduced_table
sys.exit(0 if same_reduced_table(sys.argv[1], sys.argv[2]) else 1)
PY
    then
        rm -f -- "$f"
    else
        mv -f -- "$f" "$destination"
    fi
done
test -s "{core.get_identity_candidate_path(lib_num, args)}"
{publish_binding}
"""
    return core._write_identity_sbatch(
        f"identity_candidates_lib{lib_num}", body, dep_job_ids,
        cpus=1, mem="12G", modules=("miniforge/3", "genomics-base/latest"),
        commands=("python3",))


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
        cpus=1, mem="2G")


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


def _identity_score_reuse_shell(candidates, scores, columns, folds_path=None, folds=None, evidence_paths=(), reuse_action="exit 0", fold_evidence_paths=()):
    module_dir = core.SOFTWARE_BIN
    return f'''if python3 - <<'PY'
import sys
sys.path.insert(0, {module_dir!r})
from orchestrator_workers import identity_scores_cover_candidates
sys.exit(0 if identity_scores_cover_candidates({candidates!r}, {scores!r}, {columns!r}, {folds_path!r}, {folds!r}, {evidence_paths!r}, fold_evidence_paths={fold_evidence_paths!r}) else 1)
PY
then
  echo "Reusing complete candidate-keyed scores: {scores}"
  {reuse_action}
fi'''


def generate_identity_nuclear_script(lib_num, args, dep_job_ids):
    outdir = core.get_identity_subdir(args, "nuclear")
    prefix = core.get_demux_prefix(lib_num)
    cand = core.get_identity_candidate_path(lib_num, args)
    score = core.get_identity_nuclear_score_path(lib_num, args)
    folds = os.path.join(outdir, f"lib{lib_num}.identity_site_fold_scores.tsv.gz")
    competition_fits = os.path.join(outdir, f"lib{lib_num}.ambient_candidate_fits.tsv")
    cmd = (
        f'"{os.path.join(core.SOFTWARE_BIN, "tetra_score_calls")}" '
        f'--counts "{prefix}.counts" --samples "{prefix}.samples" --assignments "{prefix}.assignments" '
        f'--candidate_manifest "{cand}" --output "{score}" --site-fold-output "{folds}" '
        f'--candidate-competition-fits "{competition_fits}" '
        f'--pileup-sites "{prefix}.pileup_sites.tsv.gz" --pileup-observations "{prefix}.pileup_obs.tsv.gz" '
        f'--pileup-molecules "{prefix}.pileup_molecules.tsv.gz" '
        f'--site-folds {args.identity_site_folds} '
        f'--candidate-axis-memory-mb {args.identity_assessment_memory_mb} "${{score_mode[@]}}"')
    reuse = "" if args.force else _identity_score_reuse_shell(
        cand, score, ('log_likelihood', 'score_status'), folds, args.identity_site_folds,
        evidence_paths=(prefix + '.counts', prefix + '.samples'),
        fold_evidence_paths=tuple(prefix + suffix for suffix in (
            '.pileup_sites.tsv.gz', '.pileup_obs.tsv.gz', '.pileup_molecules.tsv.gz')) + (competition_fits,))
    reuse_counts = "" if args.force else _identity_score_reuse_shell(
        cand, score, ('log_likelihood', 'score_status'),
        evidence_paths=(prefix + '.counts', prefix + '.samples'),
        reuse_action="score_mode=(--site-fold-only)")
    body = f'''mkdir -p "{outdir}"
{reuse}
score_mode=()
{reuse_counts}
echo "NUCLEAR_IDENTITY_SCORE lib{lib_num}: reconciliation hypothesis likelihoods and site folds"
echo "Candidate likelihoods support nomination; Brier assessments are computed for every cell."
{cmd}
test -s "{score}"
'''
    return core._write_identity_sbatch(
        f"identity_nuclear_lib{lib_num}", body, dep_job_ids,
        cpus=1, mem=args.identity_assessment_memory, commands=("python3", "tetra_score_calls"))


def _write_candidate_axis_sbatch(job_name, body, args, dep_job_ids, logical_dependencies, cpus, mem, modules, commands):
    paths = core._candidate_axis_paths(args)
    os.makedirs(paths["logs"], exist_ok=True)
    dependency = core._identity_deps(dep_job_ids)
    logical = ",".join(logical_dependencies or ()) or "NONE"
    module_lines = "\n".join(f"module load {name}" for name in modules)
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
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
{body}
'''
    directory = tempfile.mkdtemp(prefix=f"{job_name}_", dir=paths["logs"])
    path = os.path.join(directory, f"{job_name}.sbatch")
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
    from identity_job_contracts import decision_validation_path
    validation = str(decision_validation_path(args.identity_reconciliation_root))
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
  --error-ref {parameters["error_ref"]} \\
  --error-alt {parameters["error_alt"]} \\
  --min-evidence {parameters["min_evidence"]} \\
  --min-evidence-source {shlex.quote(parameters["min_evidence_source"])} \\
  --poor-fit-residual {parameters["poor_fit_residual"]}{targeted}
test -s {shlex.quote(os.path.join(paths["pairs"], f"lib{lib_num}.candidate_axis_pair_source_audit.tsv"))}
test -s {shlex.quote(os.path.join(paths["pairs"], f"lib{lib_num}.candidate_axis_pairs.tsv.gz"))}
test -s {shlex.quote(os.path.join(paths["pairs"], f"lib{lib_num}.candidate_axis_pair_exclusions.tsv.gz"))}
test -s {shlex.quote(os.path.join(paths["pairs"], f"lib{lib_num}.candidate_axis_pair_summary.tsv"))}
'''
    from identity_job_contracts import candidate_spec, wrap
    contract = candidate_spec(core, args, "pairs", [lib_num])
    body = wrap(body, contract, core._identity_helper("identity_job_contracts.py"))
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
temp_parent={shlex.quote(os.path.join(paths['root'], 'tmp'))}
mkdir -p -- "$temp_parent"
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
    from identity_job_contracts import candidate_spec, wrap
    contract = candidate_spec(core, args, "score", [lib_num])
    body = wrap(body, contract, core._identity_helper("identity_job_contracts.py"))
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
  --output-root {shlex.quote(paths["aggregate"])}{targeted}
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
    from identity_job_contracts import candidate_spec, wrap
    contract = candidate_spec(core, args, "aggregate", lib_nums)
    if getattr(args,"_candidate_axis_pin",None):
        contract["pin_view"]=args._candidate_axis_pin
    body = wrap(body, contract, core._identity_helper("identity_job_contracts.py"))
    return core._write_candidate_axis_sbatch(
        "IDENTITY_CANDIDATE_AXIS_AGGREGATE", body, args, dep_job_ids,
        logical_dependencies=tuple(
            [f"IDENTITY_CANDIDATE_AXIS_PAIRS_lib{value}" for value in lib_nums]
            + [f"IDENTITY_CANDIDATE_AXIS_SCORE_lib{value}" for value in lib_nums]
        ),
        cpus=1, mem="4G")


def _mt_recovery_inputs(lib_num, args):
    bam = Path(core.get_bam_path(lib_num) or os.path.join(core.get_lib_dir(lib_num), "gex.bam"))
    indexes = [Path(str(bam) + suffix) for suffix in (".bai", ".csi")]
    indexes.extend(bam.with_suffix(suffix) for suffix in (".bai", ".csi"))
    index = next((p for p in indexes if p.is_file()), indexes[0])
    return [bam, Path(args.mt_panel), Path(args.mt_site_manifest), Path(args.mt_haplotype_pairwise)], index


def plan_required_mt_recovery(lib_nums, args):
    """Decide exactly which MT scorers the reconciliation needs before any submission."""
    from orchestrator_workers import reusable_native_mt, require_mt_repairable_audit, _audited_file_stamp
    from concurrent.futures import ThreadPoolExecutor
    from mt_pairwise_contract import capture_policy_record
    repairs, rebind = [], []
    binary = Path(core.resolve_process_script("mt_identity_score"))

    def check(n):
        candidate = Path(core.get_identity_candidate_path(n, args))
        score = Path(core.get_mt_identity_score_path(n, args))
        inputs, index = _mt_recovery_inputs(n, args)
        if not candidate.is_file():
            raise ValueError(f"lib{n}: required MT candidate menu missing: {candidate}")
        ready = reusable_native_mt(n, candidate, score, inputs, index, binary, record=bool(args.submit))
        if not ready:
            missing = [str(p) for p in (*inputs, index) if not core.check_file_exists(str(p))]
            if not binary.is_file() or not os.access(binary, os.X_OK):
                missing.append(str(binary))
            if missing:
                raise ValueError(f"lib{n}: required native MT scores need repair; producer inputs missing: {', '.join(missing)}")
        bind = False
        if args.identity_evidence_mode == "rna-atac":
            # A missing or replaced MT artifact changes only its stamp. The
            # existing parent, RNA fits/folds and ATAC scores must still verify.
            root = Path(args.identity_reconciliation_root)
            receipt = root / "audit_provenance" / f"lib{n}.scores.json"
            try:
                stamp = _audited_file_stamp(score) if score.is_file() else None
                audited = json.loads(receipt.read_text())
                published = audited["outputs"]["mt/{lib}.mt_identity_scores.tsv.gz"]
                if (not ready or stamp != published or "mt_capture_provenance" not in audited
                        or capture_policy_record(candidate, score) != audited["mt_capture_provenance"]):
                    require_mt_repairable_audit(root, core.get_identity_atac_refresh_root(args), n)
                    bind = True
            except (OSError, ValueError, KeyError, TypeError) as exc:
                raise ValueError(f"lib{n}: required MT recovery cannot authenticate the other audited scores: {exc}") from exc
        return n, ready, bind

    # Historical native tables without a capture-policy marker may need an
    # indexed chrM check. Each native inspector uses one thread and no score
    # calculations. Later checks use the verified source stamps.
    workers = min(len(lib_nums), max(1, getattr(args, "identity_validation_workers", 8)))
    if os.environ.get("SLURM_CPUS_PER_TASK", "").isdigit():
        workers = min(workers, max(1, int(os.environ["SLURM_CPUS_PER_TASK"])))
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        for n, ready, bind in pool.map(check, lib_nums):
            if not ready:
                repairs.append(n)
            if bind:
                rebind.append(n)
    args._identity_mt_repairs = repairs
    args._identity_mt_rebind = rebind
    return repairs


def generate_identity_mt_script(lib_num, args, dep_job_ids):
    outdir = core.get_identity_subdir(args, "mt")
    outprefix = os.path.join(outdir, f"lib{lib_num}")
    score = core.get_mt_identity_score_path(lib_num, args)
    cand = core.get_identity_candidate_path(lib_num, args)
    bam = core.get_bam_path(lib_num) or os.path.join(core.get_lib_dir(lib_num), "gex.bam")
    binary = core.resolve_process_script("mt_identity_score")
    optional = core._identity_helper("identity_reconciliation.py")
    required = "1" if args.identity_require_mt else "0"
    cmd = (
        f'"{binary}" --bam "{bam}" --vcf "{args.mt_panel}" --candidate_manifest "{cand}" '
        f'--library_id "lib{lib_num}" --site_manifest "{args.mt_site_manifest}" '
        f'--haplotype_groups "{args.mt_haplotype_groups}" --haplotype_pairwise "{args.mt_haplotype_pairwise}" '
        f'--output_prefix "{outprefix}" --threads "${{SLURM_CPUS_PER_TASK}}"')
    mt_inputs, index = _mt_recovery_inputs(lib_num, args)
    check = f'''check_mt_score() {{
python3 -B - <<'PY_MT_SCORE'
import sys
sys.path.insert(0, {core.SOFTWARE_BIN!r})
from orchestrator_workers import reusable_native_mt
sys.exit(0 if reusable_native_mt({lib_num}, {cand!r}, {score!r}, {list(map(str, mt_inputs))!r}, {str(index)!r}, {binary!r}, record=True) else 1)
PY_MT_SCORE
}}'''
    reuse = ""
    if not args.force:
        reuse = f'''if check_mt_score
then
  echo "Reusing verified native MT scores: {score}"
  exit 0
fi'''
    verify_output = f'test -s "{score}"'
    if args.identity_require_mt:
        verify_output = f'''if ! check_mt_score; then
  echo "ERROR: lib{lib_num}: freshly written MT score failed native evidence or candidate validation: {score}" >&2
  exit 1
fi'''
    body = f'''mkdir -p "{outdir}"
{check}
{reuse}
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
{verify_output}
'''
    return core._write_identity_sbatch(
        f"identity_mt_lib{lib_num}", body, dep_job_ids,
        cpus=4, mem=args.identity_mt_memory, commands=("python3",))


def generate_identity_atac_script(lib_num, args, dep_job_ids):
    if args.identity_evidence_mode == "rna":
        outdir = core.get_identity_subdir(args, "atac")
        cand = core.get_identity_candidate_path(lib_num, args)
        final_score = core.get_atac_identity_score_path(lib_num, args)
        optional = core._identity_helper("identity_reconciliation.py")
        body = f'''mkdir -p "{outdir}"
python3 "{optional}" optional-status --candidate-manifest "{cand}" --modality atac --status ATAC_NOT_REQUESTED --output "{final_score}"
'''
        return core._write_identity_sbatch(f"identity_atac_not_requested_lib{lib_num}", body, dep_job_ids, cpus=1, mem="2G")

    # The historical entry point returns a single Slurm script. Produce the
    # same public per-candidate score via the current template-aware phases.
    return generate_identity_atac_evidence_script(lib_num, args, "all", dep_job_ids)


def schedule_identity_occupancy_audit(libraries, args):
    """Report heterotypic pair evidence and diploid culture origins from existing decisions."""
    helper = core._identity_helper("identity_occupancy_audit.py")
    decisions = Path(core.get_identity_subdir(args, "decisions"))
    required = [helper, decisions / "reconciliation_manifest.json", decisions / "diploid_origin_summary.tsv",
                decisions / "fusion_culture_composition.tsv",
                *(decisions / f"lib{lib}.reconciled_cells.tsv.gz" for lib in libraries)]
    missing = [str(path) for path in required if not core.check_file_exists(path)]
    if missing:
        raise ValueError("IDENTITY_OCCUPANCY_AUDIT missing inputs: " + ", ".join(missing))

    output = Path(core.get_identity_subdir(args, "occupancy_audit"))
    if set(libraries) != set(core.ALL_LIBRARIES):
        output /= "subset_" + "_".join(str(lib) for lib in sorted(libraries))
    cmd = ["python3", "-B", helper,
           "--identity-root", os.path.abspath(args.identity_reconciliation_root),
           "--output-root", str(output), "--libraries", *map(str, libraries)]
    script = core._write_identity_sbatch(
        "identity_occupancy_audit", shlex.join(cmd), cpus=1, mem="8G",
        time=args.time, modules=("miniforge/3", "genomics-base/latest"))
    if args.submit:
        job = core.submit_job(script)
        print(f"  IDENTITY_OCCUPANCY_AUDIT: job {job}")
    else:
        print(f"  IDENTITY_OCCUPANCY_AUDIT dry run: {script}")
    print(f"  Report: {output / 'occupancy_case_and_diploid_origins.zip'}")


def record_identity_recovery(args, first_job, submissions):
    """Attach accepted prologue IDs to the one status command for this recovery."""
    from identity_chain_timing import accepted, save
    directory = Path(core.get_identity_subdir(args, "timing")) / str(first_job)
    path = directory / "submitted.json"
    stages = json.loads(path.read_text()) if path.exists() else {}
    if not stages:
        save(directory, "journal", str(Path(core.AGGREGATE_ROOT) / "identity_evidence_dispatches"))
        print(f"  Chain timing: orchestrate_tetraploid_swap.py --identity-chain-status {shlex.quote(str(directory))}")
    for stage, job, script in submissions:
        accepted(directory, job, script)
        stages[stage] = str(job)
    save(directory, "submitted", stages)


def schedule_identity_reconciliation_recovery(lib_nums, args, generated, include_final_evidence=False):
    """Refresh decisions and optionally continue the evidence tail in one launch."""
    if args.submit and include_final_evidence:
        from identity_submission import recovery_admission, recovery_request_keys
        key, current_key = recovery_request_keys(lib_nums, args, core.RUN_PARAMETERS_PATH, core._RUN_PARAMETERS)
        directory = Path(core.get_identity_subdir(args, "timing")) / "admissions"
        with recovery_admission(directory, key, getattr(args, "_identity_mt_repairs", ()),
                                core.AGGREGATE_ROOT, request_v2=current_key) as admission:
            return _queue_identity_recovery(lib_nums, args, generated, include_final_evidence, admission)
    return _queue_identity_recovery(lib_nums, args, generated, include_final_evidence, None)


def _queue_identity_recovery(lib_nums, args, generated, include_final_evidence, admission):
    def queue(stage, build):
        if admission:
            prior = admission.state["stages"].get(stage)
            if prior:
                return prior
            admission.stage = stage
        script = build()
        return (core.submit_job(script) if args.submit else None), script

    if admission and "IDENTITY_RECONCILE" in admission.state["stages"]:
        first = admission.state["stages"]["IDENTITY_RECONCILE"][0]
        status = Path(core.get_identity_subdir(args, "timing")) / first
        print(f"  Reattaching accepted jobs: orchestrate_tetraploid_swap.py --identity-chain-status {shlex.quote(str(status))}")
    steps = [
        ("IDENTITY_RECONCILE", core.generate_identity_reconcile_script),
        ("IDENTITY_VALIDATE", core.generate_identity_validate_script),
    ]
    if include_final_evidence:
        steps.append(("IDENTITY_FINAL_EVIDENCE", core.generate_identity_final_evidence_planner_script))
    job_ids = {}
    mt_jobs = []
    repairs = set(getattr(args, "_identity_mt_repairs", ()))
    if admission:
        repairs.update(int(stage.removeprefix("MT_IDENTITY_SCORE_lib")) for stage in admission.state["stages"]
                       if stage.startswith("MT_IDENTITY_SCORE_lib"))
    for n in sorted(repairs):
        stage = f"MT_IDENTITY_SCORE_lib{n}"
        job, script = queue(stage, lambda: core.generate_identity_mt_script(n, args))
        generated.append(("MT_IDENTITY_SCORE", f"lib{n}", script))
        job_ids[stage] = job
        if job:
            mt_jobs.append((stage, job, script))
            print(f"  MT_IDENTITY_SCORE lib{n}: job {job}")
    dependencies = [job for _, job, _ in mt_jobs]
    for stage, builder in steps:
        if admission:
            dependencies = [job for job in dependencies if job not in admission.completed]
        job, script = queue(stage, lambda: builder(lib_nums, args, dep_job_ids=dependencies or None))
        generated.append((stage, "selected_libraries", script))
        job_ids[stage] = job
        dependencies = [job] if job else []
        if job:
            print(f"  {stage}: job {job}")
            if include_final_evidence:
                rows = [(stage, job, script)]
                if stage == "IDENTITY_RECONCILE":
                    rows.extend(mt_jobs)
                record_identity_recovery(args, job_ids["IDENTITY_RECONCILE"], rows)
    return job_ids


def _audited_stage_shell(lib_nums, args, stage, publish=False):
    if args.identity_evidence_mode != "rna-atac":
        return ""
    helper = "record_audited_identity_stage" if publish else "require_audited_identity_stage"
    root = os.path.abspath(args.identity_reconciliation_root)
    atac = core.get_identity_atac_refresh_root(args)
    repair = ""
    if not publish and stage == "scores" and getattr(args, "_identity_mt_rebind", ()):
        repair = f"""from orchestrator_workers import bind_repaired_mt_score
for n in {list(args._identity_mt_rebind)!r}:
    bind_repaired_mt_score({root!r}, {atac!r}, n)
"""
    return f"""python3 -B - <<'PY_STAGE'
import sys
sys.path.insert(0, {core.SOFTWARE_BIN!r})
from orchestrator_workers import {helper}
{repair}for lib_num in {list(lib_nums)!r}:
    {helper}({root!r}, {atac!r}, lib_num, {stage!r})
PY_STAGE"""


def _identity_cohort_memory(libraries, minimum_gib, full_cohort_gib):
    # These jobs keep cell tables from multiple libraries resident. Budget for
    # the selected share of the 40-library cohort, retaining each stage's floor.
    requested_gib = math.ceil(len(libraries) * full_cohort_gib / 40)
    return f"{max(minimum_gib, requested_gib)}G"


def generate_identity_reconcile_script(lib_nums, args, dep_job_ids, scores_generated=False):
    helper = core._identity_helper("identity_reconciliation.py")
    workers = min(getattr(args, "identity_reconcile_workers", 16), len(lib_nums))
    if workers < 1:
        raise ValueError("--identity-reconcile-workers must be positive and requires a nonempty library selection")
    libs = " ".join(str(x) for x in lib_nums)
    decisions = core.get_identity_subdir(args, "decisions")
    reports = core.get_identity_subdir(args, "reports")
    auto = "--auto-apply" if args.identity_auto_apply else "--review-only"
    model_min = score_tetraploid_cutoff(getattr(args, "ploidy_nn_weights", None), core.PLOIDY_CALLS_ROOT)
    if model_min is not None:
        auto += f" --nn-homotypic-threshold {model_min}"
    if getattr(args, "force", False):
        auto += " --rebuild"
    if getattr(args, "identity_require_mt", False):
        auto += " --require-mt"
    atac_arg = (
        f'--atac-root "{core.get_identity_subdir(args, "atac")}" '
        if args.identity_evidence_mode == "rna-atac" else ""
    )
    body = f'''mkdir -p "{decisions}" "{reports}"
{_audited_stage_shell(lib_nums, args, "scores", publish=scores_generated)}
echo "IDENTITY_RECONCILE: {workers} capture workers and cohort-wide recurrence"
python3 -u "{helper}" reconcile --workers {workers} --libraries {libs} --culture-workbook {shlex.quote(core.IDENTITY_LIBRARY_CONVERSIONS_XLSX)} --mapping-input-root {shlex.quote(core.BEEGFS_ROOT)} --metadata-root "{core.get_identity_subdir(args, 'metadata')}" --candidate-root "{core.get_identity_subdir(args, 'candidates')}" --nuclear-root "{core.get_identity_subdir(args, 'nuclear')}" --mt-root "{core.get_identity_subdir(args, 'mt')}" {atac_arg}--nn-root "{core.PLOIDY_CALLS_ROOT}" --refined-root "{core.TETRA_REFINE_ROOT}" --refined-optional --audit-root "{args.identity_audit_root}" --demux-root "{core.get_demux_mapping_root()}" --panel-metadata "{core.PANEL_METADATA}" --panel-distinguishability "{os.path.join(core.get_identity_subdir(args, 'metadata'), 'nuclear_panel_distinguishability.tsv')}" --output-root "{decisions}" --reports-root "{reports}" --evidence-mode {args.identity_evidence_mode} --write-reconciled-assignments {auto}
test -s "{os.path.join(decisions, 'all_libraries.reconciled_cells.tsv.gz')}"
{_audited_stage_shell(lib_nums, args, "decisions", publish=True)}
'''
    return core._write_identity_sbatch(
        "identity_reconcile", body, dep_job_ids, cpus=workers,
        mem=_identity_cohort_memory(lib_nums, minimum_gib=16 * workers, full_cohort_gib=256))


def _identity_validation_workers(lib_nums, args):
    workers = min(getattr(args, "identity_validation_workers", 8), len(lib_nums))
    if workers < 1:
        raise ValueError("--identity-validation-workers must be positive and requires selected libraries")
    return workers


def generate_identity_validate_script(lib_nums, args, dep_job_ids):
    workers = _identity_validation_workers(lib_nums, args)
    helper = core._identity_helper("validate_identity_reconciliation.py")
    libs = " ".join(str(x) for x in lib_nums)
    validation = core.get_identity_subdir(args, "validation")
    atac_root = (
        core.get_identity_subdir(args, "atac")
        if args.identity_evidence_mode == "rna-atac" else "")
    body = f'''mkdir -p "{validation}"
echo "IDENTITY_VALIDATE: structural invariants; unresolved scientific evidence is nonfatal"
python3 -u "{helper}" --workers {workers} --libraries {libs} --demux-root "{core.get_demux_mapping_root()}" --metadata-root "{core.get_identity_subdir(args, 'metadata')}" --candidate-root "{core.get_identity_subdir(args, 'candidates')}" --nuclear-root "{core.get_identity_subdir(args, 'nuclear')}" --mt-root "{core.get_identity_subdir(args, 'mt')}" --atac-root "{atac_root}" --decisions-root "{core.get_identity_subdir(args, 'decisions')}" --reports-root "{core.get_identity_subdir(args, 'reports')}" --evidence-mode {args.identity_evidence_mode} --output-root "{validation}"
'''
    return core._write_identity_sbatch(
        "identity_validate", body, dep_job_ids, cpus=workers,
        mem=_identity_cohort_memory(lib_nums, minimum_gib=max(12, 8 * workers), full_cohort_gib=64))


def generate_identity_finalize_script(lib_nums, args, candidate_axis_root, frozen_ambient_root, four_arm_root, dep_job_ids, checkpoint_only):
    workers = _identity_validation_workers(lib_nums, args)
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
    pin = getattr(args, "_release_replay_pin", "")
    optional = ""
    copy_path = getattr(args, "identity_copy_controls", None)
    if copy_path:
        from identity_release_receipts import copy_control_binding
        copy_path = os.path.abspath(copy_path)
        pin_copy = copy_control_binding(copy_path, expected_sha=getattr(args, "_copy_manifest_sha256", None))["manifest_sha256"]
        optional += " " + shlex.join(["--copy-controls", copy_path, "--copy-controls-sha256", pin_copy])
    if getattr(args, "_release_nn_threshold", None) is not None:
        optional += f" --nn-homotypic-threshold {args._release_nn_threshold}"
    for option, value in (
            ("candidate-axis-root", candidate_axis_root),
            ("frozen-ambient-root", frozen_ambient_root),
            ("four-arm-root", four_arm_root),
            ("review-input", args.identity_review_input)):
        if value:
            optional += f" --{option} {shlex.quote(os.path.abspath(value))}"
    if getattr(args, "_donor_repair_scope", None):
        optional += " --donor-repair-scope " + shlex.quote(args._donor_repair_scope)
    if checkpoint_only:
        optional += " --checkpoint-only"
    if pin:
        if not checkpoint_only or not re.fullmatch(r"[0-9a-f]{64}", pin):
            raise ValueError("Release replay requires an exact checkpoint receipt")
        optional += f" --expected-release-sha256 {pin}"
    else:
        optional += " --auto-apply" if args.identity_auto_apply else " --review-only"
    validator_cmd = ["python3", "-B", "-u", validator, "--workers", str(workers), "--libraries",
                     *map(str, lib_nums), "--demux-root", core.get_demux_mapping_root(),
                     "--metadata-root", core.get_identity_subdir(args, "metadata"),
                     "--candidate-root", core.get_identity_subdir(args, "candidates"),
                     "--nuclear-root", core.get_identity_subdir(args, "nuclear"),
                     "--mt-root", core.get_identity_subdir(args, "mt"), "--atac-root", atac_root,
                     "--decisions-root", core.get_identity_subdir(args, "decisions"),
                     "--reports-root", core.get_identity_subdir(args, "reports"),
                     "--evidence-mode", args.identity_evidence_mode, "--output-root", validation]
    if pin:
        validator_cmd.extend(["--final-root", final_root, "--figure-root", os.path.abspath(args.reconciliation_figure_root)])
        refresh = core.get_identity_atac_refresh_root(args) if args.identity_evidence_mode == "rna-atac" else ""
        with tempfile.NamedTemporaryFile(mode="w", prefix="release_validation_", suffix=".json",
                                         dir=core.get_script_dir(), delete=False) as spec:
            json.dump(validator_cmd, spec)
        optional += " --release-validation-spec " + shlex.quote(spec.name)
        # The replay command itself authenticates the pin under the publication
        # lock. Then validate only its child, or that same generation on retry.
        precheck = f"""python3 -B - <<'PY_SOURCE'
import sys
sys.path.insert(0, {core.SOFTWARE_BIN!r})
from identity_release_replay import require_replay_input
require_replay_input({final_root!r}, {list(lib_nums)!r}, {args.identity_evidence_mode!r},
                     {pin!r}, {args.identity_require_mt!r})
PY_SOURCE"""
        validate = f"""python3 -B - <<'PY_RELEASE'
import sys
sys.path.insert(0, {core.SOFTWARE_BIN!r})
from identity_release_replay import validate_replay
validate_replay({final_root!r}, {refresh!r}, {list(lib_nums)!r},
                {args.identity_evidence_mode!r}, {pin!r}, {spec.name!r})
PY_RELEASE"""
    else:
        precheck = _audited_stage_shell(lib_nums, args, "finalized" if checkpoint_only else "decisions")
        validate = "\n".join([shlex.join(validator_cmd), _audited_stage_shell(lib_nums, args, "finalized", publish=True)])
    assignment_tests = "\n".join(
        f'test -s {shlex.quote(os.path.join(final_assignments, f"lib{value}.reconciled.assignments"))}'
        for value in lib_nums)
    body = f'''export MPLCONFIGDIR="$TMPDIR/matplotlib"
mkdir -p "$MPLCONFIGDIR" {shlex.quote(aggregate)} {shlex.quote(final_assignments)}
{precheck}
echo "IDENTITY_FINALIZE: three-state assignment contract and canonical exports"
python3 -B -u {shlex.quote(helper)} finalize --workers {workers} \\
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
for figure in identity_reconciliation_joint_supported_held_transitions.png identity_assignment_status.png identity_line_changes.png; do
  if [[ ! -s {shlex.quote(os.path.abspath(args.reconciliation_figure_root))}/"$figure" ]]; then
    echo "WARNING: optional reconciliation figure unavailable: $figure" >&2
  fi
done
echo "Validating canonical identity exports and their scientific invariants"
{validate}
'''
    return core._write_identity_sbatch(
        "identity_release_replay" if pin else "identity_finalize", body, dep_job_ids, cpus=workers,
        mem=_identity_cohort_memory(lib_nums, minimum_gib=max(64, 8 * workers), full_cohort_gib=256),
        modules=("miniforge/3", "genomics-base/latest"),
        commands=("python3",))


def generate_identity_final_evidence_planner_script(lib_nums, args, dep_job_ids, reuse_only, fill_missing, fill_scope_libraries):
    worker_args = dict(vars(args))
    # Running the generated batch script executes its whole graph, including when submitted later.
    worker_args["submit"] = True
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
python3 -B -u {shlex.quote(core._identity_helper('orchestrate_tetraploid_swap.py'))} \\
  --_identity-final-evidence-worker {shlex.quote(payload)}
'''
    return core._write_identity_sbatch(
        stage_name.lower(), body, dep_job_ids,
        cpus=1, mem="4G",
        modules=("miniforge/3", "genomics-base/latest"),
        commands=("python3", "sbatch"))


def _slurm_memory_kib(value):
    match = re.fullmatch(r"([0-9]+)([KMGT]?)", str(value).upper())
    if not match:
        raise ValueError(f"Cannot compare SLURM memory request: {value}")
    amount, unit = match.groups()
    return (int(amount) * {"": 1024, "K": 1, "M": 1024,
                           "G": 1024 ** 2, "T": 1024 ** 3}[unit]
            if int(amount) else math.inf)


def generate_identity_atac_evidence_script(lib_num, args, phase, dep_job_ids, array_libraries=None):
    """Use the same resumable full-length producer as ATAC_REFRESH."""
    resources = {
        "demux": (args.atac_refresh_demux_threads, args.atac_refresh_demux_memory),
        "audit": (min(8, args.atac_refresh_demux_threads), args.atac_refresh_demux_memory),
        "evidence": (args.atac_refresh_extract_threads + 1, args.atac_refresh_extract_memory),
        "fit": (args.atac_refresh_fit_cpus, args.atac_refresh_fit_memory),
    }
    phases = tuple(resources) if phase == "all" else (phase,)
    cpus = max(resources[p][0] for p in phases)
    memory = (max((resources[p][1] for p in phases), key=_slurm_memory_kib)
              if phase == "all" else resources[phase][1])
    array = None
    job_name = f"identity_atac_{phase}_lib{lib_num}"
    if array_libraries is not None:
        array = ",".join(str(lib) for lib in array_libraries)
        job_name = f"identity_atac_{phase}"
    body = ""
    for current in phases:
        payload = json.dumps({"library": lib_num, "phase": current, "args": vars(args)}, separators=(",", ":"))
        body += shlex.join(["python3", "-B", core._identity_helper("orchestrate_tetraploid_swap.py"),
                            "--_identity-atac-evidence-worker", payload]) + "\n"
    modules = ["miniforge/3", "genomics-base/latest", "htslib/1.20"]
    if "demux" in phases:
        modules.append("bcftools/1.20")
    if "demux" in phases or "evidence" in phases:
        modules.append("samtools/1.20")
    return core._write_identity_sbatch(
        job_name, body, dep_job_ids, cpus=cpus, mem=memory, time=args.atac_refresh_time,
        nodelist=args.atac_refresh_nodelist, partition=args.atac_refresh_partition, array=array,
        modules=tuple(modules) + ("cellbouncer/dev",))



def _identity_rna_ambient_fit_body(lib_num, args):
    outdir = core.get_identity_subdir(args, "nuclear")
    prefix = core.get_contam_prefix(lib_num, core.AMBIENT_PLOT_DEFAULT_CONDITION, "demux")
    command = [os.path.join(core.SOFTWARE_BIN, "tet_contam_estimate"),
               "-o", prefix, "--fit-selected-candidates", core.get_identity_candidate_path(lib_num, args),
               "--selected-ambient-profile", prefix + ".ambient_endpoint_profile.tsv",
               "--selected-ambient-state", prefix + ".ambient_selected_state.tsv",
               "--candidate-fits-out", os.path.join(outdir, f"lib{lib_num}.ambient_candidate_fits.tsv"),
               "-T", str(args.identity_assessment_cpus)]
    return ("mkdir -p -- " + shlex.quote(outdir) + "\n" +
            f"echo 'lib{lib_num}: fitting comparable RNA candidates against the selected called-cell ambient background'\n" +
            shlex.join(command))


def generate_identity_rna_ambient_fit_script(lib_num, args, dep_job_ids):
    """Generate a standalone script for callers requesting a single-library job."""
    return core._write_identity_sbatch(
        f"identity_rna_ambient_lib{lib_num}", _identity_rna_ambient_fit_body(lib_num, args), dep_job_ids,
        cpus=args.identity_assessment_cpus, mem=args.identity_assessment_memory,
        modules=("htslib/1.20", "cellbouncer/dev"), commands=("tet_contam_estimate",))


def _identity_array_directory(name):
    from tempfile import mkdtemp
    script_dir = Path(core.get_script_dir()).resolve()
    script_dir.mkdir(parents=True, exist_ok=True)
    return Path(mkdtemp(dir=script_dir, prefix=name + "_"))


def _identity_array_worker(path, body):
    with path.open("x") as handle:
        handle.write("#!/bin/bash\nset -euo pipefail\n")
        handle.write(body)
        handle.write("\n")
    path.chmod(0o400)


def _identity_array_script(directory, libraries, dependencies, cpus, memory, modules=(), commands=(), job_name=None):
    # Keep job bodies outside sbatch and shell argv. Old submissions and
    # requeued tasks retain their own scripts after new plans are made.
    dispatch = 'bash -- ' + shlex.quote(str(directory)) + '/lib"${SLURM_ARRAY_TASK_ID:?}".sh'
    selection = ",".join(str(lib) for lib in libraries)
    return core._write_identity_sbatch(
        job_name or directory.name, dispatch, dependencies, cpus=cpus, mem=memory, modules=modules, commands=commands,
        array=selection)


def schedule_identity_rna_fits(libraries, args, candidates, primary_jobs, generated, fallback_scripts=None):
    """Let independent libraries use available slots when their own inputs are ready."""
    if not libraries:
        return {}
    primary = dict(primary_jobs)

    def schedule(stage, name, dependencies, body_for_library, cpus, memory, modules=(), commands=()):
        directory = _identity_array_directory(name)
        for lib in dependencies:
            _identity_array_worker(directory / f"lib{lib}.sh", body_for_library(lib))
        script = _identity_array_script(
            directory, dependencies, None, cpus, memory, modules, commands)
        generated.append((stage, "selected_libraries", script))
        if not args.submit:
            return {lib: None for lib in dependencies}
        job = core.submit_job_array(script, dependencies)
        print(f"  {stage}: array {job} for libraries " + ",".join(map(str, dependencies)))
        return {lib: f"{job}_{lib}" for lib in dependencies}

    if fallback_scripts:
        # The primary estimator keeps its native resource request and script.
        resources = core._RUN_PARAMETERS["project"]["SBATCH_RESOURCES"]["generate_contam_script"]
        primary.update(schedule(
            "IDENTITY_AMBIENT_PRIMARY", "identity_ambient_primary",
            {lib: [candidates.get(lib)] for lib in fallback_scripts},
            lambda lib: Path(fallback_scripts[lib]).read_text(),
            resources["cpus"], resources["memory"]))

    return schedule(
        "RNA_IDENTITY_AMBIENT", "identity_rna_ambient",
        {lib: [candidates.get(lib), primary.get(lib)] for lib in libraries},
        lambda lib: _identity_rna_ambient_fit_body(lib, args),
        args.identity_assessment_cpus, args.identity_assessment_memory,
        modules=("htslib/1.20", "cellbouncer/dev"), commands=("tet_contam_estimate",))


def _assessment_spec(lib_num, args):
    from identity_tail_receipts import ASSESSMENT_METHOD
    identity = Path(args.identity_reconciliation_root).absolute()
    tag = f"lib{lib_num}"
    ambient = core.get_contam_prefix(lib_num,core.AMBIENT_PLOT_DEFAULT_CONDITION,"demux")
    mode = args.identity_evidence_mode
    inputs = [core.get_identity_candidate_path(lib_num,args)]
    prefixes = [core.get_demux_prefix(lib_num)]
    modalities = ["rna"]
    scripts = [core._identity_helper(name) for name in ("final_identity_assessment.py","identity_tail_receipts.py",
               "identity_release_receipts.py","identity_reconciliation_common.py","evidence_files.py")]
    inputs.extend(scripts)
    inputs.extend(Path(core.SOFTWARE_BIN)/name for name in ("tetra_score_calls","tet_contam_estimate"))
    inputs.extend(ambient+suffix for suffix in (".samples",".counts",".counts.capture_keys.tsv",".condf",".ambient_endpoint_profile.tsv",".ambient_selected_state.tsv"))
    fit = Path(core.get_identity_subdir(args,"nuclear"))/f"{tag}.ambient_candidate_fits.tsv"
    inputs.extend((fit,Path(str(fit)+".parts")/"inputs.tsv",Path(str(fit)+".parts")/"published.sha256"))
    atac = None
    if mode=="rna-atac":
        modalities.append("atac")
        atac = Path(core.get_identity_atac_refresh_root(args))/tag
        prefixes.append(str(atac/"demux"/f"{tag}_atac_demuxed"))
        inputs.extend([Path(core.SOFTWARE_BIN)/"atac_ambient_model",core._identity_helper("atac_ambient.py"),
                       core._identity_helper("atac_refresh.py"),atac/"fit_task.json",atac/"fit_complete.json"])
        inputs.extend(identity/"atac"/f"{tag}.{suffix}" for suffix in ("ambient_selected_state.tsv","ambient_endpoint_profile.tsv"))
    for prefix in prefixes:
        inputs.extend(str(prefix)+suffix for suffix in (".samples",".pileup_sites.tsv.gz",".pileup_obs.tsv.gz",".pileup_obs.tsv.gz.capture_keys.tsv",".pileup_molecules.tsv.gz"))
    outputs = [f"manifests/{tag}.final_call_candidates.tsv.gz"]
    outputs.extend(f"{assay}/{tag}.{name}" for assay in modalities
                   for name in ("final_call_axis_scores.tsv.gz","ambient_candidate_fits.tsv"))
    assay_evidence = {assay:[str(prefix)+s for s in (".samples",".pileup_sites.tsv.gz",".pileup_obs.tsv.gz")]
                      for assay,prefix in zip(modalities,prefixes)}
    endpoints = {"rna":[ambient+s for s in (".ambient_selected_state.tsv",".ambient_endpoint_profile.tsv")]}
    if atac:
        endpoints["atac"] = [str(identity/"atac"/f"{tag}.{s}") for s in ("ambient_selected_state.tsv","ambient_endpoint_profile.tsv")]
    # Keep the exact generator fingerprint for provenance. The scientific
    # compatibility contract is the method version and its explicit settings.
    command_method = hashlib.sha256(inspect.getsource(generate_identity_assessment_script).encode()).hexdigest()
    return dict(identity=str(identity),lib=tag,atac_library=str(atac) if atac else None,
                assay_evidence=assay_evidence,endpoints=endpoints,
                inputs=list(map(str,inputs)),outputs=outputs,settings=dict(mode=mode,command_method=command_method,
                method_version=ASSESSMENT_METHOD,
                poor_fit=args.identity_poor_fit_residual,min_evidence=core.CANDIDATE_AXIS_MIN_EVIDENCE,
                atac_error_ref=args.atac_demux_error_ref if atac else None,atac_error_alt=args.atac_demux_error_alt if atac else None,
                **(dict(atac_ambient_model=getattr(args, "atac_ambient_model", "three-component"),
                        atac_ambient_method="ATAC_PROFILE_BFGS_V2") if atac else {})))


def _tail_current(check,*params):
    try:
        return bool(check(*params))
    except (FileNotFoundError,ValueError,TypeError,KeyError,IndexError,EOFError):
        return False


def _droplet_ready(lib,args):
    from identity_tail_receipts import droplet_current, droplet_input_paths
    output = Path(core.AGGREGATE_ROOT)/"droplet_evidence"
    roots = (args.identity_reconciliation_root, core.get_identity_atac_refresh_root(args), args.identity_audit_root)
    sources = droplet_input_paths(*roots, args.expected_pool_metadata, core.SOFTWARE_BIN, lib)
    return droplet_current(output, lib, sources, roots, getattr(args, "atac_ambient_model", "three-component"))


def identity_tail_plan(lib_nums,args,final_current=True):
    from identity_tail_receipts import assessment_current, assessment_record, cohort_current, file_sha256
    from identity_tail_receipts import assessment_gather_method_current
    from identity_release_receipts import require_current_final, require_validated_decisions
    libraries=sorted(set(lib_nums))
    root=Path(args.identity_reconciliation_root)
    output=Path(core.AGGREGATE_ROOT)/"droplet_evidence"
    wants_droplets=getattr(args,"_report_droplet_evidence",False)
    from identity_reconciliation import FINAL_SCHEMA_VERSION
    from identity_targeted_requests import current_inventory
    published_workers = {}
    if final_current:
        verified = require_current_final(root/"aggregate")
        source = verified["source"]
        if source["mode"] != args.identity_evidence_mode or not set(libraries).issubset(source["libraries"]):
            raise ValueError("Finalized identity scope differs from the requested assessment")
    reuse = final_current and not getattr(args,"force",False)
    from identity_release_replay import published_nomination_pin
    if (reuse and source.get("donor_release_method") == FINAL_SCHEMA_VERSION
            and current_inventory(source) and source.get("direct_comparison_applied")
            and published_nomination_pin(root, source) and libraries == source["libraries"]):
        from identity_release_replay import published_receipt
        seal, pin, generation = published_receipt(root)
        if seal != verified:
            raise ValueError("Identity release changed while checking completed nomination evidence")
        valid = require_validated_decisions(root, libraries, args.identity_evidence_mode)
        if valid.get("final_release_sha256") == pin:
            name = "aggregate/final_identity_assessment_inputs.json"
            content = (generation / name).read_bytes()
            if hashlib.sha256(content).hexdigest() != seal["products"][name]:
                raise ValueError("Published assessment gather differs from the nominated release")
            gather = json.loads(content)
            published_workers = {library: record["worker"] for library,record in gather.get("direct_score_sources", {}).items()
                                 if record.get("worker") and library not in gather.get("workers", {})}
    assessment=[]
    droplets=[]
    read_only = None if getattr(args, "_build_assignment_index", False) else True
    for index, n in enumerate(libraries, 1):
        current=reuse and _tail_current(assessment_current,_assessment_spec(n,args), read_only, published_workers.get(f"lib{n}"))
        if current and args.identity_evidence_mode=="rna-atac":
            from orchestrator_workers import audited_identity_stage_current
            current=audited_identity_stage_current(root,core.get_identity_atac_refresh_root(args),n,"axis")
        if not current:
            assessment.append(n)
        if wants_droplets and (not current or not _tail_current(_droplet_ready,n,args)):
            droplets.append(n)
        if reuse and (index % 10 == 0 or index == len(libraries)):
            print(f"Checked assessment and requested report receipts for {index}/{len(libraries)} libraries.",
                  file=sys.stderr, flush=True)
    def gather_ready():
        receipt=json.loads((root/"aggregate/final_identity_assessment_inputs.json").read_bytes())
        expected={f"lib{n}":file_sha256(assessment_record(_assessment_spec(n,args))) for n in libraries}
        preserved = {**published_workers, **receipt.get("workers", {})}
        if ({k:preserved.get(k) for k in expected}!=expected or receipt.get("weights")!=[1.,1.]
                or not assessment_gather_method_current(receipt, file_sha256(core._identity_helper("final_identity_assessment.py")))):
            return False
        validation=require_validated_decisions(root,libraries,args.identity_evidence_mode)
        if not validation.get("final_release_sha256")==file_sha256(root/"aggregate/identity_release_receipt.json"):
            return False
        return True
    # A subset assessment must never start a donor inventory for unselected libraries.
    full_donor_scope = not final_current or (
        libraries == source["libraries"] and source.get("donor_release_method") == FINAL_SCHEMA_VERSION)
    nominations_measured = final_current and current_inventory(source)
    return dict(full_donor_scope=full_donor_scope, nominations_measured=nominations_measured,
                assessment_libraries=assessment,droplet_libraries=droplets,
                assessment_aggregate=bool(assessment) or not _tail_current(gather_ready),
                droplet_aggregate=wants_droplets and (bool(droplets) or not _tail_current(cohort_current,output,libraries)))


def _droplet_array_script(libraries, args, generated):
    output = Path(core.AGGREGATE_ROOT) / "droplet_evidence"
    cpus = args.atac_refresh_fit_cpus
    memory = max(("128G", args.atac_refresh_fit_memory), key=_slurm_memory_kib)
    run = [
        "python3", "-B", core._identity_helper("droplet_evidence.py"), "library",
        "--atac-ambient-model", getattr(args, "atac_ambient_model", "three-component"),
        "--analysis-root", core.get_demux_mapping_root(),
        "--identity-root", os.path.abspath(args.identity_reconciliation_root),
        "--atac-refresh-root", core.get_identity_atac_refresh_root(args),
        "--posthoc-root", os.path.abspath(args.identity_audit_root),
        "--expected-pool", os.path.abspath(args.expected_pool_metadata),
        "--output-root", str(output), "--threads", str(cpus), "--binary-dir", core.SOFTWARE_BIN,
        "--plan-time", str(clock.time_ns()),
    ]
    if getattr(args, "force", False):
        run.append("--force")
    body = '\n'.join([
        'lib=${SLURM_ARRAY_TASK_ID:?}',
        'receipt_dir=' + shlex.quote(str(output / "submissions")) + '/"${SLURM_ARRAY_JOB_ID:?}"',
        'mkdir -p -- "$receipt_dir"',
        'receipt="$receipt_dir/lib$lib.ok"',
        'rm -f -- "$receipt" "$receipt_dir/lib$lib.failure.json" "$receipt_dir/lib$lib.reused.json"',
        ': > "$receipt_dir/lib$lib.started"',
        shlex.join(run) + ' --library "$lib"',
    ])
    script = core._write_identity_sbatch(
        "droplet_evidence", body, cpus=cpus, mem=memory, time=core.SLURM_TIME,
        array=",".join(map(str, libraries)),
        modules=("miniforge/3", "genomics-base/latest", "htslib/1.20", "cellbouncer/dev"))
    generated.append(("DROPLET_EVIDENCE", "selected_libraries", script))
    return script


def _add_droplet_reports(graph, libraries, changed, args, generated, *, scored=(),
                         assessment_array=None, parents=(), include_cohort=True):
    """One array per dependency policy, followed by one cohort pinned to these members."""
    scored = set(scored)
    arrays = {}
    for subset, predecessor in (
            ([n for n in changed if n in scored], assessment_array),
            ([n for n in changed if n not in scored], None)):
        if subset:
            array = graph.add(
                "droplet_evidence", libraries=subset, array=subset,
                aftercorr=[predecessor] if predecessor else (), afterok=() if predecessor else parents,
                build=lambda resolve, members=subset: _droplet_array_script(members, args, generated))
            arrays.update(dict.fromkeys(subset, array))
    if not include_cohort:
        return next(iter(arrays.values()), None)
    from identity_tail_receipts import file_sha256
    root = Path(core.AGGREGATE_ROOT) / "droplet_evidence"
    members = {str(n): ({"array": arrays[n]} if n in arrays else
                        {"digest": file_sha256(root / f"lib{n}/summary.json")}) for n in libraries}
    return _add_droplet_cohort(graph, libraries, args, generated, members, tuple(dict.fromkeys(arrays.values())))


def _add_droplet_cohort(graph, libraries, args, generated, member_plan, parents, array_job=None):
    def build(resolve):
        workers = _identity_validation_workers(libraries, args)
        output = Path(core.AGGREGATE_ROOT) / "droplet_evidence"
        command = ["python3", "-B", core._identity_helper("droplet_cohort.py"),
                   "--output-root", str(output), "--workers", str(workers),
                   "--identity-root", os.path.abspath(args.identity_reconciliation_root),
                   "--libraries", *map(str, libraries)]
        if member_plan is not None:
            # The cohort records accepted Slurm IDs or digests of already verified members.
            pins = {key: ({"array": str(resolve(row["array"]) or "pending")} if "array" in row else row)
                    for key, row in member_plan.items()}
            command.extend(["--member-plan", json.dumps(pins, separators=(",", ":"))])
        if array_job and resolve(array_job):
            command.extend(["--array-job", str(resolve(array_job))])
        script = core._write_identity_sbatch(
            "droplet_evidence_cohort", shlex.join(command), cpus=workers, mem=f"{max(16, 2 * workers)}G",
            time=core.SLURM_TIME, modules=("miniforge/3", "genomics-base/latest"))
        generated.append(("DROPLET_EVIDENCE_COHORT", "selected_libraries", script))
        return script

    return graph.add("droplet_evidence_cohort", libraries=libraries, afterany=parents, build=build)


def schedule_droplet_evidence(lib_nums, args, assessment_array=None, wait_for=None, generated=None, cohort=True):
    from identity_plan_preview import JobPlan
    from identity_tail_receipts import cohort_current

    libraries = sorted(set(lib_nums))
    changed = libraries
    if cohort and not assessment_array and not wait_for and not getattr(args, "force", False):
        changed = [lib for lib in libraries if not _tail_current(_droplet_ready, lib, args)]
        root = Path(core.AGGREGATE_ROOT) / "droplet_evidence"
        if not changed and _tail_current(cohort_current, root, libraries):
            return None
    graph = JobPlan()
    job = _add_droplet_reports(
        graph, libraries, changed, args, generated if generated is not None else [],
        scored=libraries if assessment_array else (), assessment_array=assessment_array,
        parents=wait_for or (), include_cohort=cohort)
    return graph.execute(core, submit=args.submit).get(job)


def schedule_droplet_cohort(libraries, args, array_job=None, generated=None, member_plan=None, array_jobs=()):
    from identity_plan_preview import JobPlan
    from identity_tail_receipts import cohort_current, file_sha256

    root = Path(core.AGGREGATE_ROOT) / "droplet_evidence"
    if not array_job and not array_jobs and member_plan is None and not getattr(args, "force", False):
        if all(_tail_current(_droplet_ready, n, args) for n in libraries) and _tail_current(cohort_current, root, libraries):
            return None
        member_plan = {str(n): ({"digest": file_sha256(root / f"lib{n}/summary.json")}
                       if (root / f"lib{n}/summary.json").is_file() else {}) for n in libraries}
    graph = JobPlan()
    parents = [job for job in (array_job, *array_jobs) if job]
    gather = _add_droplet_cohort(graph, libraries, args, generated if generated is not None else [],
                                 member_plan, parents, array_job)
    return graph.execute(core, submit=args.submit).get(gather)


def _primary_assessment_fallbacks(active, pending_rna_inputs):
    """Freeze which library workers need a conditional primary-endpoint fit."""
    fallbacks = {}
    for lib in active:
        prefix = str(core.get_demux_prefix(lib))
        evidence = [prefix + s for s in (".samples", ".pileup_sites.tsv.gz", ".pileup_obs.tsv.gz")]
        ambient_prefix = core.get_contam_prefix(lib, core.AMBIENT_PLOT_DEFAULT_CONDITION, "demux")
        if (pending_rna_inputs or all(core.check_file_exists(p) for p in evidence)) and not core.selected_ambient_outputs_current(ambient_prefix):
            fallbacks[lib] = (evidence, ambient_prefix)
    return fallbacks


def _assessment_array_script(libraries, args, fallbacks, generated):
    directory = _identity_array_directory("identity_assessment")
    for lib in libraries:
        worker = directory / f"lib{lib}.sh"
        score_worker = worker
        if lib in fallbacks:
            evidence, prefix = fallbacks[lib]
            ambient_script = core.generate_contam_script(
                lib, core.COND_BY_ABBREV[core.AMBIENT_PLOT_DEFAULT_CONDITION],
                force=True, assignment_source="demux")
            generated.append(("IDENTITY_AMBIENT_PRIMARY", f"lib{lib}", ambient_script))
            primary_worker = directory / f"primary{lib}.sh"
            score_worker = directory / f"assessment{lib}.sh"
            _identity_array_worker(primary_worker, Path(ambient_script).read_text())
            current = ("import sys; sys.path.insert(0," + repr(core.SOFTWARE_BIN) +
                       "); from orchestrate_tetraploid_swap import selected_ambient_outputs_current as current; "
                       "sys.exit(0 if current(" + repr(prefix) + ") else 1)")
            inputs = " && ".join("[[ -s " + shlex.quote(path) + " ]]" for path in evidence)
            _identity_array_worker(worker, "\n".join([
                "module load miniforge/3 genomics-base/latest",
                "if " + inputs + " && ! python3 -B -c " + shlex.quote(current) + "; then",
                "  bash -- " + shlex.quote(str(primary_worker)), "fi", "bash -- " + shlex.quote(str(score_worker))]))
        script = generate_identity_assessment_script(lib, args, [])
        generated.append(("IDENTITY_ASSESSMENT", f"lib{lib}", script))
        _identity_array_worker(score_worker, Path(script).read_text())
    cpus, memory = args.identity_assessment_cpus, args.identity_assessment_memory
    if fallbacks:
        resources = core._RUN_PARAMETERS["project"]["SBATCH_RESOURCES"]["generate_contam_script"]
        cpus = max(cpus, resources["cpus"])
        memory = max((memory, resources["memory"]), key=_slurm_memory_kib)
    script = _identity_array_script(directory, libraries, [], cpus, memory, job_name="identity_assessment")
    generated.append(("IDENTITY_ASSESSMENT", "selected_libraries", script))
    return script


def build_final_tail(graph, libraries, args, parents=(), final_current=True, *, aggregate_only=False,
                     include_refresh=True, pending_rna_inputs=False, generated=None):
    """Describe assessment and consumers for the available finalized generation."""
    from contextlib import nullcontext
    from final_identity_assessment import AssignmentIndexUnavailable
    from identity_file_checks import FileVerificationRequired, planning_reads
    generated = generated if generated is not None else []
    parents = tuple(job for job in parents if job)
    libraries = tuple(sorted(set(libraries)))
    # Checkpoint admission already covers preflight and tail with one read
    # budget. The deferred worker has an explicit compute verification context.
    bounded_plan = not (getattr(args, "_assessment_checkpoint", False) or getattr(args, "_build_assignment_index", False))
    cache = Path(core.get_identity_subdir(args, "timing")) / "verified_file_generations.json"
    try:
        with (planning_reads(cache) if bounded_plan else nullcontext()):
            selection = identity_tail_plan(libraries, args, final_current=final_current)
    except (AssignmentIndexUnavailable, FileVerificationRequired) as exc:
        if getattr(args, "_build_assignment_index", False):
            raise
        return core._add_identity_tail_planner(graph, args, libraries, parents, aggregate_only=aggregate_only,
                                              reason=str(exc))
    active = [] if aggregate_only else selection["assessment_libraries"]
    array = None
    if active:
        fallbacks = _primary_assessment_fallbacks(active, pending_rna_inputs)
        array = graph.add(
            "identity_assessment", libraries=active, array=active, afterok=parents,
            details={"primary_ambient_if_needed": sorted(fallbacks)} if fallbacks else None,
            build=lambda resolve: _assessment_array_script(active, args, fallbacks, generated))
    assessment = None
    gather = selection["assessment_aggregate"]
    nominations = (not aggregate_only and not getattr(args, "_fixed_evidence_scope", False)
                   and selection["full_donor_scope"] and (gather or not selection["nominations_measured"]))
    handoff = None
    if gather and nominations:
        # The path is private to this aggregate and its dependent inventory. Previews create no files.
        from uuid import uuid4
        handoff = Path(args.identity_reconciliation_root) / "timing" / f"assessed_release_{uuid4().hex}.json"
    if gather:
        def build_assessment_gather(resolve):
            script = generate_identity_assessment_aggregate_script(libraries, args, [], source_handoff=handoff)
            generated.append(("IDENTITY_ASSESSMENT_AGGREGATE", "selected_libraries", script))
            return script
        assessment = graph.add("identity_assessment_aggregate", libraries=libraries,
                               afterok=[array] if array else parents, build=build_assessment_gather)
    published = [assessment] if assessment else parents
    if selection["droplet_aggregate"]:
        _add_droplet_reports(graph, libraries, selection["droplet_libraries"], args, generated,
                             scored=active, assessment_array=array, parents=parents)
    if nominations:
        from copy import copy
        from identity_release_replay import published_receipt
        from identity_targeted_requests import add_inventory_planner
        root = Path(args.identity_reconciliation_root).absolute()
        generation = pin = cutoff = None
        if handoff is None:
            receipt, pin, current = published_receipt(root)
            generation, cutoff = current.name, receipt["source"].get("release_nn_tetraploid_min")
        follow = copy(args)
        follow._post_donor_consumers = True
        follow._include_refresh_after_donor_measurements = include_refresh
        follow._post_donor_task_bound = _post_assessment_tasks(args, include_refresh)
        return add_inventory_planner(graph, core, follow, root, generation, pin, libraries, cutoff,
                                     afterok=published, source_handoff=handoff)
    add_post_assessment_consumers(graph, libraries, args, published,
                                  include_refresh=include_refresh, generated=generated)
    return assessment


def _post_assessment_tasks(args, include_refresh):
    mt = getattr(args, "_identity_followup_mt_libraries", ())
    total = int(bool(include_refresh and getattr(args, "_atac_refresh_completion", None)))
    if mt and getattr(args, "_identity_followup_mt", False):
        if getattr(args, "_identity_followup_mt_fusion", False):
            total += len(mt)
        total += int(bool(getattr(args, "_identity_followup_mt_population", False)))
    return total


def add_post_assessment_consumers(graph, libraries, args, parents, *, include_refresh=True, generated=None):
    """Keep existing release consumers behind the final validated identity publication."""
    generated = [] if generated is None else generated
    published = list(parents)
    mt_libraries = getattr(args, "_identity_followup_mt_libraries", ())
    if getattr(args, "_identity_followup_mt", False) and mt_libraries:
        fusion_jobs = []
        if getattr(args, "_identity_followup_mt_fusion", False):
            ambient_jobs = getattr(args, "_identity_followup_mt_ambient_jobs", {})
            for lib in mt_libraries:
                def build_mt(resolve, lib=lib):
                    script = core.generate_mt_fusion_script(lib, force=True, args=args)
                    generated.append(("MT_FUSION", f"lib{lib}", script))
                    return script
                ambient = ambient_jobs.get(str(lib))
                fusion_jobs.append(graph.add(f"mt_fusion_lib{lib}", libraries=[lib],
                                   afterok=[*published, *([ambient] if ambient else [])], build=build_mt))
        if getattr(args, "_identity_followup_mt_population", False):
            def build_mt_population(resolve):
                script = core.generate_mt_population_script(mt_libraries, force=True, args=args)
                generated.append(("MT_POPULATION", "selected_libraries", script))
                return script
            graph.add("mt_population", libraries=mt_libraries, afterok=[*published, *fusion_jobs], build=build_mt_population)
    if include_refresh and getattr(args, "_atac_refresh_completion", None):
        body = shlex.join(["python3", "-B", core._identity_helper("atac_refresh.py"), "--config",
                           args._atac_refresh_completion, "--worker", "publish", "--index", "0"])
        graph.add("atac_refresh_publish", libraries=libraries, afterok=published,
                  build=lambda resolve: core._write_identity_sbatch(
                      "atac_refresh_publish", body, cpus=1, mem=args.atac_refresh_final_memory, time=args.atac_refresh_time))


def schedule_identity_assessment(lib_nums, args, dep_job_ids=None, generated=None, aggregate_only=False):
    from identity_plan_preview import JobPlan

    graph = JobPlan()
    parents = tuple(job for job in (dep_job_ids or ()) if job)
    assessment = build_final_tail(
        graph, lib_nums, args, parents, final_current=not parents, aggregate_only=aggregate_only,
        include_refresh=False, pending_rna_inputs=bool(parents), generated=generated)
    core.finish_plot_plan(graph, args, lib_nums)
    return graph.execute(core, submit=args.submit).get(assessment)


def check_assessment_checkpoint(libraries, args, aggregate_only):
    from identity_release_receipts import require_validated_decisions

    print("Checking validated identity inputs for the published assessment checkpoint.",
          file=sys.stderr, flush=True)
    root = Path(args.identity_reconciliation_root)
    require_validated_decisions(root, libraries, args.identity_evidence_mode, require_mt=args.identity_require_mt)
    required = [core._identity_helper("final_identity_assessment.py"),
                root/"aggregate/identity_reconciliation_final_cells.tsv.gz"]
    required.extend(core.get_identity_candidate_path(n, args) for n in libraries)
    for path in required:
        if not core.check_file_exists(path):
            raise ValueError(f"IDENTITY_ASSESSMENT input missing: {path}")
    if args.identity_evidence_mode == "rna-atac":
        for n in libraries:
            core.require_current_atac_stage(n, args, "axis" if aggregate_only else "finalized")


def run_finalized_assessment(libraries, args, *, aggregate_only):
    """Plan and dispatch the assessment of an already published identity release."""
    from contextlib import nullcontext
    from identity_chain_timing import save
    from identity_file_checks import FileVerificationRequired, planning_reads
    from identity_plan_preview import JobPlan
    from identity_submission import claim

    with (claim(core.AGGREGATE_ROOT, wait_for_reports=False) if args.submit else nullcontext()) as dispatch:
        if dispatch:
            writers = sorted(set(dispatch.predecessors) | set(dispatch.state["deferred"].values()))
            if writers:
                raise ValueError("Identity work is already active for this analysis: " + ", ".join(writers))
        graph = JobPlan()
        try:
            cache = Path(core.get_identity_subdir(args, "timing")) / "verified_file_generations.json"
            with planning_reads(cache, write_cache=args.submit):
                check_assessment_checkpoint(libraries, args, aggregate_only)
                print("Checking which assessment and report outputs can be reused.", file=sys.stderr, flush=True)
                build_final_tail(graph, libraries, args, aggregate_only=aggregate_only, include_refresh=False)
        except FileVerificationRequired as exc:
            graph = JobPlan()
            core._add_identity_tail_planner(graph, args, libraries, [], aggregate_only=aggregate_only,
                                            reason=str(exc))
        core.finish_plot_plan(graph, args, libraries)
        plan = graph.describe()
        if args.identity_evidence_plan:
            print(json.dumps(plan, indent=2, sort_keys=True))
            return 0
        count = plan.get("downstream_tasks")
        if count is None:
            lower, upper = plan["downstream_task_bounds"]
            print(f"Finalized checkpoint: {len(graph.jobs)} initial submission, {lower}–{upper} total tasks.")
        else:
            print(f"Finalized checkpoint: {len(graph.jobs)} submissions, {count} tasks.")
        for job in graph.jobs:
            scope = "libraries " + ",".join(map(str, job.array)) if job.array else f"{len(job.libraries)} libraries"
            print(f"  {job.name} ({scope})")
            if job.deferred:
                print(f"    {job.deferred['reason']}. The compute job checks reuse before submitting dependent tasks.")
        if not args.submit:
            if count is not None:
                graph.execute(core, submit=False)
            return 0

        status = None
        stages = {}
        def accepted(job, job_id, script):
            nonlocal status
            if status is None:
                status = Path(core.get_identity_subdir(args, "timing")) / str(job_id)
                print(f"  Chain timing: orchestrate_tetraploid_swap.py --identity-chain-status {shlex.quote(str(status))}",
                      flush=True)
            record = {"job": str(job_id), "script": Path(script).name}
            if job.array:
                record["array"] = ",".join(map(str, job.array))
            save(status, str(job_id), record)
            if job.deferred:
                save(status, f"continuation_{job_id}", dict(record, journal=str(dispatch.root)))
            stages[job.id] = str(job_id)
            save(status, "submitted", stages)
        graph.execute(core, on_accepted=accepted)
        if status:
            save(status, "dispatched", stages)
    return 0


def generate_identity_assessment_script(lib_num, args, dep_job_ids):
    root = os.path.join(os.path.abspath(args.identity_reconciliation_root), "all_cell_axis")
    spec = _assessment_spec(lib_num,args)
    scratch = os.path.join(root,".worker",f"lib{lib_num}")
    manifests = os.path.join(scratch, "manifests")
    receipt_cmd = ["python3","-B",core._identity_helper("identity_tail_receipts.py")]
    spec_args = ["--spec",json.dumps(spec,separators=(",",":")),"--scratch",scratch,"--plan-time",str(clock.time_ns())]
    final_root = os.path.join(os.path.abspath(args.identity_reconciliation_root), "aggregate")
    helper = core._identity_helper("final_identity_assessment.py")
    manifest = os.path.join(manifests, f"lib{lib_num}.final_call_candidates.tsv.gz")
    scorer = os.path.join(core.SOFTWARE_BIN, "tetra_score_calls")
    lines = [
        "mkdir -p -- "+shlex.quote(scratch),
        "exec 9>"+shlex.quote(os.path.join(scratch,"worker.lock")),
        "flock -x 9",
        shlex.join([*receipt_cmd,"start",*spec_args]),
        shlex.join(["python3", "-B", helper, "prepare", "--libraries", str(lib_num),
                    "--candidate-root", core.get_identity_subdir(args, "candidates"),
                    "--ledger-cache", os.path.join(root, "final_assignment_index.sqlite"),
                    "--final-root", final_root, "--output-root", manifests]),
    ]
    if not getattr(args,"force",False):
        warm = ["if "+shlex.join([*receipt_cmd,"verify",*spec_args])+"; then"]
        if args.identity_evidence_mode=="rna-atac":
            warm.append(_audited_stage_shell([lib_num],args,"axis",publish=True))
        warm.extend(["  echo 'Reused verified per-library assessment'","  exit 0","fi"])
        lines[3:3] = warm
    inputs = [("RNA", core.get_demux_prefix(lib_num))]
    if args.identity_evidence_mode == "rna-atac":
        inputs.append(("ATAC", os.path.join(core.get_identity_atac_refresh_root(args),
                                           f"lib{lib_num}", "demux", f"lib{lib_num}_atac_demuxed")))
    for modality, prefix in inputs:
        outdir = os.path.join(scratch, modality.lower())
        cache = os.path.join(root, "cache", f"lib{lib_num}", modality.lower())
        output = os.path.join(outdir, f"lib{lib_num}.final_call_axis_scores.tsv.gz")
        command = [scorer, "--final-call-axis-output", output,
                   "--candidate_manifest", manifest, "--samples", prefix + ".samples",
                   "--pileup-sites", prefix + ".pileup_sites.tsv.gz",
                   "--pileup-observations", prefix + ".pileup_obs.tsv.gz",
                   "--candidate-axis-temp-dir", cache, "--libname", f"lib{lib_num}",
                   "--modality", modality, "--threads", str(args.identity_assessment_cpus),
                   "--final-call-axis-cache-prefix", os.path.join(cache, "evidence"),
                   "--final-call-axis-memory-mb", str(args.identity_assessment_memory_mb),
                   "--error_ref", "0.001" if modality == "RNA" else str(args.atac_demux_error_ref),
                   "--error_alt", "0.001" if modality == "RNA" else str(args.atac_demux_error_alt),
                   "--min_evidence", str(core.CANDIDATE_AXIS_MIN_EVIDENCE),
                   "--poor-fit-residual", str(args.identity_poor_fit_residual)]
        required = [prefix + suffix for suffix in (".samples",".pileup_sites.tsv.gz",".pileup_obs.tsv.gz")]
        has_sites = " && ".join("[[ -s "+shlex.quote(path)+" ]]" for path in required)
        if modality == "RNA":
            ambient_prefix = core.get_contam_prefix(lib_num, core.AMBIENT_PLOT_DEFAULT_CONDITION, "demux")
            original_fits = os.path.join(core.get_identity_subdir(args, "nuclear"), f"lib{lib_num}.ambient_candidate_fits.tsv")
            fits = os.path.join(outdir, f"lib{lib_num}.ambient_candidate_fits.tsv")
            profile = ambient_prefix + ".ambient_endpoint_profile.tsv"
            state = ambient_prefix + ".ambient_selected_state.tsv"
            original_menu = core.get_identity_candidate_path(lib_num, args)
            fit_command = [os.path.join(core.SOFTWARE_BIN, "tet_contam_estimate"),
                           "-o", ambient_prefix, "--selected-ambient-profile", profile,
                           "--selected-ambient-state", state, "--candidate-fits-out", fits,
                           "-T", str(args.identity_assessment_cpus)]
            choose_source = [
                "python3", "-B", "-c",
                "import sys; sys.path.insert(0, " + repr(core.SOFTWARE_BIN) + "); "
                "from final_identity_assessment import assessment_fit_source; "
                "print(assessment_fit_source(*sys.argv[1:7], audited=sys.argv[7]=='rna-atac', estimator=sys.argv[8]))",
                manifest, original_menu, original_fits, ambient_prefix, profile, state, args.identity_evidence_mode,fit_command[0]]
            lines.extend([
                "mkdir -p -- " + shlex.quote(outdir),
                "if " + has_sites + " && [[ -s " + shlex.quote(profile) + " && -s " + shlex.quote(state) + " ]]; then",
                "  fit_source=$(" + shlex.join(choose_source) + ")",
                '  case "$fit_source" in',
                "    published) cp -- " + shlex.join([original_fits, fits]) + " ;;",
                "    original) " + shlex.join([*fit_command, "--fit-selected-candidates", original_menu]) + " ;;",
                "    assessment) " + shlex.join([*fit_command, "--fit-selected-candidates", manifest]) + " ;;",
                '    *) echo "Unexpected assessment fit source: $fit_source" >&2; exit 1 ;;',
                "  esac",
                "else",
                f"  echo 'lib{lib_num} RNA: selected ambient endpoint unavailable; reference Brier retained' >&2",
                "  rm -f -- " + shlex.quote(fits),
                "fi",
            ])
        else:
            fits = os.path.join(outdir, f"lib{lib_num}.ambient_candidate_fits.tsv")
            profile = os.path.join(core.get_identity_subdir(args, "atac"), f"lib{lib_num}.ambient_endpoint_profile.tsv")
            state = os.path.join(core.get_identity_subdir(args, "atac"), f"lib{lib_num}.ambient_selected_state.tsv")
            fit_command = ["python3", "-B", core._identity_helper("atac_ambient.py"),
                           "--model", getattr(args, "atac_ambient_model", "three-component"),
                           "--fit-selected-candidates", manifest,
                           "--root", os.path.join(core.get_identity_atac_refresh_root(args), f"lib{lib_num}"),
                           "--identity-root", os.path.abspath(args.identity_reconciliation_root),
                           "--output", fits, "--threads", str(args.identity_assessment_cpus)]
            lines.extend([
                "mkdir -p -- " + shlex.quote(outdir),
                "if " + has_sites + " && [[ -s " + shlex.quote(profile) + " && -s " + shlex.quote(state) + " ]]; then",
                "  " + shlex.join(fit_command),
                "else",
                f"  echo 'lib{lib_num} ATAC: selected ambient endpoint unavailable; reference Brier retained' >&2",
                "  rm -f -- " + shlex.quote(fits),
                "fi",
            ])
        command.extend(["--final-call-axis-expectations", fits,
                        "--final-call-axis-ambient-profile", profile,
                        "--final-call-axis-ambient-state", state])
        lines.extend([
            "mkdir -p -- " + shlex.join([outdir, cache]),
            "if " + " && ".join("[[ -s " + shlex.quote(path) + " ]]" for path in required) + "; then",
            "  axis_command=(" + shlex.join(command) + ")",
            "  if [[ -s " + shlex.quote(prefix + ".pileup_molecules.tsv.gz") + " ]]; then",
            "    axis_command+=(--pileup-molecules " + shlex.quote(prefix + ".pileup_molecules.tsv.gz") + ")",
            "  fi",
            '  "${axis_command[@]}"',
            "else",
            f"  echo 'lib{lib_num} {modality}: site evidence unavailable; all-cell aggregate retains explicit unavailable states' >&2",
            # Old score files must not supply apparently current evidence when
            # the selected input no longer exists.
            "  rm -f -- " + shlex.quote(output),
            "fi",
        ])
    lines.append(shlex.join([*receipt_cmd,"finish",*spec_args]))
    if args.identity_evidence_mode == "rna-atac":
        lines.insert(0, _audited_stage_shell([lib_num], args, "finalized"))
        lines.append(_audited_stage_shell([lib_num], args, "axis", publish=True))
    return core._write_identity_sbatch(
        f"identity_assessment_lib{lib_num}", "\n".join(lines), dep_job_ids,
        cpus=args.identity_assessment_cpus, mem=args.identity_assessment_memory,
        modules=("miniforge/3", "genomics-base/latest", "htslib/1.20", "cellbouncer/dev"),
        commands=("python3", "tetra_score_calls", "tet_contam_estimate"))


def _assessment_figure_root(lib_nums, args):
    figure_root = os.path.abspath(args.reconciliation_figure_root)
    if set(lib_nums) != set(core.ALL_LIBRARIES):
        figure_root = os.path.join(figure_root, "subset_" + "_".join(
            f"lib{value}" for value in sorted(lib_nums)))
    return figure_root


def generate_identity_assessment_aggregate_script(lib_nums, args, dep_job_ids, *, source_handoff=None):
    workers = _identity_validation_workers(lib_nums, args)
    root = os.path.join(os.path.abspath(args.identity_reconciliation_root), "all_cell_axis")
    final_root = os.path.join(os.path.abspath(args.identity_reconciliation_root), "aggregate")
    command = ["python3", "-B", core._identity_helper("final_identity_assessment.py"),
               "aggregate", "--libraries", *[str(value) for value in lib_nums],
               "--ledger-cache", os.path.join(root, "final_assignment_index.sqlite"),
               "--workers", str(workers),
               "--final-root", final_root, "--rna-root", os.path.join(root, "rna"),
               "--output-root", final_root]
    with tempfile.NamedTemporaryFile(mode='w', prefix='assessment_inputs_',suffix='.json',
                                     dir=core.get_script_dir(),delete=False) as file:
        json.dump([_assessment_spec(n,args) for n in lib_nums],file,separators=(",",":"))
        command.extend(["--worker-specs-file",file.name])
    if args.identity_evidence_mode == "rna-atac":
        command.extend(["--atac-root", os.path.join(root, "atac")])
    figure_root = _assessment_figure_root(lib_nums, args)
    command.extend(["--figure-root", figure_root])
    if source_handoff:
        command.extend(["--published-release-handoff", str(source_handoff)])
    validation = ["python3", "-B", "-u", core._identity_helper("validate_identity_reconciliation.py"), "--workers", str(workers),
                  "--libraries", *[str(value) for value in lib_nums],
                  "--demux-root", core.get_demux_mapping_root(),
                  "--metadata-root", core.get_identity_subdir(args, "metadata"),
                  "--candidate-root", core.get_identity_subdir(args, "candidates"),
                  "--nuclear-root", core.get_identity_subdir(args, "nuclear"),
                  "--mt-root", core.get_identity_subdir(args, "mt"),
                  "--atac-root", core.get_identity_subdir(args, "atac") if args.identity_evidence_mode == "rna-atac" else "",
                  "--decisions-root", core.get_identity_subdir(args, "decisions"),
                  "--reports-root", core.get_identity_subdir(args, "reports"),
                  "--evidence-mode", args.identity_evidence_mode,
                  "--final-root", os.path.abspath(args.identity_reconciliation_root),
                  "--figure-root", figure_root,
                  "--output-root", core.get_identity_subdir(args, "validation")]
    body = ('export MPLCONFIGDIR="$TMPDIR/matplotlib"\nmkdir -p "$MPLCONFIGDIR"\n' +
            shlex.join(command) + "\n" +
            shlex.join(validation))
    if args.identity_evidence_mode == "rna-atac":
        body = (_audited_stage_shell(lib_nums, args, "axis") + "\n" + body + "\n" +
                _audited_stage_shell(lib_nums, args, "assessed", publish=True))
    validation_memory = _identity_cohort_memory(lib_nums, minimum_gib=max(12, 8 * workers), full_cohort_gib=64)
    return core._write_identity_sbatch(
        "identity_assessment_aggregate", body, dep_job_ids,
        cpus=workers, mem=max((args.identity_assessment_memory, validation_memory), key=_slurm_memory_kib),
        modules=("miniforge/3", "genomics-base/latest"), commands=("python3",))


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
        "defer_figures": True,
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
module list 2>&1
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
free -h || true
mkdir -p -- {shlex.quote(os.path.join(core.AGGREGATE_ROOT, 'tmp'))}
MPLCONFIGDIR=$(mktemp -d -- {shlex.quote(os.path.join(core.AGGREGATE_ROOT, 'tmp'))}/matplotlib_${{SLURM_JOB_ID:-manual}}.XXXXXX)
export MPLCONFIGDIR
trap 'rm -rf -- "$MPLCONFIGDIR"' EXIT
mkdir -p "$MPLCONFIGDIR"
python3 {shlex.quote(os.path.join(core.SOFTWARE_PLOT, 'ambient_figures.py'))} --spec "{spec_path}"
test -s "{os.path.join(output_root, 'fixed_profile_validation_summary.json')}"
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
    spec = plan["profile_spec"]
    skip_block = "" if force else (
        f'if {core._fit_receipt_command("reuse", spec)}; then echo "Using verified empty-drop profile"; exit 0; fi')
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
exec 9>"{spec['lock']}"
flock -x 9
{skip_block}
fit_key=$({core._fit_receipt_command("key", spec)})
[[ "$fit_key" == "{plan['profile_key']}" ]] || {{ echo "Controlled profile inputs changed after planning" >&2; exit 1; }}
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

{core._fit_receipt_command("seal", spec)} "$fit_key"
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
        spec = core._ambient_arm_fit_spec(lib_num, cond, arm_key, plan=plan)
        command = core.build_contam_command(
            lib_num, cond, assignment_source="demux",
            out_prefix_override=prefix,
            fixed_ambient=fixed_ambient,
            input_overrides=input_overrides)
        skip = "" if force else (
            f'if {core._fit_receipt_command("reuse", spec)}; then echo "Using verified arm '
            f'{arm_spec["arm"]}"; exit 0; fi')
        blocks.append(f'''(
mkdir -p "{os.path.dirname(prefix)}"
exec 9>"{spec['lock']}"
flock -x 9
{skip}
fit_key=$({core._fit_receipt_command("key", spec)})
rm -f {core._ambient_validation_output_cleanup(prefix)} "{spec['receipt']}"
rm -f "{prefix}.geometry_base_endpoint".* "{prefix}.geometry_fallback_endpoint".*
ln -sfn "{plan['demux_prefix']}.counts" "{prefix}.counts"
ln -sfn "{plan['demux_prefix']}.condf" "{prefix}.condf"
ln -sfn "{plan['demux_prefix']}.samples" "{prefix}.samples"
cp -- "{assignments}" "{prefix}.assignments.tmp"
mv -fT -- "{prefix}.assignments.tmp" "{prefix}.assignments"
{command}
{core._fit_receipt_command("seal", spec)} "$fit_key"
)''')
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
{core._fit_receipt_command("verify", plan["profile_spec"])} || {{ echo "Invalid controlled donor profile" >&2; exit 1; }}
{core._ambient_validation_plan_guard_shell(plan)}
{chr(10).join(blocks)}
echo "AMBIENT_SWAP_TEST rescoring complete for {cond['abbrev']} lib{lib_num}"
'''
    core._ambient_write_text(script_path, script, executable=True)
    return script_path


def generate_ambient_swap_aggregate_script(args, cond_list, plans, discovery, arm_job_ids, *, science_only=False, describe=False):
    discovery_id = core.ambient_swap_discovery_id(discovery)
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
        if science_only:
            libraries[-1]["profile_contract"] = plan["profile_spec"]
            libraries[-1]["fit_contracts"] = {
                cond["abbrev"]: {arm["arm"]: core._ambient_arm_fit_spec(lib_num, cond, key, plan=plan)
                                 for key, arm in core.AMBIENT_SWAP_TEST_ARMS.items()} for cond in cond_list}
    spec = {
        "schema_version": "ambient_swap_figure_input_V2",
        "identity_event_path": discovery["event_path"],
        "reconciliation_manifest": discovery["manifest_path"],
        "discovery_id": discovery_id,
        "libraries": libraries,
        "applicability": applicability,
    }
    # The public directory and request ID predate extraction of the numerical
    # worker. Keep their deployed spellings independent of future figure labels.
    names = core.AMBIENT_CONDITION_PATH_NAMES if science_only else core.AMBIENT_CONDITION_SHORT_NAMES
    run_root = core.get_ambient_swap_test_output_root(args, cond_list, discovery_id, names=names)
    output_root = os.path.join(run_root, "identity_reconciliation_figures")
    layout = dict(run_root=run_root, output_root=output_root, condition_short_names={
        condition["abbrev"]: names.get(condition["abbrev"], condition["abbrev"]) for condition in cond_list
    })
    slug = hashlib.sha256(json.dumps(dict(spec, **layout), sort_keys=True).encode("utf-8")).hexdigest()[:10]
    if not science_only:
        spec.update(layout)
    if science_only:
        output = os.path.join(run_root, "identity_evidence_" + slug)
        name = "identity_controlled_numeric_" + slug

        def materialize(arm_job_ids=None):
            spec_path = os.path.join(core.get_script_dir(), f"ambient_swap_test_{slug}.worker.json")
            core._ambient_write_json(spec_path, spec)
            command = ["python3", "-B", core._identity_helper("controlled_ambient_evidence.py"), spec_path, output]
            script = core._write_identity_sbatch(
                name, shlex.join(command), arm_job_ids, cpus=1, mem="8G",
                modules=core.AMBIENT_PYTHON_MODULES, commands=("python3",))
            return {"script": script, "spec": spec_path, "output_root": output}

        if describe:
            return {"spec": spec, "output_root": output, "name": name, "materialize": materialize}
        return materialize(arm_job_ids)

    spec_path = os.path.join(core.get_script_dir(), f"ambient_swap_test_{slug}.worker.json")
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
module list 2>&1
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
free -h || true
mkdir -p -- {shlex.quote(os.path.join(core.AGGREGATE_ROOT, 'tmp'))}
MPLCONFIGDIR=$(mktemp -d -- {shlex.quote(os.path.join(core.AGGREGATE_ROOT, 'tmp'))}/matplotlib_${{SLURM_JOB_ID:-manual}}.XXXXXX)
export MPLCONFIGDIR
trap 'rm -rf -- "$MPLCONFIGDIR"' EXIT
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
python3 {shlex.quote(core._identity_helper('orchestrate_tetraploid_swap.py'))} --_publish-figure-shortcut \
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


def ambient_generate_plot_job_bundle(*, orchestrator_path, mapping_root, aggregate_root, plot_root, numerical_plot_root=None, libraries, r_libraries, conditions, assignment_sources, script_dir, log_dir, upstream_job_ids, partition, library_prefix, demux_subdir, contamination_subdir, deployed_contam_r, r_array_parallelism, plot_formats, reference_condition, identity_ambient_candidate_set, identity_evidence=False, render_reports=True, describe=False):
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

    orchestrator_path = os.path.abspath(orchestrator_path)
    if orchestrator_path == os.path.abspath(core.__file__):
        orchestrator_path = core._identity_helper("orchestrate_tetraploid_swap.py")
    mapping_root = os.path.abspath(mapping_root)
    aggregate_root = os.path.abspath(aggregate_root)
    script_dir = os.path.abspath(script_dir)
    log_dir = os.path.abspath(log_dir)
    plot_root = os.path.abspath(
        plot_root or os.path.join(core.FIGURE_ROOT, "ambient_RNA"))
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
                with core.plan_inputs.open_input(context_path) as handle:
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

    report_rows = []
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
            values = list(map(str,values))
            report_rows.append(dict(zip(manifest_lines[0].split("\t"),values)))
            manifest_lines.append("\t".join(values))
    manifest_text = "\n".join(manifest_lines) + "\n"

    worker_spec = {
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
    }
    if four_arm_mode:
        if numerical_plot_root and os.path.abspath(numerical_plot_root) != plot_root:
            worker_spec["numerical_plot_root"] = os.path.abspath(numerical_plot_root)
        worker_spec["software_bin"] = core.SOFTWARE_BIN
        worker_spec["identity_arm_fit_specs"] = {
            str(library): {
                item["key"]: core._plot_arm_fit_spec(worker_spec,library,item)
                for item in series if item["arm_key"] != "reconciled_replacement"
                or identity_arm_applicability[str(library)]["replacement_arm_eligible"]
            } for library in libraries
        }
    if identity_evidence and not four_arm_mode:
        raise ValueError("Identity evidence requires a four-arm specification")
    n_tasks = len(report_rows)
    if n_tasks == 0:
        raise ValueError("AMBIENT_PLOTS generated no applicable contam.R tasks")
    dispatch = None
    def materialize(*, render_reports=render_reports, script_dir=script_dir):
        nonlocal dispatch
        if dispatch is None:
            os.makedirs(script_dir,exist_ok=True)
            dispatch = tempfile.mkdtemp(prefix="ambient_dispatch_",dir=script_dir)
        return _materialize_plot_bundle(worker_spec,manifest_text,n_tasks,run_token,script_dir=dispatch,
                                        log_dir=log_dir,partition=partition,identity_evidence=identity_evidence,
                                        render_reports=render_reports,deployed_contam_r=deployed_contam_r,
                                        upstream_job_ids=upstream_job_ids,
                                        orchestrator_path=orchestrator_path)
    if describe:
        return dict(worker_spec=worker_spec, report_rows=report_rows, n_r_tasks=n_tasks,
                    plot_root=plot_root, renderer=deployed_contam_r, four_arm=four_arm_mode,
                    numeric_name="ambN_"+run_token, report_name="ambR_"+run_token,
                    aggregate_name="ambP_"+run_token, materialize=materialize)
    return materialize()


def _materialize_plot_bundle(worker_spec, manifest_text, n_tasks, run_token, *, script_dir, log_dir,
                             partition, identity_evidence, render_reports, deployed_contam_r,
                             upstream_job_ids, orchestrator_path):
    plot_root = worker_spec["plot_root"]
    aggregate_root = worker_spec["aggregate_root"]
    formats = worker_spec["plot_formats"]
    validation_format = "pdf" if "pdf" in formats else formats[0]
    four_arm_mode = worker_spec["comparison_mode"] == core.IDENTITY_AMBIENT_SELECTOR
    data_dir = os.path.join(plot_root, "data")
    status_dir = os.path.join(plot_root, "contam_r", "status")
    os.makedirs(log_dir, exist_ok=True)
    manifest_path = os.path.join(script_dir, "contam_r_tasks.tsv")
    worker_spec_path = os.path.join(script_dir, "ambient_plot_worker_spec.json")
    if not os.path.isfile(worker_spec_path):
        core._ambient_write_json(worker_spec_path,worker_spec)

    python_module_lines = "\n".join(
        f"module load {module}" for module in core.AMBIENT_PYTHON_MODULES
    )
    def aggregate_header(job_prefix):
        return f'''#!/bin/bash
#SBATCH --job-name={job_prefix}_{run_token}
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
module list 2>&1
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}}"
free -h || true
'''
    render_receipt = os.path.join(data_dir, "ambient_render_spec.json")
    numeric_script_path = None
    numeric_view = None
    if identity_evidence:
        numeric_view = os.path.join(script_dir, "identity_evidence")
        numeric_script_path = os.path.join(script_dir, f"ambient_numeric_{run_token}.sbatch")
        numeric_script = aggregate_header("ambN") + (
            f"python3 {shlex.quote(os.path.join(core.SOFTWARE_BIN, 'four_arm_evidence.py'))} "
            f"--spec {shlex.quote(worker_spec_path)} "
            f"--numeric-view {shlex.quote(numeric_view)}\n")
        if not os.path.exists(numeric_script_path):
            core._ambient_write_text(numeric_script_path, numeric_script, executable=True)
    bundle = {
        "renderer": os.path.abspath(deployed_contam_r),
        "four_arm": four_arm_mode,
        "numeric_sbatch": numeric_script_path,
        "numeric_view": numeric_view,
        "render_receipt": render_receipt,
        "r_manifest": manifest_path,
        "worker_spec": worker_spec_path,
        "r_sbatch": None,
        "aggregate_sbatch": None,
        "plot_root": plot_root,
        "n_r_tasks": n_tasks,
    }
    if not render_reports:
        return bundle

    # Only an explicit report request publishes plot inputs and array scripts.
    os.makedirs(status_dir,exist_ok=True)
    core._ambient_write_text(manifest_path,manifest_text)
    core._ambient_write_text(os.path.join(data_dir,"contam_r_tasks.tsv"),manifest_text)
    core._ambient_write_json(os.path.join(data_dir,"ambient_plot_worker_spec.json"),worker_spec)
    r_script_path = os.path.join(
        script_dir, f"ambient_plots_{run_token}_contam_r.sbatch")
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
#SBATCH --array=1-{n_tasks}
{r_dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
module purge
module load {core.AMBIENT_R_MODULE}
module list 2>&1
echo "Runtime host: $(hostname)"
echo "SLURM job: ${{SLURM_JOB_ID:-not-set}} array task ${{SLURM_ARRAY_TASK_ID:-not-set}}"
free -h || true

MANIFEST={core._ambient_shell(manifest_path)}
CONTAM_R={core._ambient_shell(os.path.abspath(deployed_contam_r))}
PLOT_ROOT={core._ambient_shell(plot_root)}
STATUS_DIR={core._ambient_shell(status_dir)}
FOUR_ARM_MODE={1 if four_arm_mode else 0}
IDENTITY_EVIDENCE={1 if identity_evidence else 0}

render_id=${{SLURM_ARRAY_JOB_ID:-${{SLURM_JOB_ID:-$$}}}}
render_row() (
index="$1"
row=$(awk -F '\t' -v n="$index" 'NR == n + 1 {{print; exit}}' "$MANIFEST")
if [ -z "$row" ]; then
    echo "No manifest row for array task $index" >&2
    exit 1
fi
IFS=$'\t' read -r library series_key condition assignment_source_key arm arm_key assignment_basis roster_basis candidate_set plan_fingerprint condition_slug primary_prefix compat_prefix demux_prefix output_prefix <<< "$row"
mkdir -p "$STATUS_DIR" "$(dirname "$output_prefix")" "$PLOT_ROOT/.staging"
status_file="$STATUS_DIR/${{condition_slug}}.lib${{library}}.tsv"

contract=(python3 -B {shlex.quote(core._identity_helper("identity_job_contracts.py"))}
          --report-manifest "$MANIFEST" --index "$index" --plot-root "$PLOT_ROOT" --renderer "$CONTAM_R")

write_status() {{
    local state="$1"
    local reason="$2"
    local source="${{3:-}}"
    local tmp="${{status_file}}.tmp.$render_id.$index"
    printf 'library\tcondition\tassignment_source\tseries_key\tstatus\treason\tsource_prefix\tplan_fingerprint\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$library" "$condition" "$assignment_source_key" "$series_key" "$state" "$reason" "$source" "$plan_fingerprint" > "$tmp"
    mv -f "$tmp" "$status_file"
}}

skip_task() {{
    echo "SKIP $condition lib$library: $1"
    if [ "$IDENTITY_EVIDENCE" -eq 1 ]; then
        fail_task "$1" "${{2:-}}"
    fi
    write_status "SKIP" "$1" "${{2:-}}"
    "${{contract[@]}}" --record-skip
    exit 0
}}

fail_task() {{
    echo "FAIL $condition lib$library: $1" >&2
    write_status "FAIL" "$1" "${{2:-}}"
    exit 1
}}

exec 8>"$status_file.lock"
flock -x 8
write_status "RUNNING" "started" ""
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

stage_dir="$PLOT_ROOT/.staging/${{condition_slug}}.lib${{library}}.$render_id.$index"
rm -rf "$stage_dir"
mkdir -p "$stage_dir"
trap 'rm -rf "$stage_dir"' EXIT
"${{contract[@]}}" --begin "$stage_dir/inputs"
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
    publish_tmp="${{output_prefix}}${{suffix}}.tmp.$render_id.$index"
    install -m 0644 "${{stage_prefix}}${{suffix}}" "$publish_tmp"
    mv -f "$publish_tmp" "${{output_prefix}}${{suffix}}"
done
write_status "PASS" "validated" "$source_prefix"
"${{contract[@]}}" --finish "$stage_dir/inputs"
echo "PASS $condition lib$library"
)
if (( $# )); then
    for index in "$@"; do render_row "$index"; done
else
    render_row "${{SLURM_ARRAY_TASK_ID:?missing manifest row index}}"
fi
'''
    if render_reports:
        core._ambient_write_text(r_script_path, r_script, executable=True)

    aggregate_script_path = os.path.join(
        script_dir, f"ambient_plots_{run_token}_aggregate.sbatch")
    aggregate_script = aggregate_header("ambP") + f'''
mkdir -p -- {shlex.quote(os.path.join(core.AGGREGATE_ROOT, 'tmp'))}
MPLCONFIGDIR=$(mktemp -d -- {shlex.quote(os.path.join(core.AGGREGATE_ROOT, 'tmp'))}/matplotlib_${{SLURM_JOB_ID:-manual}}.XXXXXX)
export MPLCONFIGDIR
trap 'rm -rf -- "$MPLCONFIGDIR"' EXIT
mkdir -p "$MPLCONFIGDIR"

python3 {core._ambient_shell(os.path.join(core.SOFTWARE_PLOT, 'ambient_figures.py'))} --spec {core._ambient_shell(worker_spec_path)}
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
    if four_arm_mode:
        verify = ("import sys; sys.path.insert(0,sys.argv[1]); import orchestrate_tetraploid_swap as cb; "
                  "sys.exit(0 if cb._ambient_figures().report_current(sys.argv[2]) else 'Unverified four-arm report generation')")
        # Verify the selected immutable generation, independent of the public report pointer.
        start = aggregate_script.index("test -s ",aggregate_script.index(" --spec "))
        end = aggregate_script.index("echo \"AMBIENT_PLOTS aggregate outputs validated",start)
        aggregate_script = (aggregate_script[:start] + shlex.join(
            ["python3","-B","-c",verify,core.SOFTWARE_BIN,worker_spec_path]) + "\n" + aggregate_script[end:])
    else:
        contract = shlex.join(["python3","-B",core._identity_helper("identity_job_contracts.py"),
                    "--legacy-render",worker_spec_path,manifest_path,os.path.join(core.SOFTWARE_PLOT,"ambient_figures.py")])
        target = "python3 " + core._ambient_shell(os.path.join(core.SOFTWARE_PLOT,"ambient_figures.py"))
        aggregate_script = aggregate_script.replace(target, "exec 8>" + shlex.quote(os.path.join(data_dir,"legacy_render.lock")) +
            "\nflock -x 8\n"+contract+' --begin "$MPLCONFIGDIR/inputs"\n'+target,1)
        aggregate_script += contract + ' --finish "$MPLCONFIGDIR/inputs"\n'
    if render_reports:
        core._ambient_write_text(aggregate_script_path, aggregate_script, executable=True)

    return dict(bundle,r_sbatch=r_script_path,aggregate_sbatch=aggregate_script_path)


def _asatac_script(root, config, stage, commands, imports, dependencies, array, native, hal, hal_stats, script_name, dependency_kind):
    """Compatibility entry; ASATAC owns its job template."""
    return core._load_asatac_backend()._asatac_script(root, config, stage, commands, imports, dependencies, array, native, hal, hal_stats, script_name, dependency_kind)
