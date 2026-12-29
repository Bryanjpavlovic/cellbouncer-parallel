#!/usr/bin/env python3
"""Standalone experimental joint RNA/ATAC doublet orchestration.

Run directly with the same options as orchestrate_tetraploid_swap.py. Keep the
matching scripts/, plot/ and Run_Parameters/ files together; installation places
scripts in bin/ beside plot/ and Run_Parameters/. Shared scheduling and current
workflow helpers have one owner so configured roots never diverge between entry
points.
"""
import argparse
import sys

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



# These names also support previously rendered worker callbacks.
_RUNTIME_FUNCTIONS = (
    '_joint_doublet_runtime_block',
    '_joint_doublet_task_records',
    '_joint_doublet_write_task_manifest',
    '_joint_doublet_task_loader',
    '_joint_doublet_array_header',
    '_joint_doublet_write_script',
    '_joint_doublet_render_scripts',
    '_joint_doublet_submit',
    '_joint_doublet_read_task_manifest',
    '_joint_doublet_job_record_path',
    '_joint_doublet_valid_job_id',
    '_joint_doublet_resolve_job_ids',
    '_joint_doublet_write_job_record',
    '_joint_doublet_elapsed_seconds',
    '_joint_doublet_sacct_states',
    '_joint_doublet_squeue_tasks',
    '_joint_doublet_job_active',
    '_joint_doublet_existing_records',
    '_joint_doublet_status',
    '_joint_doublet_trim',
    '_joint_doublet_partial_worker',
    '_joint_doublet_partial_submit',
    '_joint_doublet_analysis_paths',
    '_joint_doublet_analysis_validate_inputs',
    '_joint_doublet_analysis_worker',
    '_joint_doublet_analysis_submit',
    '_joint_doublet_scheduler_resource_errors',
    '_joint_doublet_model_parameter_errors',
    '_joint_doublet_option_errors',
    '_joint_doublet_validation_action',
    'run_joint_doublet',
)


def __getattr__(name):
    if name not in _RUNTIME_FUNCTIONS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

    def invoke(*args, **kwargs):
        import joint_doublet_runtime
        return getattr(joint_doublet_runtime, name)(*args, **kwargs)

    invoke.__name__ = name
    invoke.__qualname__ = name
    globals()[name] = invoke
    return invoke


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
    joint_group.add_argument("--joint-doublet-repair-max-concurrent", type=int, help=argparse.SUPPRESS)
    joint_group.add_argument("--joint-doublet-score-max-concurrent", type=int, help=argparse.SUPPRESS)
    joint_group.add_argument("--joint-doublet-validation-worker-cpus", type=int, default=core._run_default('joint_doublet_validation_worker_cpus'))
    joint_group.add_argument("--joint-doublet-validation-worker-memory", default=core._run_default('joint_doublet_validation_worker_memory'))
    joint_group.add_argument("--joint-doublet-validation-max-concurrent", type=int, help=argparse.SUPPRESS)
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


import orchestrate_tetraploid_swap as core


def main():
    # Explicit --stage remains supported for generated worker re-entry.
    if not any(value == "--stage" or value.startswith("--stage=")
               for value in sys.argv[1:]):
        sys.argv[1:1] = ["--stage", JOINT_DOUBLET_STAGE]
    return core.main()


if __name__ == "__main__":
    sys.exit(main())
