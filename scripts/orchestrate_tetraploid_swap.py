#!/usr/bin/env python3
"""Generate and submit the production Tet2025 CellBouncer SLURM workflow.

The working scientific execution graph is retained for demultiplexing,
contamination estimation, ploidy/refinement, post-hoc audit,
identity reconciliation, and mitochondrial analysis.  The production mapping
and analysis namespaces are separate: mapped libraries live below
``rna3/mapping_output`` and analysis products live below the canonical all-40
RNA analysis root.  An alternate mapped-library tree can be selected with
``--mapping-input-root``.  Pair it with ``--analysis-output-root`` to place the
complete generated analysis namespace outside both the selected mapping tree
and the production mapping tree.

``PLOTS`` regenerates the pipeline's images from completed phase outputs. The
same renderer runs at the end of scientific production. The historical
``AMBIENT_PLOTS`` spelling also requests its descriptive contamination tables.

``AMBIENT_VALIDATE`` performs the production identity/ambient control.  For
each library with an applied reconciliation, it fits one deterministic
empty-droplet profile from the applied production roster, freezes that profile,
and rescales the original and reconciled assignments against it.  This isolates
the assignment effect without the discarded presence-screen experiment or
profile-refitting confounding.

``AMBIENT_SWAP_TEST`` discovers supported unexpected identity populations from
the validated reconciliation event table.  It selects exact-identity events
that already cleared the event-mass, biological-admissibility, occupancy, and
evidence policy.  It then independently requires QC-passing NN tetraploid
support for every diploid-to-heterotypic proposal and reapplies the event-mass
floor after cell-level eligibility filtering.  Eligible assignments are
evaluated with both a shared frozen empty-drop profile (G/H) and independently
fitted profiles (J/K).  ``identity_reconciliation_figures.py`` owns all
analysis and figures, including combined and per-identity views.  Candidate-
level views do not multiply estimator jobs by event count, and no donor or
library candidate list is hard-coded or supplied manually.

``GEX_AMBIENT`` reuses completed per-cell contamination estimates to infer an
ambient gene-expression profile with CellBouncer's ``ambient_rna_gex`` path.
It can consume an explicit cluster file, reuse a cluster column in the H5AD
configured for ``PLOIDY_NN``, or create RNA-only numbered Leiden nuisance
clusters directly from every barcode in each library's raw filtered MEX.
Automatic clustering uses a permissive anchor-and-transfer design rather than
the production QC exclusion mask.  The C++ fit receives an exact cohort-subset
MEX containing only cells with expression, clusters, and valid contamination
rates.  Versioned gene-distribution summaries test whether ambient RNA is
concentrated in a few genes or broadly distributed.

``JOINT_DOUBLET`` resumes after ATAC demultiplexing.  It fans out all selected
libraries to build a canonical 16-bp-barcode ledger, independently score the
same K=1/K=2 hypotheses from RNA and ATAC SNP observations, add expression and
chromatin occupancy evidence for genotype-equivalent doublets, calibrate only
on Library 25, and gather one ranked ledger.  Reconciled identity remains
frozen and missing ATAC evidence remains missing rather than becoming a
singlet call.  The same stage is also the sole management entrypoint for an
existing run: STATUS audits per-library score completion, TRIM cancels only
explicitly selected short or pending array tasks, and PARTIAL_GATHER submits a
paired-library aggregate that waits for Library 25 and never reads an active
score file.  ANALYZE performs one streaming pass over an existing completed
gather and writes post-gather ambiguity, modality-conflict, evidence-status,
ploidy/occupancy-stratified, and compact review outputs.  It does not reread a
BAM or fragment file and does not convert discovery percentiles into calls.

``ATAC_REFRESH`` refreshes primary ATAC demux, physical-fragment ambient DNA,
and the existing RNA+ATAC reconciliation in one resumable submission. It reuses
RNA evidence and publishes only after successful finalization/validation when
``--atac-refresh-publish`` is selected.

``CLEANUP_RESULTS`` is a standalone maintenance stage for the entire pipeline.
It keeps the newest completed result for each versioned aggregate workflow,
keeps the newest valid per-library generated profile/result generation, removes
stale figures from the retained plot tree, and retains only the newest log and
generated-script attempt for each logical job.  Canonical in-place products and
shared inputs (CONDF, condition indexes, reconciliation decisions, posthoc,
hybrid, ploidy, tetra-refine, mitochondrial outputs, and migration journals)
are never cleanup targets.

The default condition is the current focused production candidate,
``IND_CK_RF_SX0_GATED_RFREE_PFIT``.  Every historical condition remains
explicitly selectable through ``--conditions`` or the named condition sets.
Dry-run generation remains the default; pass ``--submit`` to launch jobs.

When CONDF or DEMUX has pending work, the default managed-daemon lifecycle
creates run-scoped main/HET/species shared-memory segments on the configured
daemon nodes, gates consumers on an atomic readiness marker, and releases only
those run-owned segments after every consumer settles.  Use
``--no-manage-vcf-daemons`` only for the historical externally managed mode.
"""

# Legacy revision prose intentionally removed.  Source history remains in git;
# this file documents the current production contract only.

import argparse
import atexit
import csv
from functools import lru_cache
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

if __name__ == "__main__" and "--replay-only" in sys.argv[1:]:
    from identity_replay_only import main as replay_main
    replay_main(sys.argv[1:])
    raise SystemExit(0)
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

if __name__ == "__main__" and sys.argv[1:2] == ["--identity-chain-status"]:
    from identity_chain_timing import report
    if len(sys.argv) != 3:
        sys.exit("Usage: orchestrate_tetraploid_swap.py --identity-chain-status ATTEMPT_DIRECTORY")
    try:
        report(sys.argv[2])
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Identity chain accounting unavailable: {exc}")
    sys.exit(0)

# Project values and run defaults come from the selected complete JSON profile.
_PROJECT_PARAMETER_TYPES = {'AMBIENT_R_MODULE': 'str', 'AMBIENT_PYTHON_MODULES': 'tuple', 'AMBIENT_DEPLOYED_CONTAM_R': 'str', 'PROJECT_ROOT': 'str', 'SOFTWARE_BIN': 'str', 'TET_MITO_BIN': 'str', 'SOFTWARE_PLOT': 'str', 'NOMITO_PANEL_DIR': 'str', 'PLOIDY_MODEL_ROOT': 'str', 'PLOIDY_NN_H5AD': 'str', 'PLOIDY_NN_MODULE': 'str', 'DEFAULT_JOINT_DOUBLET_ATAC_VCF': 'str', 'LIB_PREFIX': 'str', 'DEMUX_SUBDIR': 'str', 'SHARED_VCF': 'dict', 'SLURM_PARTITION': 'str', 'SLURM_TIME': 'str', 'DAEMON_NODELIST': 'str', 'MANAGE_VCF_DAEMONS': 'bool', 'VCF_DAEMON_MEM_GB': 'int', 'VCF_DAEMON_CREATE_WAIT_SECONDS': 'int', 'VCF_DAEMON_CLEANUP_WAIT_SECONDS': 'int', 'MODULES': 'list', 'ALL_LIBRARIES': 'list', 'LIB_INFO': 'dict', 'ASATAC_DARNU_WORKER': 'str', 'AMBIENT_SPECIES_RULES': 'list', 'AMBIENT_SPECIES_LABELS': 'list', 'AMBIENT_SPECIES_MIXTURES': 'dict', 'ATAC_LIB_PREFIX': 'str', 'SBATCH_RESOURCES': 'dict'}
_NULLABLE_RUN_DEFAULTS = frozenset(('_ambient_plots_worker', '_asatac_submit_fit', '_cleanup_results_worker', '_gex_ambient_summary_worker', '_gex_auto_cluster_worker', '_gex_cluster_intersection_worker', '_identity_final_evidence_worker', '_publish_figure_shortcut', 'allowed_identities', 'ambient_plot_label', 'ambient_reference_condition', 'asatac_config', 'asatac_output_root', 'atac_ambient_source_file', 'atac_barcode_map', 'atac_barcode_whitelist', 'atac_demux_main_vcf', 'atac_demux_rna_barcode_root', 'atac_het_panel', 'atac_panel', 'atac_refresh_nodelist', 'atac_refresh_output_root', 'conditions', 'demux_output_root', 'gex_clusters_template', 'gex_marker_genes', 'identity_atac_bam_template', 'identity_candidate_axis_event_id', 'identity_candidate_axis_output_root', 'identity_candidate_axis_proposal', 'identity_candidate_axis_v6_3_root', 'identity_review_input', 'identity_probability_resamples', 'identity_probability_seed', 'identity_score_ambient_condition', 'identity_score_output_root', 'joint_doublet_analysis_output_root', 'joint_doublet_atac_score_job_id', 'joint_doublet_frozen_comparisons', 'joint_doublet_frozen_spec', 'joint_doublet_gather_job_id', 'joint_doublet_output_root', 'joint_doublet_partial_output_root', 'joint_doublet_repair_plan', 'joint_doublet_rna_score_job_id', 'joint_doublet_source_output_root', 'joint_doublet_targeted_input_manifest', 'joint_doublet_temp_root', 'joint_doublet_validation_root', 'libraries', 'mt_ambient_profile_template', 'mt_ambient_qc_max', 'mt_bam_template', 'mt_empty_barcodes_template', 'mt_mask_bed', 'mt_pooled_rho', 'mt_population_prefix', 'mt_rho_reference', 'mt_rna_ambient_condition', 'mt_rna_ambient_max', 'mt_site_calibration', 'mt_site_calibration_stratum_template', 'rna_barcode_whitelist', 'stage'))
_NULLABLE_RUN_DEFAULTS |= {"atac_demux_atac_root", "identity_atac_root", "identity_copy_controls", "replay_from_saved_receipt"}
_EMPTY_LIST_RUN_DEFAULTS = frozenset(('demux_thread_override', 'joint_doublet_heldout_libraries', 'joint_doublet_regression_libraries', 'resume_failed_demux_libraries'))


_FULL_RECONCILIATION_STAGES = (
    "CONDF", "DEMUX", "CONTAM", "PLOIDY_NN", "TETRA_REFINE", "POSTHOC",
    "IDENTITY_RECONCILIATION", "DROPLET_EVIDENCE", "PLOTS",
)
_FULL_RECONCILIATION_RESOURCES = dict(
    atac_refresh_extract_threads=4, atac_refresh_fit_cpus=8,
    identity_assessment_cpus=4,
)
_LEGACY_ARRAY_LIMITS = ('atac_refresh_max_concurrent', 'identity_assessment_max_concurrent',
                        'joint_doublet_repair_max_concurrent', 'joint_doublet_score_max_concurrent',
                        'joint_doublet_validation_max_concurrent')


def _full_run_profile(profile, existing):
    """Tune a fresh profile or validate an already frozen production profile."""
    project = profile['project']
    if sorted(project['ALL_LIBRARIES']) != list(range(1, 41)):
        raise ValueError('the full reconciliation run requires libraries 1 through 40')
    resources = project['SBATCH_RESOURCES']['generate_demux_script']
    if existing:
        if (project['SLURM_PARTITION'] != 'foreground_b' or resources['memory'] == '1000G'
                or any(profile['defaults'].get(k) != v for k, v in _FULL_RECONCILIATION_RESOURCES.items())):
            raise ValueError('existing run_parameters.json differs from the production resource settings')
        return
    project['SLURM_PARTITION'] = 'foreground_b'
    if resources['memory'] == '1000G':
        resources['memory'] = '960G'
    profile['defaults'].update(_FULL_RECONCILIATION_RESOURCES)
    # Old templates may still carry these compatibility fields.
    profile['defaults'].update(dict.fromkeys(_LEGACY_ARRAY_LIMITS, 0))


def _bind_interindividual_union(profile, selected, snapshot, existing):
    """Verify original panel parents and freeze one BCF for every nuclear donor comparison."""
    frozen = profile.get("interindividual_union")
    if frozen is None and snapshot is None:
        if selected:
            raise ValueError("--interindividual-panel requires --full-reconciliation-run or its frozen profile")
        return
    if frozen is not None and (not isinstance(frozen, dict)
                               or set(frozen) != {"path", "receipt_sha256"}):
        raise ValueError("invalid interindividual_union in the run profile")
    if snapshot is not None:
        has_profile = snapshot.exists()
        if ((not has_profile and (snapshot.parent / "analysis").exists())
                or (frozen is None and (existing or has_profile))):
            raise ValueError("existing run has no frozen interindividual SNP union; use a fresh run directory")
    name = selected or (frozen and frozen["path"])
    if not name or not Path(name).is_absolute():
        raise ValueError("select the certified RNA + ATAC SNP union with --interindividual-panel /absolute/path/interindividual_union.bcf")
    panel = str(Path(name).resolve())
    if frozen and panel != frozen["path"]:
        raise ValueError("cannot change the interindividual SNP union of a frozen run")
    from build_interindividual_union import validate_union
    project = profile["project"]
    rna = Path(project["NOMITO_PANEL_DIR"]) / "tet.vars.downsampled_20M.bcf"
    atac = Path(project["DEFAULT_JOINT_DOUBLET_ATAC_VCF"])
    first_binding = frozen is None or (snapshot is not None and not existing)
    receipt = validate_union(Path(panel), rna=rna, atac=atac, verify_source_files=first_binding)
    digest = hashlib.sha256(json.dumps(receipt, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    record = {"path": panel, "receipt_sha256": digest}
    if frozen is not None and frozen != record:
        raise ValueError("interindividual SNP union receipt changed since this run was created")
    profile["interindividual_union"] = record
    for name in ("atac_panel", "atac_demux_main_vcf"):
        if frozen is not None and profile["defaults"].get(name) != panel:
            raise ValueError(f"frozen profile {name} disagrees with the interindividual SNP union")
        profile["defaults"][name] = panel


def _publish_full_run_profile(path, profile):
    """Publish a complete immutable profile even if two planners start together."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    def matches_existing():
        stored = json.loads(path.read_text())
        # An older copy of the same profile can differ only in unused array limits.
        if isinstance(stored, dict) and isinstance(stored.get('defaults'), dict):
            for key in _LEGACY_ARRAY_LIMITS:
                if key in profile['defaults']:
                    stored['defaults'][key] = profile['defaults'][key]
        return stored == profile

    if path.is_file():
        if not matches_existing():
            raise ValueError(f'run parameters differ from the existing file: {path}')
        return
    with tempfile.NamedTemporaryFile('w', dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            json.dump(profile, handle, indent=2, sort_keys=True)
            handle.write('\n')
            handle.flush()
            try:
                os.link(temporary, path)
            except FileExistsError:
                if not matches_existing():
                    raise ValueError(f'concurrent launch selected a different profile: {path}')
        finally:
            temporary.unlink(missing_ok=True)


def _load_run_parameters():
    # The selector must use the exact same profile before and after parser
    # construction. Existing CLI abbreviations remain supported; the new
    # bootstrap option itself must be spelled in full.
    for token in sys.argv[1:]:
        option = token.partition('=')[0]
        if (option.startswith('--ru') and option != '--run-parameters'
                and '--run-parameters'.startswith(option)):
            raise SystemExit('ERROR: spell --run-parameters in full; this option does not accept abbreviations')
    selector = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    selector.add_argument('--run-parameters')
    selector.add_argument('--full-reconciliation-run')
    selector.add_argument('--interindividual-panel')
    selected, _ = selector.parse_known_args()
    requested = selected.run_parameters or os.environ.get('CELLBOUNCER_RUN_PARAMETERS')
    snapshot = None
    if selected.full_reconciliation_run is not None:
        directory = Path(selected.full_reconciliation_run)
        if not directory.is_absolute():
            selector.error('--full-reconciliation-run requires an absolute run directory')
        snapshot = directory.resolve() / 'run_parameters.json'
        if snapshot.is_symlink():
            selector.error(f'the full-run profile must be a private regular file: {snapshot}')
        if snapshot.is_file():
            requested = selected.run_parameters or str(snapshot)
        else:
            # A worker from an unrelated run may have exported its own profile.
            # A fresh full run uses the installation unless explicitly overridden.
            requested = selected.run_parameters
    source_default = os.path.abspath(os.path.join(
        os.path.dirname(__file__), '..', 'Run_Parameters', 'tetraploid_defaults.json'))
    installed_default = '/nvme/software/packages/cellbouncer/dev/Run_Parameters/tetraploid_defaults.json'
    path = os.path.abspath(requested) if requested else (
        source_default if os.path.isfile(source_default) else installed_default)

    try:
        from run_parameters import read_parameter_file, expand_run_profile
        profile = expand_run_profile(read_parameter_file(path), Path(path).parent)
        required_sections = {'schema_version', 'project', 'defaults'}
        if (not isinstance(profile, dict) or not required_sections.issubset(profile)
                or set(profile) - required_sections - {'interindividual_union'}):
            raise ValueError('expected schema_version, project, defaults and optionally interindividual_union')
        if type(profile['schema_version']) is not int or profile['schema_version'] != 1:
            raise ValueError('schema_version must be 1')
        if not isinstance(profile['project'], dict) or not isinstance(profile['defaults'], dict):
            raise ValueError('project and defaults must be JSON objects')
        missing = set(_PROJECT_PARAMETER_TYPES) - set(profile['project'])
        unknown = set(profile['project']) - set(_PROJECT_PARAMETER_TYPES)
        if missing or unknown:
            raise ValueError(f'project keys: missing={sorted(missing)}, unknown={sorted(unknown)}')
        for key, kind in _PROJECT_PARAMETER_TYPES.items():
            value = profile['project'][key]
            expected = {'str': str, 'int': int, 'bool': bool, 'list': list,
                        'tuple': list, 'dict': dict}[kind]
            if type(value) is not expected:
                raise ValueError(f'project.{key} must be {expected.__name__}')
        for key in ('MODULES', 'AMBIENT_PYTHON_MODULES'):
            if not all(isinstance(value, str) for value in profile['project'][key]):
                raise ValueError(f'project.{key} must contain strings')
        libraries = profile['project']['ALL_LIBRARIES']
        if (not libraries or any(type(value) is not int or value < 1 for value in libraries)
                or len(libraries) != len(set(libraries))):
            raise ValueError('project.ALL_LIBRARIES must contain unique positive integers')
        for key, record in profile['project']['LIB_INFO'].items():
            if not str(key).isdigit() or str(int(key)) != key or int(key) < 1:
                raise ValueError(f'invalid project.LIB_INFO library key: {key!r}')
            if not isinstance(record, dict) or set(record) != {'batch', 'lib_type', 'tets', 'dips'}:
                raise ValueError(f'project.LIB_INFO.{key} requires batch, lib_type, tets, dips')
            if (not isinstance(record['lib_type'], str) or
                    any(type(record[field]) is not int or record[field] < 0
                        for field in ('batch', 'tets', 'dips'))):
                raise ValueError(f'invalid project.LIB_INFO.{key} field type or value')
        labels = profile['project']['AMBIENT_SPECIES_LABELS']
        if (not labels or any(not isinstance(label, str) or not label for label in labels)
                or len(labels) != len(set(labels))):
            raise ValueError('project.AMBIENT_SPECIES_LABELS must contain unique nonempty strings')
        rules = profile['project']['AMBIENT_SPECIES_RULES']
        for rule in rules:
            if (not isinstance(rule, dict) or not {'prefix', 'species'}.issubset(rule)
                    or set(rule) - {'prefix', 'species', 'digits_only'}
                    or not isinstance(rule['prefix'], str) or not rule['prefix']
                    or not isinstance(rule['species'], str) or rule['species'] not in labels
                    or ('digits_only' in rule and type(rule['digits_only']) is not bool)):
                raise ValueError('invalid project.AMBIENT_SPECIES_RULES entry')
        for label, components in profile['project']['AMBIENT_SPECIES_MIXTURES'].items():
            if label not in labels or not isinstance(components, list) or not components:
                raise ValueError('invalid project.AMBIENT_SPECIES_MIXTURES label or components')
            for component in components:
                if (not isinstance(component, list) or len(component) != 2
                        or not isinstance(component[0], str) or component[0] not in labels
                        or type(component[1]) not in (int, float)
                        or not math.isfinite(component[1]) or component[1] < 0):
                    raise ValueError('invalid project.AMBIENT_SPECIES_MIXTURES component')
            if (len({item[0] for item in components}) != len(components)
                    or not math.isclose(sum(item[1] for item in components), 1.0,
                                        rel_tol=1e-12, abs_tol=1e-12)):
                raise ValueError('project.AMBIENT_SPECIES_MIXTURES needs unique targets and weights summing to one')
        if not profile['project']['ATAC_LIB_PREFIX']:
            raise ValueError('project.ATAC_LIB_PREFIX must not be empty')
        resources = profile['project']['SBATCH_RESOURCES']
        resource_fields = {'generate_vcf_daemon_holder_script': ['cpus'], 'generate_vcf_daemon_cleanup_script': ['cpus', 'memory'], 'generate_condf_script': ['memory'], 'generate_demux_script': ['memory'], 'generate_empty_drops_script': ['cpus', 'memory'], 'generate_contam_script': ['cpus', 'memory'], 'generate_ploidy_nn_script': ['cpus', 'memory'], 'generate_tetra_refine_script': ['cpus', 'memory'], 'generate_posthoc_script': ['cpus', 'memory'], 'generate_posthoc_summary_script': ['cpus', 'memory'], 'generate_unexpected_component_nn_script': ['cpus', 'memory'], 'generate_unexpected_component_nn_aggregate_script': ['cpus', 'memory'], 'generate_posthoc_aggregate_script': ['cpus', 'memory'], 'generate_ambient_validation_profile_script': ['cpus', 'memory'], 'generate_ambient_validation_fixed_script': ['cpus', 'memory'], 'generate_ambient_validation_aggregate_script': ['cpus', 'memory'], 'generate_ambient_swap_profile_script': ['cpus', 'memory'], 'generate_ambient_swap_arm_script': ['cpus', 'memory'], 'generate_ambient_swap_aggregate_script': ['cpus', 'memory'], 'generate_cleanup_results_script': ['cpus', 'memory'], 'generate_gex_auto_cluster_script': ['cpus', 'memory'], 'generate_gex_ambient_summary_script': ['cpus', 'memory'], 'ambient_generate_plot_job_bundle.r_array': ['cpus', 'memory'], 'ambient_generate_plot_job_bundle.aggregate': ['cpus', 'memory']}
        if set(resources) != set(resource_fields):
            raise ValueError('project.SBATCH_RESOURCES requires the declared template names')
        for template, fields in resource_fields.items():
            record = resources[template]
            if not isinstance(record, dict) or set(record) != set(fields):
                raise ValueError(f'project.SBATCH_RESOURCES.{template} requires {fields}')
            if 'cpus' in record and (type(record['cpus']) is not int or record['cpus'] < 1):
                raise ValueError(f'project.SBATCH_RESOURCES.{template}.cpus must be a positive integer')
            if 'memory' in record and (not isinstance(record['memory'], str) or
                    re.fullmatch(r'[1-9][0-9]*[KMGT]?', record['memory']) is None):
                raise ValueError(f'project.SBATCH_RESOURCES.{template}.memory must be a positive SLURM memory token, e.g. 32G')
        segments = profile['project']['SHARED_VCF']
        if (set(segments) != {'interindiv_20M', 'interindiv_het_10M', 'species_20M'}
                or not all(isinstance(value, str) for value in segments.values())):
            raise ValueError('project.SHARED_VCF must define the three string segment names')
        existing = snapshot is not None and Path(path).resolve() == snapshot
        _bind_interindividual_union(profile, selected.interindividual_panel, snapshot, existing)
        if snapshot is not None:
            _full_run_profile(profile, existing=existing)
            path = str(snapshot)
    except (ImportError, OSError, ValueError, TypeError) as exc:
        raise SystemExit(f'ERROR: run parameters {path}: {exc}') from exc
    os.environ['CELLBOUNCER_RUN_PARAMETERS'] = path
    return path, profile, (snapshot.parent if snapshot is not None else None)


RUN_PARAMETERS_PATH, _RUN_PARAMETERS, _FULL_RECONCILIATION_DIR = _load_run_parameters()


def _project_default(name):
    value = _RUN_PARAMETERS['project'][name]
    if name == 'LIB_INFO':
        return {int(key): dict(record) for key, record in value.items()}
    if _PROJECT_PARAMETER_TYPES[name] == 'tuple':
        return tuple(value)
    if isinstance(value, (dict, list)):
        return json.loads(json.dumps(value))
    return value


def _run_default(name):
    if name not in _RUN_PARAMETERS['defaults']:
        raise SystemExit(
            f'ERROR: run parameters {RUN_PARAMETERS_PATH}: missing defaults.{name}; '
            'use a complete profile based on tetraploid_defaults.json')
    value = _RUN_PARAMETERS['defaults'][name]
    return json.loads(json.dumps(value)) if isinstance(value, (dict, list)) else value


def _apply_explicit_run_overrides(parser):
    """Let explicit append options and mutually exclusive flags replace defaults."""
    explicit = set()
    for token in sys.argv[1:]:
        if token == '--':
            break
        if not token.startswith('-'):
            continue
        option = token.partition('=')[0]
        action = parser._option_string_actions.get(option)
        if action is None and parser.allow_abbrev and option.startswith('--'):
            matches = {candidate for spelling, candidate in parser._option_string_actions.items()
                       if spelling.startswith(option)}
            if len(matches) == 1:
                action = next(iter(matches))
        if action is not None:
            explicit.add(action)
    overrides = {}
    for action in explicit:
        if isinstance(action, argparse._AppendAction):
            overrides[action.dest] = []
    for group in parser._mutually_exclusive_groups:
        selected = [action for action in group._group_actions if action in explicit]
        for action in selected:
            for other in group._group_actions:
                if other is action or other.dest == action.dest:
                    continue
                if isinstance(other, argparse._StoreTrueAction):
                    overrides[other.dest] = False
                elif isinstance(other, argparse._StoreFalseAction):
                    overrides[other.dest] = True
        # argparse checks mutually exclusive CLI tokens itself. Also reject
        # contradictory defaults when no explicit flag resolves the selection.
        if not selected and len({a.dest for a in group._group_actions}) > 1:
            enabled = [action for action in group._group_actions
                       if isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction))
                       and parser.get_default(action.dest) is action.const]
            if len(enabled) > 1:
                parser.error('mutually exclusive run-parameter defaults: ' +
                             ', '.join(action.dest for action in enabled))
    parser.set_defaults(**overrides)


def _configure_run_defaults(parser):
    """Validate every configured parser default before explicit CLI overrides."""
    parser.add_argument(
        '--run-parameters', default=RUN_PARAMETERS_PATH, metavar='JSON',
        help='Complete run-default profile; explicit command-line options take precedence')
    actions = {}
    for action in parser._actions:
        actions.setdefault(action.dest, action)
    values = {}
    for name, value in _RUN_PARAMETERS['defaults'].items():
        action = actions.get(name)
        if action is None or name in {'help', 'run_parameters', 'full_reconciliation_run'}:
            parser.error(f'unknown run-parameter default: {name}')
        try:
            if isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction)):
                if type(value) is not bool:
                    raise ValueError('must be a JSON boolean')
                values[name] = value
                continue
            if value is None:
                if name not in _NULLABLE_RUN_DEFAULTS:
                    raise ValueError('may not be null')
                values[name] = None
                continue
            is_sequence = action.nargs in ('+', '*') or isinstance(action.nargs, int)
            is_append = isinstance(action, argparse._AppendAction)
            if is_sequence or is_append:
                if not isinstance(value, list):
                    raise ValueError('must be a JSON array')
                if action.nargs == '+' and not value and name not in _EMPTY_LIST_RUN_DEFAULTS:
                    raise ValueError('must be a nonempty JSON array')
                if isinstance(action.nargs, int) and len(value) != action.nargs:
                    raise ValueError(f'must contain {action.nargs} values')
                items = value
            else:
                items = [value]
            converted = []
            for item in items:
                if action.type is int:
                    if type(item) is not int:
                        raise ValueError('must contain integers' if is_sequence else 'must be an integer')
                    parsed = item
                elif action.type is float:
                    if type(item) not in (int, float) or not math.isfinite(item):
                        raise ValueError('must be a finite number')
                    parsed = float(item)
                elif action.type is None or action.type is str:
                    if not isinstance(item, str):
                        raise ValueError('must contain strings' if is_sequence or is_append else 'must be a string')
                    parsed = item
                else:
                    if type(item) not in (str, int, float):
                        raise ValueError('must be a string or number accepted by the option')
                    parsed = action.type(item)
                if action.choices is not None and parsed not in action.choices:
                    raise ValueError(f'{parsed!r} is not in {list(action.choices)!r}')
                converted.append(parsed)
            values[name] = converted if is_sequence or is_append else converted[0]
        except (ValueError, TypeError, argparse.ArgumentTypeError) as exc:
            parser.error(f'run-parameter defaults.{name}: {exc}')
    parser.set_defaults(**values)
    _apply_explicit_run_overrides(parser)


# A single live module owns mutable runtime roots for every entry point.
if __name__ == "__main__":
    sys.modules["orchestrate_tetraploid_swap"] = sys.modules[__name__]
import legacy_orchestrator as legacy
import orchestrate_doublet as doublet

# AMBIENT_PLOTS uses only standard-library imports during orchestration.  The
# numerical plotting stack is loaded inside its compute-node worker.
AMBIENT_PLOT_DEFAULT_CONDITION = "IND_CK_RF_SX0_GATED_RFREE_PFIT"
ORCHESTRATOR_RELEASE = "2026-11-28-final-evidence-recovery-v2"
CANDIDATE_AXIS_STAGE = "IDENTITY_CANDIDATE_AXIS"
JOINT_DOUBLET_STAGE = doublet.JOINT_DOUBLET_STAGE
JOINT_DOUBLET_ACTIONS = doublet.JOINT_DOUBLET_ACTIONS
IDENTITY_READINESS_STAGE = "IDENTITY_RECONCILIATION_READINESS"
IDENTITY_FILL_MISSING_STAGE = "IDENTITY_RECONCILIATION_FILL_MISSING"
CANDIDATE_AXIS_MIN_EVIDENCE = 10
CANDIDATE_AXIS_MIN_EVIDENCE_SOURCE = (
    "AUDITED_TETRA_SCORE_CALLS_V3_DEFAULT_10"
)
# Existing numerical publications use this spelling in their directory and request ID.
AMBIENT_CONDITION_PATH_NAMES = {
    "IND_CK_RF_SX0_GATED_RFREE_PFIT": "CK_SX0_GATED",
}
AMBIENT_CONDITION_SHORT_NAMES = dict(AMBIENT_CONDITION_PATH_NAMES)
AMBIENT_PLOT_DIRNAME = "ambient_RNA"
AMBIENT_CONTAMINATION_SUBDIR = "contamination"
AMBIENT_R_MODULE = _project_default('AMBIENT_R_MODULE')
AMBIENT_PYTHON_MODULES = _project_default('AMBIENT_PYTHON_MODULES')
AMBIENT_DEPLOYED_CONTAM_R = _project_default('AMBIENT_DEPLOYED_CONTAM_R')
CONTAM_ASSIGNMENT_SOURCES = ("demux", "reconciled")
IDENTITY_AMBIENT_SELECTOR = "reconciliation-four-arm"
IDENTITY_AMBIENT_DIRNAME = "reconciliation_four_arm"
IDENTITY_AMBIENT_CANDIDATE_SET = "applied"
IDENTITY_AMBIENT_PLAN_VERSION = "identity_ambient_comparison_plan_V4"
_IDENTITY_AMBIENT_PLAN_CACHE = {}
IDENTITY_AMBIENT_ARMS = {
    "demux_original": {
        "arm": "A",
        "label": "A: demux assignments + original roster",
        "short_label": "A demux/original",
        "assignment_basis": "demux",
        "roster_basis": "original",
    },
    "demux_augmented": {
        "arm": "B",
        "label": "B: demux assignments + augmented roster",
        "short_label": "B demux/augmented",
        "assignment_basis": "demux",
        "roster_basis": "augmented",
    },
    "reconciled_augmented": {
        "arm": "C",
        "label": "C: reconciled assignments + augmented roster",
        "short_label": "C reconciled/augmented",
        "assignment_basis": "reconciled",
        "roster_basis": "augmented",
    },
    "reconciled_replacement": {
        "arm": "D",
        "label": "D: reconciled assignments + replacement-only roster",
        "short_label": "D reconciled/replacement",
        "assignment_basis": "reconciled",
        "roster_basis": "replacement",
        "optional": True,
    },
}
IDENTITY_AMBIENT_ARM_ORDER = tuple(IDENTITY_AMBIENT_ARMS)
AMBIENT_VALIDATION_DIRNAME = "ambient_validation"
AMBIENT_VALIDATION_PLAN_VERSION = "fixed_profile_identity_validation_V1"
AMBIENT_VALIDATION_PROFILE_MAX_EMPTY = 50000
AMBIENT_VALIDATION_PROFILE_SEED = 42
AMBIENT_VALIDATION_PROFILE_STARTS = 2
AMBIENT_VALIDATION_PROFILE_MIN_SUCCESSFUL_STARTS = 1
AMBIENT_VALIDATION_FIXED_ARMS = {
    "demux_fixed_empty": {
        "arm": "E",
        "label": "E: demux assignments + frozen empty-drop profile",
        "short_label": "E demux/fixed-empty",
        "source_arm": "demux_augmented",
    },
    "reconciled_fixed_empty": {
        "arm": "F",
        "label": "F: reconciled assignments + frozen empty-drop profile",
        "short_label": "F reconciled/fixed-empty",
        "source_arm": "reconciled_augmented",
    },
}
AMBIENT_SWAP_TEST_DIRNAME = "ambient_swap_test"
AMBIENT_SWAP_TEST_PLAN_VERSION = "auto_discovered_fixed_profile_swap_test_V4"
AMBIENT_SWAP_TEST_ARMS = {
    "original_fixed": {
        "arm": "G",
        "label": "G: original assignments + frozen candidate-roster profile",
        "short_label": "G original/fixed-profile",
        "assignment_key": "original_assignments",
        "profile_mode": "fixed",
    },
    "candidate_fixed": {
        "arm": "H",
        "label": "H: candidate-overlay assignments + same frozen profile",
        "short_label": "H proposed/fixed-profile",
        "assignment_key": "candidate_assignments",
        "profile_mode": "fixed",
    },
    "original_joint": {
        "arm": "J",
        "label": "J: original assignments + independently fitted profile",
        "short_label": "J original/joint-profile",
        "assignment_key": "original_assignments",
        "profile_mode": "joint",
    },
    "candidate_joint": {
        "arm": "K",
        "label": "K: candidate-overlay assignments + independently fitted profile",
        "short_label": "K proposed/joint-profile",
        "assignment_key": "candidate_assignments",
        "profile_mode": "joint",
    },
}

# =============================================================================
# Paths (all absolute, hardcoded)
# =============================================================================

PROJECT_ROOT = _project_default('PROJECT_ROOT')
CURRENT_RNA_RUN_ROOT = os.path.join(PROJECT_ROOT, "3P")
PRODUCTION_MAPPING_ROOT = os.path.join(CURRENT_RNA_RUN_ROOT, "mapping_output")
PRODUCTION_ANALYSIS_ROOT = os.path.join(CURRENT_RNA_RUN_ROOT, "analysis")
BEEGFS_ROOT = PRODUCTION_MAPPING_ROOT
AGGREGATE_ROOT = os.path.join(
    PRODUCTION_ANALYSIS_ROOT, "aggregate_library_analysis")
CONDITION_INDEX_ROOT = os.path.join(AGGREGATE_ROOT, "condition_index")
CONDF_DIR = os.path.join(AGGREGATE_ROOT, "condf")
SOFTWARE_BIN = _project_default('SOFTWARE_BIN')
TET_MITO_BIN = _project_default('TET_MITO_BIN')
SOFTWARE_PLOT = _project_default('SOFTWARE_PLOT')
IDENTITY_RECONCILIATION_FIGURES = os.path.join(
    SOFTWARE_PLOT, "identity_reconciliation_figures.py")
CONTAM_R = os.path.join(SOFTWARE_PLOT, "contam.R")
PANEL_METADATA = os.path.join(PROJECT_ROOT, "Misc_Metadata", "panel_metadata.tsv")
EXPECTED_LINES_DIR = os.path.join(PROJECT_ROOT, "Misc_Metadata")
LIBRARY_CONVERSIONS_XLSX = os.path.join(EXPECTED_LINES_DIR, "Library_conversions.xlsx")
# The consolidated metadata copy is byte-identical to the authoritative
# project-wide identity workbook and is the canonical downstream location.
IDENTITY_LIBRARY_CONVERSIONS_XLSX = LIBRARY_CONVERSIONS_XLSX

# Cross-library roots.  Per-library writers use libN directory symlinks from
# these roots into each library's demux_nomito analysis folders; aggregate
# files stay physically under aggregate_library_analysis.
EXPECTED_POOL_METADATA = os.path.join(EXPECTED_LINES_DIR, "pool_combinations.tsv")
AUDIT_ROOT = os.path.join(AGGREGATE_ROOT, "posthoc")
HYBRID_ROOT = os.path.join(AGGREGATE_ROOT, "hybrid")
MT_FUSION_ROOT = os.path.join(AGGREGATE_ROOT, "mitochondrial")
GEX_AMBIENT_ROOT = os.path.join(AGGREGATE_ROOT, "gex_ambient")
# Figure products are physical directories in the modality tree.  The all-40
# dataset has its own namespace so it cannot collide with Day95 or later runs.
FIGURE_ROOT = os.path.join(CURRENT_RNA_RUN_ROOT, "figures", "all40")
AMBIENT_PLOT_ROOT = os.path.join(FIGURE_ROOT, "ambient_RNA")
RECONCILIATION_FIGURE_ROOT = os.path.join(
    FIGURE_ROOT, "reconciliation", "final_assignment")
DEFAULT_AGGREGATE_ROOT = AGGREGATE_ROOT
DEFAULT_CONDITION_INDEX_ROOT = CONDITION_INDEX_ROOT
DEFAULT_CONDF_DIR = CONDF_DIR
DEFAULT_AUDIT_ROOT = AUDIT_ROOT
DEFAULT_HYBRID_ROOT = HYBRID_ROOT
DEFAULT_MT_FUSION_ROOT = MT_FUSION_ROOT
DEFAULT_AMBIENT_PLOT_ROOT = AMBIENT_PLOT_ROOT
DEFAULT_GEX_AMBIENT_ROOT = GEX_AMBIENT_ROOT
DEFAULT_FIGURE_ROOT = FIGURE_ROOT
DEFAULT_RECONCILIATION_FIGURE_ROOT = RECONCILIATION_FIGURE_ROOT

# Production NoMito panel family. CONDF/DEMUX consume the nuclear panels through
# vcf_loader_daemon shared-memory segments, while MT_FUSION reads its compact
# mitochondrial BCF and site manifest directly from BeeGFS. Keep the direct
# source paths here so the daemon-backed segments and mt panel are tied to one
# explicit production panel family.
NOMITO_PANEL_DIR = _project_default('NOMITO_PANEL_DIR')
INTERINDIVIDUAL_PANEL = _RUN_PARAMETERS.get("interindividual_union", {}).get("path")
VCF_SOURCE_PATHS = {
    "interindiv_20M": INTERINDIVIDUAL_PANEL or os.path.join(NOMITO_PANEL_DIR, "tet.vars.downsampled_20M.bcf"),
    "interindiv_het_10M": os.path.join(NOMITO_PANEL_DIR, "tet.vars.het_10M.bcf"),
    "species_20M": os.path.join(NOMITO_PANEL_DIR, "tet.vars.species_20M.bcf"),
}
MT_PANEL_FILES = {
    "vcf": os.path.join(NOMITO_PANEL_DIR, "tet.vars.mt_fusion_ratio.bcf"),
    "vcf_index": os.path.join(NOMITO_PANEL_DIR, "tet.vars.mt_fusion_ratio.bcf.csi"),
    "site_manifest": os.path.join(NOMITO_PANEL_DIR, "tet.vars.mt_fusion_ratio.site_manifest.tsv"),
    "haplotype_groups": os.path.join(NOMITO_PANEL_DIR, "tet.vars.mt_fusion_ratio.haplotype_groups.tsv"),
    "haplotype_pairwise": os.path.join(NOMITO_PANEL_DIR, "tet.vars.mt_fusion_ratio.haplotype_pairwise.tsv"),
    "pair_audit": os.path.join(NOMITO_PANEL_DIR, "tet.vars.mt_fusion_ratio.pair_audit.tsv"),
    "sample_audit": os.path.join(NOMITO_PANEL_DIR, "tet.vars.mt_fusion_ratio.sample_audit.tsv"),
    "sites_bed": os.path.join(NOMITO_PANEL_DIR, "tet.vars.mt_fusion_ratio.sites.bed"),
}

# The trained model remains at its versioned source location.  New inference,
# refinement, reconciliation, and audit outputs no longer write there.
PLOIDY_MODEL_ROOT = _project_default('PLOIDY_MODEL_ROOT')
IDENTITY_RECONCILIATION_ROOT = os.path.join(
    AGGREGATE_ROOT, "identity_reconciliation")
TETRA_REFINE_ROOT = os.path.join(AGGREGATE_ROOT, "tetra_refine")
PLOIDY_CALLS_ROOT = os.path.join(AGGREGATE_ROOT, "ploidy")
DEFAULT_IDENTITY_RECONCILIATION_ROOT = IDENTITY_RECONCILIATION_ROOT
DEFAULT_TETRA_REFINE_ROOT = TETRA_REFINE_ROOT
DEFAULT_PLOIDY_CALLS_ROOT = PLOIDY_CALLS_ROOT
PLOIDY_NN_H5AD = _project_default('PLOIDY_NN_H5AD')
PLOIDY_NN_WEIGHTS = os.path.join(PLOIDY_MODEL_ROOT, "ploidy_nn_weights.pt")
PLOIDY_NN_MODULE = _project_default('PLOIDY_NN_MODULE')
IDENTITY_AUDIT_ROOT = AUDIT_ROOT
ATAC_MAPPING_ROOT = os.path.join(PROJECT_ROOT, "ATAC", "mapping_output")
DEFAULT_ATAC_DEMUX_OUTPUT_ROOT = os.path.join(PROJECT_ROOT, "ATAC", "analysis")
DEFAULT_JOINT_DOUBLET_ATAC_VCF = INTERINDIVIDUAL_PANEL or _project_default('DEFAULT_JOINT_DOUBLET_ATAC_VCF')
ATAC_DEMUX_RECEIPT = ".atac_templates_v3.json"
ATAC_DEMUX_REQUIRED_SUFFIXES = (
    ".counts", ".samples", ".assignments", ".summary",
    ".diagnostics.gz", ".runner_ups.gz", ATAC_DEMUX_RECEIPT,
)
REFINE_CONTAM_CONDITION = "IND_CK_RF_SX0_GATED_RFREE_PFIT"
REFINE_EXTERNAL_PLOIDY_MIN_PROB = 0.90
PROCESS_SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
DEMUX_OUTPUT_ROOT = None
EXPECTED_LINES_OUTPUT_ROOT = None
ALLOWED_IDENTITIES = None

# The focused set is the production default.  The complete historical registry
# remains available explicitly as ``--condition-set all``.

LIB_PREFIX = _project_default('LIB_PREFIX')
AMBIENT_SPECIES_RULES = _project_default('AMBIENT_SPECIES_RULES')
AMBIENT_SPECIES_LABELS = _project_default('AMBIENT_SPECIES_LABELS')
AMBIENT_SPECIES_MIXTURES = _project_default('AMBIENT_SPECIES_MIXTURES')
ATAC_LIB_PREFIX = _project_default('ATAC_LIB_PREFIX')
DEMUX_SUBDIR = _project_default('DEMUX_SUBDIR')

# Condf file paths (library-independent, generated by Stage 1 CONDF)
CONDF_PATHS = {
    "interindiv_20M": os.path.join(CONDF_DIR, "demux_input_20M.condf"),
    "interindiv_het_10M": os.path.join(CONDF_DIR, "demux_input_HET_10M.condf"),
    "species_20M": os.path.join(CONDF_DIR, "demux_input_species_20M.condf"),
}

# Nuclear BCF/VCF source files live in NOMITO_PANEL_DIR and are loaded into
# shared memory by vcf_loader_daemon. Pipeline stages access them via
# --shared_vcf/--shared_het_vcf/--species_shared_vcf rather than opening these
# paths directly. VCF_SOURCE_PATHS records the exact production source files.

# Shared memory segment names (from vcf_loader_daemon running on pika and char).
SHARED_VCF = _project_default('SHARED_VCF')

# SLURM defaults
SLURM_PARTITION = _project_default('SLURM_PARTITION')
SLURM_TIME = _project_default('SLURM_TIME')
# Node-local /dev/shm panels make CONDF and DEMUX daemon-bound. Only
# those two generated stages receive this nodelist; every daemon-free stage is
# still unpinned. Override with --daemon-nodes, or pass an empty value to disable
# pinning intentionally after provisioning the requested segments elsewhere.
DAEMON_NODELIST = _project_default('DAEMON_NODELIST')
MANAGE_VCF_DAEMONS = _project_default('MANAGE_VCF_DAEMONS')
VCF_DAEMON_MEM_GB = _project_default('VCF_DAEMON_MEM_GB')
VCF_DAEMON_CREATE_WAIT_SECONDS = _project_default('VCF_DAEMON_CREATE_WAIT_SECONDS')
VCF_DAEMON_CLEANUP_WAIT_SECONDS = _project_default('VCF_DAEMON_CLEANUP_WAIT_SECONDS')
VCF_DAEMON_STATE_ROOT = os.path.join(AGGREGATE_ROOT, "vcf_daemon_state")
MANAGED_VCF_RUN_ID = None
MANAGED_VCF_READY_FILE = None

MODULES = _project_default('MODULES')

ALL_LIBRARIES = _project_default('ALL_LIBRARIES')
PROFILE_RESTARTS = 8
CK_CANDIDATE_SPLIT = 0.05
CK_SX0_ABBREV = "IND_CK_RF_SX0_RFREE_PFIT"
CK_SX0_GATED_ABBREV = "IND_CK_RF_SX0_GATED_RFREE_PFIT"
CK_SX025_ABBREV = "IND_CK_RF_SX025_RFREE_PFIT"
CK_SX025_GATED_ABBREV = "IND_CK_RF_SX025_GATED_RFREE_PFIT"
CK_SX050_ABBREV = "IND_CK_RF_SX050_RFREE_PFIT"
CK_SX075_ABBREV = "IND_CK_RF_SX075_RFREE_PFIT"
CK_SX1_ABBREV = "IND_CK_RF_SX1_RFREE_PFIT"
# Backward-compatible name retained for the historical gated condition.
CK_GEOMETRY_GATED_ABBREV = CK_SX025_GATED_ABBREV
CK_GEOMETRY_GATE_VERSION = "CK_GEOMETRY_GATE_V1"
CK_GEOMETRY_BASE_STRENGTH = 0.25
CK_GEOMETRY_FALLBACK_STRENGTH = 1.0
CK_GEOMETRY_PARENT_AXIS_ALPHA_MIN = 0.80
CK_GEOMETRY_AMBIENT_ORTHOGONAL_NORM_MAX = 0.10
CK_GEOMETRY_PARENT_MASS_MIN = 0.90
LEGACY2C_MODE = legacy.LEGACY2C_MODE
LEGACY2C_MIN_SIGNAL_GAP = legacy.LEGACY2C_MIN_SIGNAL_GAP


# =============================================================================
# Library metadata (from Tet2025_Libraries.tsv)
# =============================================================================

LIB_INFO = _project_default('LIB_INFO')


# =============================================================================
# Condition registry: full selectable estimator roster.
# =============================================================================
#
# Each condition is a dict with:
#   abbrev:               Short name used in directory names and job names
#   mode:                 1, "1+SR", "legacy2c", 2, 3, 4, or 5
#   flags:                Extra CLI flags for tet_contam_estimate (beyond the
#                         base flags that mode implies)
#   needs_empty_drops:    False, "individual", or "species"
#   needs_species_counts: bool (only for mode 1+SR conditions)
#
# Base flags per mode (always included, not in "flags" column):
#   Mode 1:    --interindividual -X {el}
#   Mode 1+SR: --interindividual -X {el} --species_regularize -P {pm}
#              (explicit joint-evidence mode; disabled from automatic runs unless requested)
#   Mode 2:    --interspecies -X {el}
#   Mode 3:    --interindividual -X {el} --warm_start {ed_ind}
#   Mode 4:    --interspecies -X {el} --warm_start {ed_sp}
#   Mode 5:    --interspecies -X {el} --fixed_ambient {ed_sp}

# Historical records are preserved by the legacy entry point.
CONDITIONS = list(legacy.LEGACY_CONDITIONS)

# Complete 16-cell candidate-keyed production factorial ported from the
# frozen CK_FACTORIAL_DESIGN.  The four ordinary
# estimator mechanisms vary independently while candidate-keyed rows stay on.
CK_FACTORIAL_DESIGN = {
    "IND_CK":               {"warm_start": False, "adaptive_prior": False, "r_feedback": False, "loo": False},
    "IND_LOO_CK":           {"warm_start": False, "adaptive_prior": False, "r_feedback": False, "loo": True},
    "IND_AD_CK":            {"warm_start": False, "adaptive_prior": True,  "r_feedback": False, "loo": False},
    "IND_AD_LOO_CK":        {"warm_start": False, "adaptive_prior": True,  "r_feedback": False, "loo": True},
    "IND_RF_CK":            {"warm_start": False, "adaptive_prior": False, "r_feedback": True,  "loo": False},
    "IND_RF_LOO_CK":        {"warm_start": False, "adaptive_prior": False, "r_feedback": True,  "loo": True},
    "IND_RA_CK":            {"warm_start": False, "adaptive_prior": True,  "r_feedback": True,  "loo": False},
    "IND_RA_LOO_CK":        {"warm_start": False, "adaptive_prior": True,  "r_feedback": True,  "loo": True},
    "IND_WS_CK":            {"warm_start": True,  "adaptive_prior": False, "r_feedback": False, "loo": False},
    "IND_WS_LOO_CK":        {"warm_start": True,  "adaptive_prior": False, "r_feedback": False, "loo": True},
    "IND_WS_AD_CK":         {"warm_start": True,  "adaptive_prior": True,  "r_feedback": False, "loo": False},
    "IND_WS_AD_LOO_CK":     {"warm_start": True,  "adaptive_prior": True,  "r_feedback": False, "loo": True},
    "IND_WS_RF_CK":         {"warm_start": True,  "adaptive_prior": False, "r_feedback": True,  "loo": False},
    "IND_WS_RF_LOO_CK":     {"warm_start": True,  "adaptive_prior": False, "r_feedback": True,  "loo": True},
    "IND_WS_RA_CK":         {"warm_start": True,  "adaptive_prior": True,  "r_feedback": True,  "loo": False},
    "IND_WS_RA_LOO_CK":     {"warm_start": True,  "adaptive_prior": True,  "r_feedback": True,  "loo": True},
}


def _build_ck_condition(abbrev, spec):
    flags = []
    if spec["r_feedback"]:
        flags.append("--r_feedback")
    if spec["adaptive_prior"]:
        flags.append("--adaptive_prior")
    if spec["loo"]:
        flags.append("--loo")
    flags.extend([
        "--candidate_keyed_rows",
        "--candidate_keyed_split",
        f"{CK_CANDIDATE_SPLIT:.2f}",
    ])
    return {
        "abbrev": abbrev,
        "mode": 3 if spec["warm_start"] else 1,
        "flags": " ".join(flags),
        "needs_empty_drops": "individual" if spec["warm_start"] else False,
        "needs_species_counts": False,
        "candidate_keyed": True,
    }


def _build_final_ck_condition(abbrev, source_exclusion_strength, role):
    """Build one frozen fitted-profile/free-r CK finalist."""
    return {
        "abbrev": abbrev,
        "mode": 1,
        "flags": (
            "--r_feedback --candidate_keyed_rows "
            f"--candidate_keyed_split {CK_CANDIDATE_SPLIT:.2f} "
            f"--source_exclusion_strength {float(source_exclusion_strength):.2f}"
        ),
        "needs_empty_drops": False,
        "needs_species_counts": False,
        "candidate_keyed": True,
        "condition_role": role,
        "source_exclusion_strength": float(source_exclusion_strength),
        "final_ck_condition": True,
    }


def _build_final_ck_gated_condition(abbrev, base_strength, role):
    """Build one frozen CK_GEOMETRY_GATE_V1 finalist."""
    return {
        "abbrev": abbrev,
        "mode": 1,
        "runner": "geometry_gated",
        "flags": (
            "--r_feedback --candidate_keyed_rows "
            f"--candidate_keyed_split {CK_CANDIDATE_SPLIT:.2f}"
        ),
        "needs_empty_drops": False,
        "needs_species_counts": False,
        "candidate_keyed": True,
        "condition_role": role,
        "base_source_exclusion_strength": float(base_strength),
        "fallback_source_exclusion_strength": CK_GEOMETRY_FALLBACK_STRENGTH,
        "geometry_gate_version": CK_GEOMETRY_GATE_VERSION,
        "geometry_gate_parent_axis_alpha_min": CK_GEOMETRY_PARENT_AXIS_ALPHA_MIN,
        "geometry_gate_ambient_orthogonal_norm_max": CK_GEOMETRY_AMBIENT_ORTHOGONAL_NORM_MAX,
        "geometry_gate_parent_mass_min": CK_GEOMETRY_PARENT_MASS_MIN,
        "final_ck_condition": True,
    }


_CK_CONDITIONS_BY_ABBREV = {
    abbrev: _build_ck_condition(abbrev, spec)
    for abbrev, spec in CK_FACTORIAL_DESIGN.items()
}
_CK_NO_WS_ABBREVS = [
    abbrev for abbrev, spec in CK_FACTORIAL_DESIGN.items()
    if not spec["warm_start"]
]
_CK_WS_ABBREVS = [
    abbrev for abbrev, spec in CK_FACTORIAL_DESIGN.items()
    if spec["warm_start"]
]

# Keep job-generation order aligned with the ordinary estimator families:
# no-warm-start CK follows Mode 1 and warm-start CK follows Mode 3.
_BASE_CONDITIONS = CONDITIONS
CONDITIONS = []
for condition in _BASE_CONDITIONS:
    CONDITIONS.append(condition)
    if condition["abbrev"] == "IND_RA_LOO":
        CONDITIONS.extend(
            _CK_CONDITIONS_BY_ABBREV[name] for name in _CK_NO_WS_ABBREVS)
        CONDITIONS.append({
            "abbrev": CK_GEOMETRY_GATED_ABBREV,
            "mode": 1,
            "runner": "geometry_gated",
            "flags": (
                "--r_feedback --candidate_keyed_rows "
                f"--candidate_keyed_split {CK_CANDIDATE_SPLIT:.2f}"
            ),
            "needs_empty_drops": False,
            "needs_species_counts": False,
            "candidate_keyed": True,
            "condition_role": "validation_candidate",
            "base_source_exclusion_strength": CK_GEOMETRY_BASE_STRENGTH,
            "fallback_source_exclusion_strength": CK_GEOMETRY_FALLBACK_STRENGTH,
            "geometry_gate_version": CK_GEOMETRY_GATE_VERSION,
            "geometry_gate_parent_axis_alpha_min": CK_GEOMETRY_PARENT_AXIS_ALPHA_MIN,
            "geometry_gate_ambient_orthogonal_norm_max": CK_GEOMETRY_AMBIENT_ORTHOGONAL_NORM_MAX,
            "geometry_gate_parent_mass_min": CK_GEOMETRY_PARENT_MASS_MIN,
        })
    elif condition["abbrev"] == "IND_WS_RA_LOO":
        CONDITIONS.extend(
            _CK_CONDITIONS_BY_ABBREV[name] for name in _CK_WS_ABBREVS)

# Preserve the complete historical sequence above. Append only the six final CK
# conditions that were not already present; SX025_GATED remains the original
# historical entry and is not duplicated or redefined.
FINAL_CK_NEW_CONDITIONS = [
    _build_final_ck_condition(CK_SX0_ABBREV, 0.00, "all_source_anchor"),
    _build_final_ck_gated_condition(
        CK_SX0_GATED_ABBREV, 0.00, "lead_single_rate_candidate"),
    _build_final_ck_condition(
        CK_SX025_ABBREV, 0.25, "ungated_gate_mechanism_comparator"),
    _build_final_ck_condition(
        CK_SX050_ABBREV, 0.50, "individual_profile_comparator"),
    _build_final_ck_condition(
        CK_SX075_ABBREV, 0.75, "balanced_profile_comparator"),
    _build_final_ck_condition(
        CK_SX1_ABBREV, 1.00, "species_profile_and_gate_endpoint"),
]
CONDITIONS.extend(FINAL_CK_NEW_CONDITIONS)

# The historical SX025_GATED registry entry remains byte-for-byte unchanged.
# Its final CK role is declared only in the evaluator/reporting metadata below,
# not by rewriting the historical condition definition.

# Build lookup by abbreviation
COND_BY_ABBREV = {c["abbrev"]: c for c in CONDITIONS}
ALL_CONDITION_ABBREVS = [c["abbrev"] for c in CONDITIONS]

FINAL_CK_ABBREVS = [
    CK_SX0_ABBREV,
    CK_SX0_GATED_ABBREV,
    CK_SX025_ABBREV,
    CK_SX025_GATED_ABBREV,
    CK_SX050_ABBREV,
    CK_SX075_ABBREV,
    CK_SX1_ABBREV,
]
CK_RATE_ABBREVS = [
    CK_SX0_ABBREV,
    CK_SX0_GATED_ABBREV,
    CK_SX025_ABBREV,
    CK_SX025_GATED_ABBREV,
    CK_SX1_ABBREV,
]
CK_PROFILE_ABBREVS = [
    CK_SX0_ABBREV,
    CK_SX050_ABBREV,
    CK_SX075_ABBREV,
    CK_SX1_ABBREV,
]
CK_MINIMAL_ABBREVS = [
    CK_SX0_ABBREV,
    CK_SX0_GATED_ABBREV,
    CK_SX025_GATED_ABBREV,
]

# Efficient real-library comparison set. The complete historical registry
# remains the default. This explicit subset retains the final CK roster plus
# the historical anchors needed to interpret CK: IND_BASE; matched RF/source-
# exclusion controls; the prior best warm-start CK/non-CK pair; both compiled
# legacy two-component comparators; and fitted, RF, hard-exclusion, and fixed-
# empty native-species controls.
REAL_LIBRARY_COMPARISON_ABBREVS = [
    "IND_BASE",
    "IND_RF",
    "IND_RF_LOO",
    "IND_WS_RA_LOO",
    "IND_WS_RA_LOO_CK",
    "LEGACY2C_CLASSIC",
    "LEGACY2C_TET_AWARE",
    "SP_BASE",
    "SP_RF",
    "SP_RF_LOO",
    "SP_FIXED_EMPTY",
    *FINAL_CK_ABBREVS,
]

# Named sets are additive conveniences only. They never redefine or delete the
# cumulative full registry.
CONDITION_SETS = {
    "focused": [CK_SX0_GATED_ABBREV],
    "all": ALL_CONDITION_ABBREVS,
    "real-library-comparison": REAL_LIBRARY_COMPARISON_ABBREVS,
    "ck-finalists": FINAL_CK_ABBREVS,
    "ck-rate": CK_RATE_ABBREVS,
    "ck-profile": CK_PROFILE_ABBREVS,
    "ck-minimal": CK_MINIMAL_ABBREVS,
}
DEFAULT_CONDITION_SET = "focused"


def resolve_condition_set(name):
    """Resolve one named condition roster."""
    if name not in CONDITION_SETS:
        raise ValueError(
            f"unknown condition set {name!r}; available: "
            + ", ".join(sorted(CONDITION_SETS))
        )
    return [COND_BY_ABBREV[abbrev] for abbrev in CONDITION_SETS[name]]


# =============================================================================
# Path helpers
# =============================================================================

def _path_contains(parent, child):
    """Return whether child is the same path as parent or is below it."""
    parent = os.path.realpath(os.path.abspath(parent))
    child = os.path.realpath(os.path.abspath(child))
    try:
        return os.path.commonpath((parent, child)) == parent
    except ValueError:
        return False


def configure_runtime_roots(args):
    """Apply CLI-selected mapping inputs and an isolated analysis namespace.

    ``--mapping-input-root`` changes the library tree read by BAM/MEX helpers.
    ``--analysis-output-root`` mirrors the normal per-library/aggregate layout
    beneath a separate root and rebases every default output destination.  An
    explicitly supplied specialized output root remains an advanced override.
    Established metadata, panels, models, and existing ploidy calls remain
    read-only inputs unless their own producing stage is selected.
    """
    global BEEGFS_ROOT, AGGREGATE_ROOT, CONDITION_INDEX_ROOT, CONDF_DIR
    global AUDIT_ROOT, HYBRID_ROOT, MT_FUSION_ROOT, AMBIENT_PLOT_ROOT
    global GEX_AMBIENT_ROOT, FIGURE_ROOT, RECONCILIATION_FIGURE_ROOT
    global IDENTITY_RECONCILIATION_ROOT
    global IDENTITY_AUDIT_ROOT, TETRA_REFINE_ROOT, PLOIDY_CALLS_ROOT
    global VCF_DAEMON_STATE_ROOT, DEMUX_OUTPUT_ROOT, EXPECTED_LINES_OUTPUT_ROOT, CONDF_PATHS

    mapping_root_value = getattr(
        args, "mapping_input_root", PRODUCTION_MAPPING_ROOT)
    analysis_root_value = getattr(args, "analysis_output_root", None)
    if not os.path.isabs(mapping_root_value):
        raise ValueError("--mapping-input-root must be an absolute path")
    mapping_root = os.path.abspath(mapping_root_value)
    if not os.path.isdir(mapping_root):
        raise ValueError(
            f"--mapping-input-root is not an existing directory: {mapping_root}")
    analysis_root = (
        os.path.abspath(analysis_root_value)
        if analysis_root_value else None)
    writes_ploidy_calls = False

    if mapping_root != os.path.abspath(PRODUCTION_MAPPING_ROOT) and not analysis_root:
        raise ValueError(
            "a non-production --mapping-input-root requires "
            "--analysis-output-root so generated files cannot mix with the "
            "production analysis tree")
    if analysis_root_value and not os.path.isabs(analysis_root_value):
        raise ValueError("--analysis-output-root must be an absolute path")
    for option, value in (
            ("--figure-root", args.figure_root),
            ("--reconciliation-figure-root",
             args.reconciliation_figure_root)):
        if not os.path.isabs(value):
            raise ValueError(f"{option} must be an absolute path")
    if analysis_root:
        if (_path_contains(mapping_root, analysis_root) or
                _path_contains(analysis_root, mapping_root)):
            raise ValueError(
                "--analysis-output-root and --mapping-input-root must be "
                "separate, non-nested directories")
        if (_path_contains(PRODUCTION_MAPPING_ROOT, analysis_root) or
                _path_contains(analysis_root, PRODUCTION_MAPPING_ROOT)):
            raise ValueError(
                "--analysis-output-root must be separate from the production "
                f"mapping tree: {PRODUCTION_MAPPING_ROOT}")

        aggregate_root = os.path.join(
            analysis_root, "aggregate_library_analysis")
        if args.figure_root == DEFAULT_FIGURE_ROOT:
            selected_figure_root = (
                DEFAULT_FIGURE_ROOT
                if analysis_root == os.path.abspath(PRODUCTION_ANALYSIS_ROOT)
                else os.path.join(analysis_root, "figures")
            )
            args.figure_root = selected_figure_root
        else:
            selected_figure_root = os.path.abspath(args.figure_root)
        derived = {
            "condf_dir": os.path.join(aggregate_root, "condf"),
            "audit_root": os.path.join(aggregate_root, "posthoc"),
            "hybrid_root": os.path.join(aggregate_root, "hybrid"),
            "mt_output_root": os.path.join(
                aggregate_root, "mitochondrial"),
            "ambient_plot_root": os.path.join(
                selected_figure_root, "ambient_RNA"),
            "reconciliation_figure_root": os.path.join(
                selected_figure_root, "reconciliation", "final_assignment"),
            "gex_ambient_root": os.path.join(
                aggregate_root, "gex_ambient"),
            "identity_reconciliation_root": os.path.join(
                aggregate_root, "identity_reconciliation"),
            "refined_assignments_root": os.path.join(
                aggregate_root, "tetra_refine"),
        }
        defaults = {
            "condf_dir": DEFAULT_CONDF_DIR,
            "audit_root": DEFAULT_AUDIT_ROOT,
            "hybrid_root": DEFAULT_HYBRID_ROOT,
            "mt_output_root": DEFAULT_MT_FUSION_ROOT,
            "ambient_plot_root": DEFAULT_AMBIENT_PLOT_ROOT,
            "reconciliation_figure_root":
                DEFAULT_RECONCILIATION_FIGURE_ROOT,
            "gex_ambient_root": DEFAULT_GEX_AMBIENT_ROOT,
            "identity_reconciliation_root":
                DEFAULT_IDENTITY_RECONCILIATION_ROOT,
            "refined_assignments_root": DEFAULT_TETRA_REFINE_ROOT,
        }
        for name, default in defaults.items():
            if getattr(args, name) == default:
                setattr(args, name, derived[name])

        if args.identity_audit_root == DEFAULT_AUDIT_ROOT:
            args.identity_audit_root = args.audit_root
        if args.identity_score_ambient_root == DEFAULT_AMBIENT_PLOT_ROOT:
            args.identity_score_ambient_root = args.ambient_plot_root

        requested_stages = {
            value.strip().upper()
            for value in str(args.stage or "").split(",")
            if value.strip()
        }
        writes_ploidy_calls = bool(
            "PLOIDY_NN" in requested_stages or args.with_ploidy_nn or
            args.lib19_full_test)
        if (writes_ploidy_calls and
                args.ploidy_calls_root == DEFAULT_PLOIDY_CALLS_ROOT):
            args.ploidy_calls_root = os.path.join(aggregate_root, "ploidy")

        if args.demux_output_root:
            requested_demux_root = os.path.abspath(args.demux_output_root)
            if requested_demux_root != analysis_root:
                raise ValueError(
                    "--demux-output-root must match --analysis-output-root "
                    "when both are supplied")
        else:
            args.demux_output_root = analysis_root
        args.analysis_output_root = analysis_root
    else:
        aggregate_root = DEFAULT_AGGREGATE_ROOT

    output_paths = {
        "--demux-output-root": args.demux_output_root,
        "--condf-dir": args.condf_dir,
        "--audit-root": args.audit_root,
        "--hybrid-root": args.hybrid_root,
        "--mt-output-root": args.mt_output_root,
        "--ambient-plot-root": args.ambient_plot_root,
        "--figure-root": args.figure_root,
        "--reconciliation-figure-root": args.reconciliation_figure_root,
        "--gex-ambient-root": args.gex_ambient_root,
        "--identity-reconciliation-root":
            args.identity_reconciliation_root,
        "--identity-audit-root": args.identity_audit_root,
        "--refined-assignments-root": args.refined_assignments_root,
        "--identity-score-output-root": args.identity_score_output_root,
        "--identity-candidate-axis-output-root":
            args.identity_candidate_axis_output_root,
        "--mt-population-prefix": args.mt_population_prefix,
    }
    if analysis_root and writes_ploidy_calls:
        output_paths["--ploidy-calls-root"] = args.ploidy_calls_root
    if analysis_root:
        for option, value in output_paths.items():
            if value and _path_contains(PRODUCTION_MAPPING_ROOT, value):
                raise ValueError(
                    f"{option} still points inside the production mapping "
                    f"tree while --analysis-output-root is active: {value}")
            if value and _path_contains(mapping_root, value):
                raise ValueError(
                    f"{option} points inside --mapping-input-root while "
                    f"--analysis-output-root is active: {value}")

    BEEGFS_ROOT = mapping_root
    EXPECTED_LINES_OUTPUT_ROOT = analysis_root
    AGGREGATE_ROOT = aggregate_root
    CONDITION_INDEX_ROOT = os.path.join(AGGREGATE_ROOT, "condition_index")
    FIGURE_ROOT = os.path.abspath(args.figure_root)
    RECONCILIATION_FIGURE_ROOT = os.path.abspath(
        args.reconciliation_figure_root)
    VCF_DAEMON_STATE_ROOT = os.path.join(
        AGGREGATE_ROOT, "vcf_daemon_state")

    DEMUX_OUTPUT_ROOT = (
        os.path.abspath(args.demux_output_root)
        if args.demux_output_root else None)
    CONDF_DIR = os.path.abspath(args.condf_dir)
    AUDIT_ROOT = os.path.abspath(args.audit_root)
    HYBRID_ROOT = os.path.abspath(args.hybrid_root)
    MT_FUSION_ROOT = os.path.abspath(args.mt_output_root)
    AMBIENT_PLOT_ROOT = os.path.abspath(args.ambient_plot_root)
    GEX_AMBIENT_ROOT = os.path.abspath(args.gex_ambient_root)
    IDENTITY_RECONCILIATION_ROOT = os.path.abspath(
        args.identity_reconciliation_root)
    IDENTITY_AUDIT_ROOT = os.path.abspath(args.identity_audit_root)
    TETRA_REFINE_ROOT = os.path.abspath(args.refined_assignments_root)
    PLOIDY_CALLS_ROOT = os.path.abspath(args.ploidy_calls_root)
    CONDF_PATHS = {
        "interindiv_20M": os.path.join(
            CONDF_DIR, "demux_input_20M.condf"),
        "interindiv_het_10M": os.path.join(
            CONDF_DIR, "demux_input_HET_10M.condf"),
        "species_20M": os.path.join(
            CONDF_DIR, "demux_input_species_20M.condf"),
    }


def get_lib_dir(lib_num):
    """Return the base directory for a library under BEEGFS_ROOT."""
    return os.path.join(BEEGFS_ROOT, f"{LIB_PREFIX}{lib_num}")


def get_demux_mapping_root():
    """Return the mapping root that owns the selected DEMUX outputs."""
    return DEMUX_OUTPUT_ROOT or BEEGFS_ROOT


def get_demux_dir(lib_num):
    """Return the demux output directory for a library.

    With --demux-output-root, inputs still come from BEEGFS_ROOT while outputs
    mirror the normal mapping layout under the selected root:
      <root>/Tet_2025_Multiome-RNA_<N>/demux_nomito/
    """
    if DEMUX_OUTPUT_ROOT:
        return os.path.join(
            DEMUX_OUTPUT_ROOT, f"{LIB_PREFIX}{lib_num}", DEMUX_SUBDIR)
    return os.path.join(get_lib_dir(lib_num), DEMUX_SUBDIR)


def get_demux_prefix(lib_num):
    """Return the demux output prefix (without extension) for a library."""
    return os.path.join(get_demux_dir(lib_num), f"lib{lib_num}_demuxed")


def get_local_condf_path(lib_num, key="interindiv_20M"):
    """Return the self-contained CONDF copy stored in a library demux directory."""
    filenames = {
        "interindiv_20M": "demux_input_20M.condf",
        "interindiv_het_10M": "demux_input_HET_10M.condf",
        "species_20M": "demux_input_species_20M.condf",
    }
    if key not in filenames:
        raise KeyError(f"unknown CONDF key: {key}")
    return os.path.join(get_demux_dir(lib_num), filenames[key])


def get_filtered_barcodes(lib_num):
    """Return path to the CellRanger filtered barcodes file for a library."""
    return os.path.join(
        get_lib_dir(lib_num), "filtered", "barcodes.tsv.gz")


def get_filtered_features(lib_num):
    """Return the CellRanger filtered-matrix feature file."""
    return os.path.join(get_lib_dir(lib_num), "filtered", "features.tsv.gz")


def get_filtered_matrix(lib_num):
    """Return the CellRanger filtered sparse count matrix."""
    return os.path.join(get_lib_dir(lib_num), "filtered", "matrix.mtx.gz")


def _gex_safe_name(value):
    """Return a stable, path-safe GEX analysis label."""
    label = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value)).strip("._")
    if not label:
        raise ValueError("GEX ambient analysis name has no safe characters")
    return label


def get_gex_cluster_path(lib_num, args):
    """Return the manual or automatically generated per-library clusters."""
    if args.gex_cluster_source in {"auto", "h5ad"}:
        marker_path = (os.path.abspath(args.gex_marker_genes)
                       if args.gex_marker_genes else None)
        marker_digest = None
        if marker_path and os.path.isfile(marker_path):
            digest = hashlib.sha1()
            with open(marker_path, "rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    digest.update(chunk)
            marker_digest = digest.hexdigest()
        signature_payload = {
            "source": args.gex_cluster_source,
            "h5ad": (os.path.abspath(args.ploidy_nn_h5ad)
                     if args.gex_cluster_source == "h5ad" else None),
            "column": args.gex_h5ad_cluster_column,
            "marker_genes": marker_path,
            "marker_genes_sha1": marker_digest,
            "feature_type": args.gex_feature_type,
            "data_features": args.gex_auto_data_features,
            "min_genes": args.gex_auto_min_genes,
            "neighbors": args.gex_auto_neighbors,
            "pca_components": args.gex_auto_pca_components,
            "resolutions": args.gex_auto_resolution_grid,
            "stability_repeats": args.gex_auto_stability_repeats,
            "exclude_regex": args.gex_auto_exclude_genes_regex,
            "seed": args.gex_auto_random_seed,
            "minimum_cluster_cells": args.gex_min_cluster_cells,
        }
        signature = hashlib.sha1(
            json.dumps(signature_payload, sort_keys=True).encode("utf-8")
        ).hexdigest()[:12]
        token = f"{args.gex_cluster_source}.{signature}"
        return os.path.join(
            get_gex_ambient_summary_dir(args), "clusters",
            f"lib{lib_num}.{token}.tsv")
    if args.gex_cluster_source != "manual":
        raise ValueError(f"unknown GEX cluster source: {args.gex_cluster_source}")
    if not args.gex_clusters_template:
        return None
    try:
        return os.path.abspath(args.gex_clusters_template.format(
            lib=lib_num, lib_num=lib_num, library=f"lib{lib_num}"))
    except (KeyError, ValueError) as exc:
        raise ValueError(
            "--gex-clusters-template supports only {lib}, {lib_num}, and "
            f"{{library}}: {exc}") from exc


def get_gex_auto_cluster_qc_path(lib_num, args):
    return get_gex_cluster_path(lib_num, args) + ".qc.tsv"


def get_gex_auto_cluster_contract_path(lib_num, args):
    return get_gex_cluster_path(lib_num, args) + ".contract.json"


def gex_auto_cluster_outputs_complete(lib_num, args):
    return all(check_file_exists(path) for path in (
        get_gex_cluster_path(lib_num, args),
        get_gex_auto_cluster_qc_path(lib_num, args),
        get_gex_auto_cluster_contract_path(lib_num, args),
    ))


def get_gex_ambient_run_dir(lib_num, cond_abbrev, assignment_source, args):
    """Return the isolated, source-adjacent directory for one GEX fit."""
    return os.path.join(
        get_contam_dir(lib_num, cond_abbrev, assignment_source),
        "gex_ambient", _gex_safe_name(args.gex_analysis_name))


def get_gex_ambient_prefix(lib_num, cond_abbrev, assignment_source, args):
    run_dir = get_gex_ambient_run_dir(
        lib_num, cond_abbrev, assignment_source, args)
    return os.path.join(run_dir, f"lib{lib_num}_demuxed")


def get_gex_ambient_summary_dir(args):
    return os.path.join(
        os.path.abspath(args.gex_ambient_root),
        _gex_safe_name(args.gex_analysis_name))


def gex_ambient_outputs_complete(lib_num, cond_abbrev, assignment_source, args):
    prefix = get_gex_ambient_prefix(
        lib_num, cond_abbrev, assignment_source, args)
    return all(check_file_exists(path) for path in (
        prefix + ".gex_profile",
        prefix + "_mtx/barcodes.tsv.gz",
        prefix + "_mtx/features.tsv.gz",
        prefix + "_mtx/matrix.mtx.gz",
        prefix + ".gex_run_contract.json",
        prefix + ".eligible_clusters.tsv",
        prefix + ".eligible_mtx/barcodes.tsv.gz",
        prefix + ".eligible_mtx/matrix.mtx.gz",
        prefix + ".gex_input_qc.tsv",
    ))


_EXPECTED_LINES_WORKBOOK_CACHE = None


def get_expected_lines_path(lib_num):
    """Keep workbook-derived rosters in the selected analysis namespace."""
    root = EXPECTED_LINES_OUTPUT_ROOT or BEEGFS_ROOT
    return os.path.join(root, f"{LIB_PREFIX}{lib_num}", f"lib{lib_num}_expected_lines.txt")


def _load_expected_lines_workbook():
    """Load and cache the authoritative expected-lines workbook conversion data."""
    global _EXPECTED_LINES_WORKBOOK_CACHE
    if _EXPECTED_LINES_WORKBOOK_CACHE is not None:
        return _EXPECTED_LINES_WORKBOOK_CACHE

    if not os.path.isfile(LIBRARY_CONVERSIONS_XLSX):
        raise FileNotFoundError(
            f"Library conversions workbook missing: {LIBRARY_CONVERSIONS_XLSX}")

    try:
        import pandas as pd
    except ImportError as e:
        raise RuntimeError(
            "pandas is required to read Library_conversions.xlsx; "
            "run the orchestrator in the standard miniforge environment") from e

    try:
        convert_df = pd.read_excel(
            LIBRARY_CONVERSIONS_XLSX, sheet_name="convert")
        libs_df = pd.read_excel(
            LIBRARY_CONVERSIONS_XLSX, sheet_name="libs")
    except Exception as e:
        raise RuntimeError(
            f"failed to read expected-lines workbook {LIBRARY_CONVERSIONS_XLSX}: {e}") from e

    missing_convert = [
        column for column in ("VCF_ID", "Library")
        if column not in convert_df.columns
    ]
    missing_libs = [
        column for column in ("lib", "line")
        if column not in libs_df.columns
    ]
    if missing_convert or missing_libs:
        details = []
        if missing_convert:
            details.append(
                "convert sheet missing column(s): " + ", ".join(missing_convert))
        if missing_libs:
            details.append(
                "libs sheet missing column(s): " + ", ".join(missing_libs))
        raise ValueError(
            f"invalid expected-lines workbook {LIBRARY_CONVERSIONS_XLSX}: "
            + "; ".join(details))

    library_to_vcf = {}
    for _, row in convert_df.iterrows():
        vcf_id = row.get("VCF_ID")
        library = row.get("Library")
        if pd.isna(vcf_id) or pd.isna(library):
            continue
        library_to_vcf[str(library)] = str(vcf_id)

    _EXPECTED_LINES_WORKBOOK_CACHE = (pd, libs_df, library_to_vcf)
    return _EXPECTED_LINES_WORKBOOK_CACHE


def generate_expected_lines(lib_num):
    """Generate one library's individual expected-lines file from the workbook.

    This is the same conversion used by setup_and_submit_all_parallel_demux_het.sh:
    the ``convert`` sheet maps ``Library`` names to ``VCF_ID`` values, while the
    ``libs`` sheet supplies each library's ``line`` entries. Fusion components
    separated by ``x`` are converted independently, sorted, and joined with ``+``.
    The unique converted identities are then written in sorted order.
    """
    pd, libs_df, library_to_vcf = _load_expected_lines_workbook()
    output_file = get_expected_lines_path(lib_num)

    lib_rows = libs_df[libs_df["lib"] == lib_num]
    if lib_rows.empty:
        raise ValueError(
            f"no entries in workbook libs sheet for library {lib_num}: "
            f"{LIBRARY_CONVERSIONS_XLSX}")

    def convert_line_to_vcf(line_value):
        if pd.isna(line_value):
            return None
        line_text = str(line_value).strip()
        parts = line_text.split("x") if "x" in line_text else [line_text]
        vcf_parts = []
        for part in parts:
            part = part.strip()
            if part in library_to_vcf:
                vcf_parts.append(library_to_vcf[part])
            else:
                return None
        return "+".join(sorted(vcf_parts))

    vcf_lines = []
    for _, row in lib_rows.iterrows():
        line_value = row.get("line", None)
        if pd.isna(line_value):
            continue
        vcf_line = convert_line_to_vcf(line_value)
        if vcf_line:
            vcf_lines.append(vcf_line)

    vcf_lines = sorted(set(vcf_lines))
    if not vcf_lines:
        raise ValueError(
            f"no expected identities could be generated for library {lib_num} "
            f"from {LIBRARY_CONVERSIONS_XLSX}")

    payload = "".join(f"{line}\n" for line in vcf_lines)
    _write_if_changed(output_file, payload)
    return output_file


def get_expected_lines(lib_num, create=True):
    """Return the canonical expected-lines path, generating it by default."""
    path = get_expected_lines_path(lib_num)
    if create:
        return generate_expected_lines(lib_num)
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return None
    return path


def get_individual_ambient_candidates_path(lib_num):
    """Return the explicit individual ambient-candidate roster path."""
    return os.path.join(
        get_demux_dir(lib_num), f"lib{lib_num}_ambient_candidates.txt")


def derive_individual_ambient_candidates(individual_expected, candidates_path):
    """Derive the per-library individual donor roster from expected lines.

    Expected-lines rows may be singlets or fusion identities such as A+B.  CK
    profile rows are keyed to individual ambient donors, so the roster contains
    the unique constituent tokens only, one per line.  The file is written next
    to the library's demux products; no temporary-directory path is used.
    """
    if not individual_expected or not check_file_exists(individual_expected):
        raise FileNotFoundError(
            f"individual expected-lines file missing: {individual_expected}")

    candidates = set()
    with plan_inputs.open_input(individual_expected) as src:
        for raw in src:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            identity = line.split("\t", 1)[0].strip()
            for token in identity.split("+"):
                token = token.strip()
                if token:
                    candidates.add(token)

    if not candidates:
        raise ValueError(
            f"no individual ambient candidates could be derived from {individual_expected}")

    payload = "".join(f"{candidate}\n" for candidate in sorted(candidates))
    _write_if_changed(candidates_path, payload)
    return candidates_path


def get_individual_ambient_candidates(lib_num, create=True):
    """Return/create the explicit individual ambient-candidate roster."""
    path = get_individual_ambient_candidates_path(lib_num)
    if create:
        return derive_individual_ambient_candidates(get_expected_lines(lib_num), path)
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return None
    return path


def _identity_components(identity):
    """Return the nonempty singlet components of one receiver identity."""
    return tuple(
        token.strip() for token in str(identity or "").strip().split("+")
        if token.strip()
    )


def _canonical_identity(identity):
    """Return the CellBouncer donor identity used by controlled comparisons."""
    components = _identity_components(identity)
    if not components:
        return ""
    # Identity reconciliation uses A+A to retain post-hoc biological ploidy.
    # CellBouncer assignments encode donor genotype, not biological ploidy:
    # homotypic A+A is therefore A, while a real heterotypic A+B remains A+B.
    # Never send a repeated-donor biological-state label to the estimator.
    if len(set(components)) == 1:
        return components[0]
    return "+".join(sorted(components))


def _read_identity_lines(path):
    identities = []
    with plan_inputs.open_input(path) as handle:
        for raw in handle:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            identity = line.split("\t", 1)[0].split(None, 1)[0].strip()
            if identity:
                identities.append(identity)
    return list(dict.fromkeys(identities))


def _open_text_auto(path):
    return (
        gzip.open(path, "rt", encoding="utf-8", errors="replace")
        if str(path).endswith(".gz") else
        open(path, "r", encoding="utf-8", errors="replace")
    )


def _read_assignment_identity_map(path):
    assignments = {}
    with _open_text_auto(path) as handle:
        for line_number, raw in enumerate(handle, start=1):
            parts = raw.strip().split()
            if not parts:
                continue
            if parts[0].lower() == "barcode":
                continue
            if len(parts) < 2:
                raise ValueError(
                    f"assignment line {line_number} has fewer than two fields: {path}")
            assignments[parts[0]] = parts[1]
    if not assignments:
        raise ValueError(f"no assignments found in {path}")
    return assignments


def _read_assignment_rows(path, *, allow_empty=False):
    """Read a four-column CellBouncer assignment file keyed by barcode."""
    rows = {}
    with _open_text_auto(path) as handle:
        for line_number, raw in enumerate(handle, start=1):
            parts = raw.strip().split()
            if not parts or parts[0].lower() == "barcode":
                continue
            if len(parts) != 4:
                raise ValueError(
                    f"assignment line {line_number} does not have four fields: {path}")
            if parts[0] in rows:
                raise ValueError(
                    f"duplicate assignment barcode {parts[0]} in {path}")
            rows[parts[0]] = tuple(parts)
    if not rows and not allow_empty:
        raise ValueError(f"no assignments found in {path}")
    return rows


def _truthy(value):
    return str(value or "").strip().lower() in {"1", "true", "t", "yes", "y"}


def _write_if_changed(path, payload):
    """Atomically update a generated comparison input without mtime churn."""
    return plan_inputs.store_text(os.path.abspath(path), payload)


def _identity_ambient_candidate_set(candidate_set=None):
    value = candidate_set or IDENTITY_AMBIENT_CANDIDATE_SET
    if value not in {"applied", "exploratory"}:
        raise ValueError(
            "reconciliation candidate set must be applied or exploratory: "
            f"{value}")
    return value


def get_identity_ambient_plan_dir(lib_num, candidate_set=None):
    candidate_set = _identity_ambient_candidate_set(candidate_set)
    return os.path.join(
        get_demux_dir(lib_num), IDENTITY_AMBIENT_DIRNAME,
        candidate_set, "plan")


def get_identity_ambient_context_path(lib_num, candidate_set=None):
    return os.path.join(
        get_identity_ambient_plan_dir(lib_num, candidate_set),
        f"lib{lib_num}.comparison_context.json")


def get_identity_ambient_scrutiny_path(lib_num, candidate_set=None):
    return os.path.join(
        get_identity_ambient_plan_dir(lib_num, candidate_set),
        f"lib{lib_num}.scrutiny_cells.tsv")


def get_identity_ambient_candidate_provenance_path(
        lib_num, candidate_set=None):
    return os.path.join(
        get_identity_ambient_plan_dir(lib_num, candidate_set),
        f"lib{lib_num}.ambient_candidate_provenance.tsv")


def get_identity_ambient_reconciled_assignments_path(lib_num, candidate_set=None):
    """Return the fixed-universe reconciliation overlay used by arms C/D."""
    return os.path.join(
        get_identity_ambient_plan_dir(lib_num, candidate_set),
        f"lib{lib_num}.comparison_reconciled.assignments")


def _identity_ambient_roster_path(
        lib_num, roster_basis, kind, candidate_set=None):
    if roster_basis not in {"augmented", "replacement"}:
        raise ValueError(f"generated roster basis is not supported: {roster_basis}")
    if kind not in {"receiver_lines", "ambient_candidates"}:
        raise ValueError(f"unknown identity/ambient roster kind: {kind}")
    return os.path.join(
        get_identity_ambient_plan_dir(lib_num, candidate_set),
        f"lib{lib_num}.{roster_basis}_{kind}.txt")


def _identity_ambient_file_record(path, *, allow_empty=False):
    from evidence_files import raw_digest
    path = os.path.abspath(path)
    proposed = plan_inputs.proposed_text(path)
    size = len(proposed.encode("utf-8")) if proposed is not None else os.stat(path).st_size
    return {
        "path": path,
        "size_bytes": size,
        "sha256": (raw_digest(path) if allow_empty and proposed is None
                   else ambient_fit_receipt.digest(path)),
    }


def _selected_reconciliation_candidate(row, candidate_set):
    if _truthy(row.get("reassignment_applied")):
        return True
    if candidate_set == "applied":
        return False
    if candidate_set != "exploratory":
        raise ValueError(
            f"unknown reconciliation candidate set: {candidate_set}")
    proposed = str(row.get("proposed_donor_genotype", "")).strip()
    original = str(row.get("original_demux_assignment", "")).strip()
    current = str(row.get("current_refined_assignment", "")).strip() or original
    if not proposed or _canonical_identity(proposed) in {
            _canonical_identity(original), _canonical_identity(current)}:
        return False
    if str(row.get("proposed_droplet_state", "")).strip() != "SINGLE_CELL":
        return False
    admissibility = str(
        row.get("proposed_biological_admissibility", "")).strip()
    if admissibility not in {
            "BIOLOGICAL_SINGLE_CELL_ALLOWED", "SINGLET_IDENTITY_CANDIDATE"}:
        return False
    confidence = str(row.get("decision_confidence", "")).strip()
    action = str(row.get("final_action", "")).strip()
    return (
        confidence in {"DECISIVE", "STRONG_NOT_AUTOAPPLIED"}
        and action not in {"", "KEEP"}
    )


def prepare_identity_ambient_comparison(lib_num, candidate_set=None):
    """Create the fixed rosters and barcode strata for the four-arm analysis.

    The plan is derived from validated reconciliation decisions plus the actual
    reconciled assignment export. It never changes the demux count/CONDF bundle.
    Arm D is marked not applicable unless an affected original identity is fully
    displaced and removing it changes the ambient donor roster.
    """
    candidate_set = _identity_ambient_candidate_set(candidate_set)
    cache_key = (int(lib_num), candidate_set)
    prepared = plan_inputs.active.get()
    if prepared is not None and cache_key in prepared.contexts:
        return prepared.contexts[cache_key]

    expected_path = get_expected_lines(lib_num)
    original_candidates_path = get_individual_ambient_candidates(lib_num)
    demux_assignments_path = get_demux_prefix(lib_num) + ".assignments"
    demux_samples_path = get_demux_prefix(lib_num) + ".samples"
    reconciled_assignments_path = get_reconciled_assignments_path(lib_num)
    decisions_path = get_reconciled_cells_path(lib_num)
    required = (
        expected_path, original_candidates_path, demux_assignments_path,
        decisions_path, demux_samples_path,
    )
    missing = [path for path in required if not path or not check_file_exists(path)]
    # This headerless export has zero bytes when the decision ledger has no
    # eligible single cells. Its barcode set is verified against that ledger below.
    if not os.path.isfile(reconciled_assignments_path):
        missing.append(reconciled_assignments_path)
    if missing:
        raise FileNotFoundError(
            "four-arm comparison requires completed demux and validated identity "
            "reconciliation inputs; missing: " + ", ".join(str(x) for x in missing))

    input_records = {
        "original_receiver_lines": _identity_ambient_file_record(expected_path),
        "original_ambient_candidates": _identity_ambient_file_record(
            original_candidates_path),
        "demux_assignments": _identity_ambient_file_record(
            demux_assignments_path),
        "validated_reconciled_assignments": _identity_ambient_file_record(
            reconciled_assignments_path, allow_empty=True),
        "reconciled_cells": _identity_ambient_file_record(decisions_path),
        "demux_samples": _identity_ambient_file_record(demux_samples_path),
    }
    plan_fingerprint_payload = {
        "plan_version": IDENTITY_AMBIENT_PLAN_VERSION,
        "candidate_set": candidate_set,
        "inputs": input_records,
    }
    plan_fingerprint = hashlib.sha256(json.dumps(
        plan_fingerprint_payload, sort_keys=True,
        separators=(",", ":")).encode("utf-8")).hexdigest()

    cached = _IDENTITY_AMBIENT_PLAN_CACHE.get(cache_key)
    if cached and cached["plan_fingerprint"] == plan_fingerprint:
        records = cached["plan_artifact_records"]
        try:
            if (all(ambient_fit_receipt.digest(r["path"]) == r["sha256"]
                    for r in records.values()) and
                    _identity_ambient_file_record(cached["context_path"]) == cached["context_record"]):
                if prepared is not None:
                    prepared.contexts[cache_key] = cached
                return dict(cached)
        except (ValueError, OSError):
            pass

    original_receivers = _read_identity_lines(expected_path)
    original_donors = set(_read_identity_lines(original_candidates_path))
    demux_rows = _read_assignment_rows(demux_assignments_path)
    reconciled_rows = _read_assignment_rows(reconciled_assignments_path, allow_empty=True)
    demux_assignments = {
        barcode: row[1] for barcode, row in demux_rows.items()}
    validated_reconciled_assignments = {
        barcode: row[1] for barcode, row in reconciled_rows.items()}
    unexpected_reconciled = sorted(set(reconciled_rows) - set(demux_rows))
    if unexpected_reconciled:
        raise ValueError(
            "validated reconciliation contains barcodes absent from the demux "
            "assignment universe (first 10): "
            + ", ".join(unexpected_reconciled[:10]))

    # Keep the cell universe identical in A/B/C/D. The validated compatibility
    # export intentionally excludes technical multiplets, so using it directly
    # would confound assignment changes with barcode removal. Arms C/D instead
    # overlay every validated single-cell identity onto the original demux rows
    # and preserve all other rows unchanged.
    reconciled_assignments = dict(demux_assignments)
    reconciled_assignments.update(validated_reconciled_assignments)
    comparison_assignments_path = (
        get_identity_ambient_reconciled_assignments_path(
            lib_num, candidate_set))
    comparison_lines = []
    for barcode, demux_row in demux_rows.items():
        reconciled_row = reconciled_rows.get(barcode)
        # Reconciliation may describe a homotetraploid as A+A. That notation
        # remains in the reconciliation records, but the CellBouncer comparison
        # ledger must carry its donor identity A and type S.
        biological_identity = (
            reconciled_row[1] if reconciled_row is not None else demux_row[1])
        identity = _canonical_identity(biological_identity)
        if not identity:
            raise ValueError(
                f"empty reconciled genotype identity for barcode {barcode}")
        assignment_type = "D" if "+" in identity else "S"
        # A/B/C/D are a controlled identity/roster experiment. CellBouncer
        # uses assignment LLRs as statistical weights, so carrying a changed
        # reconciliation score into C/D would confound the identity contrast.
        # Preserve the original demux score for every barcode in every arm.
        score = demux_row[3]
        comparison_lines.append(
            "\t".join((barcode, identity, assignment_type, score)))
    with _open_text_auto(decisions_path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required_fields = {
            "barcode", "original_demux_assignment", "proposed_donor_genotype",
            "reconciled_donor_genotype", "reconciled_droplet_state", "proposed_droplet_state",
            "proposed_biological_admissibility", "final_action",
            "decision_confidence", "reassignment_applied",
            "explicit_multiplet_evidence", "occupancy_resolution_status",
            "library_exchange_evidence_eligible", "event_id",
        }
        missing_fields = required_fields - set(reader.fieldnames or [])
        if missing_fields:
            raise ValueError(
                f"reconciliation decision schema missing {sorted(missing_fields)}: "
                f"{decisions_path}")
        decision_rows = {}
        for row in reader:
            barcode = str(row.get("barcode", "")).strip()
            if not barcode:
                raise ValueError(
                    f"reconciliation decision row has an empty barcode: {decisions_path}")
            if barcode in decision_rows:
                raise ValueError(
                    f"duplicate reconciliation decision barcode {barcode}: "
                    f"{decisions_path}")
            decision_rows[barcode] = row

    decision_only_barcodes = sorted(set(decision_rows) - set(demux_assignments))
    if decision_only_barcodes:
        raise ValueError(
            "reconciliation decisions contain barcodes absent from the demux "
            "assignment universe (first 10): "
            + ", ".join(decision_only_barcodes[:10]))
    for barcode, row in decision_rows.items():
        recorded_original = str(
            row.get("original_demux_assignment", "")).strip()
        if (not recorded_original or
                _canonical_identity(recorded_original) !=
                _canonical_identity(demux_assignments[barcode])):
            raise ValueError(
                f"reconciliation decision/demux original identity mismatch for "
                f"{barcode}: {recorded_original!r} != "
                f"{demux_assignments[barcode]!r}")
    from identity_reconciliation_common import clean
    expected_single = {bc for bc, row in decision_rows.items()
                       if row["reconciled_droplet_state"] == "SINGLE_CELL" and clean(row["reconciled_donor_genotype"])}
    mismatched = expected_single.symmetric_difference(validated_reconciled_assignments)
    if mismatched:
        raise ValueError(
            f"lib{lib_num}: reconciliation assignment export contains {len(validated_reconciled_assignments)} "
            f"barcodes; expected {len(expected_single)} eligible single cells from the decision ledger. "
            f"Mismatched barcodes (first 10): {', '.join(sorted(mismatched)[:10])}")
    for barcode, identity in validated_reconciled_assignments.items():
        recorded_final = str(
            decision_rows[barcode].get("reconciled_donor_genotype", "")).strip()
        if (_canonical_identity(recorded_final) !=
                _canonical_identity(identity)):
            raise ValueError(
                f"reconciliation decision/export final identity mismatch for "
                f"{barcode}: {recorded_final!r} != {identity!r}")
    for barcode, row in decision_rows.items():
        if not _truthy(row.get("reassignment_applied")):
            continue
        if barcode not in validated_reconciled_assignments:
            raise ValueError(
                f"applied reconciliation decision is absent from the validated "
                f"single-cell assignment export: {barcode}")

    _write_if_changed(
        comparison_assignments_path, "\n".join(comparison_lines) + "\n")
    selected_rows = {}
    selected_source_identities = set()
    selected_candidates = set()
    for barcode, row in decision_rows.items():
        if not barcode or not _selected_reconciliation_candidate(row, candidate_set):
            continue
        original = (
            str(row.get("original_demux_assignment", "")).strip()
            or demux_assignments.get(barcode, "")
        )
        proposed = str(row.get("proposed_donor_genotype", "")).strip()
        reconciled = (
            str(row.get("reconciled_donor_genotype", "")).strip()
            or reconciled_assignments.get(barcode, "")
        )
        selected_rows[barcode] = row
        if original:
            selected_source_identities.add(_canonical_identity(original))
        candidate_identities = (
            (reconciled,) if candidate_set == "applied" else
            (proposed, reconciled))
        for identity in candidate_identities:
            if identity:
                selected_candidates.add(identity)

    # Every identity actually present after reconciliation must propagate even
    # if its decision row is not selected by the candidate filter.
    final_receivers = list(dict.fromkeys(reconciled_assignments.values()))
    final_receiver_keys = {_canonical_identity(x) for x in final_receivers}
    original_receiver_keys = {_canonical_identity(x) for x in original_receivers}
    actual_new_receivers = [
        identity for identity in final_receivers
        if _canonical_identity(identity) not in original_receiver_keys
    ]
    selected_candidates.update(actual_new_receivers)

    # Fixed groups: all cells from an affected source population, all cells
    # finally assigned to candidate identities, and every selected proposal row.
    candidate_keys = {_canonical_identity(x) for x in selected_candidates}
    scrutiny = set(selected_rows)
    scrutiny.update(
        barcode for barcode, identity in demux_assignments.items()
        if _canonical_identity(identity) in selected_source_identities)
    scrutiny.update(
        barcode for barcode, identity in reconciled_assignments.items()
        if _canonical_identity(identity) in candidate_keys)

    # Full displacement is deliberately strict: every original cell must be in
    # the reconciled export, none may retain the source identity, and all must
    # converge on one replacement identity.
    displaced = {}
    for source_key in sorted(selected_source_identities):
        source_barcodes = [
            barcode for barcode, identity in demux_assignments.items()
            if _canonical_identity(identity) == source_key
        ]
        if not source_barcodes or any(
                barcode not in reconciled_assignments for barcode in source_barcodes):
            continue
        replacements = {
            _canonical_identity(reconciled_assignments[barcode])
            for barcode in source_barcodes
        }
        if source_key not in replacements and len(replacements) == 1:
            displaced[source_key] = next(iter(replacements))

    augmented_receivers = list(original_receivers)
    for identity in final_receivers:
        if _canonical_identity(identity) not in {
                _canonical_identity(x) for x in augmented_receivers}:
            augmented_receivers.append(identity)
    augmented_donors = set(original_donors)
    for identity in (*final_receivers, *selected_candidates):
        augmented_donors.update(_identity_components(identity))

    # Production safety invariant: the applied roster may gain a donor only
    # through an applied reconciliation row or an identity actually present in
    # the validated final assignment export. Cell-level alternative candidates
    # are not library-level evidence that a donor was physically present.
    applied_added_donors = set()
    for row in selected_rows.values():
        if not _truthy(row.get("reassignment_applied")):
            continue
        applied_added_donors.update(_identity_components(
            str(row.get("reconciled_donor_genotype", "")).strip()))
    final_receiver_donors = set()
    for identity in final_receivers:
        final_receiver_donors.update(_identity_components(identity))
    if candidate_set == "applied":
        ungrounded = sorted(
            donor for donor in augmented_donors - original_donors
            if donor not in applied_added_donors and
            donor not in final_receiver_donors)
        if ungrounded:
            raise ValueError(
                f"lib{lib_num} applied ambient roster contains donors without "
                "an applied reconciliation or validated final receiver: "
                + ", ".join(ungrounded))

    replacement_receivers = [
        identity for identity in augmented_receivers
        if _canonical_identity(identity) not in displaced
    ]
    retained_receiver_donors = set()
    for identity in replacement_receivers:
        retained_receiver_donors.update(_identity_components(identity))
    displaced_source_components = set()
    for source_identity in displaced:
        displaced_source_components.update(_identity_components(source_identity))
    removable_displaced_components = (
        displaced_source_components - retained_receiver_donors)
    # Arm D removes only donor components made obsolete by a fully displaced
    # source. Keep selected-but-not-final comparison candidates so C->D is not
    # confounded by unrelated candidate removal.
    replacement_donors = (
        set(augmented_donors) - removable_displaced_components)
    replacement_eligible = bool(removable_displaced_components)

    sample_names = set(_read_identity_lines(get_demux_prefix(lib_num) + ".samples"))
    unknown = sorted(augmented_donors - sample_names)
    if unknown:
        raise ValueError(
            f"lib{lib_num} reconciliation ambient candidates absent from the "
            f"demux/VCF sample universe: {', '.join(unknown)}")

    plan_dir = get_identity_ambient_plan_dir(lib_num, candidate_set)
    augmented_receiver_path = _identity_ambient_roster_path(
        lib_num, "augmented", "receiver_lines", candidate_set)
    augmented_candidates_path = _identity_ambient_roster_path(
        lib_num, "augmented", "ambient_candidates", candidate_set)
    replacement_receiver_path = _identity_ambient_roster_path(
        lib_num, "replacement", "receiver_lines", candidate_set)
    replacement_candidates_path = _identity_ambient_roster_path(
        lib_num, "replacement", "ambient_candidates", candidate_set)
    _write_if_changed(
        augmented_receiver_path,
        "".join(f"{identity}\n" for identity in augmented_receivers))
    _write_if_changed(
        augmented_candidates_path,
        "".join(f"{identity}\n" for identity in sorted(augmented_donors)))
    if replacement_eligible:
        _write_if_changed(
            replacement_receiver_path,
            "".join(f"{identity}\n" for identity in replacement_receivers))
        _write_if_changed(
            replacement_candidates_path,
            "".join(f"{identity}\n" for identity in sorted(replacement_donors)))

    # Human-auditable donor provenance. This deliberately records roster-level
    # evidence rather than merely listing the candidates emitted to the solver.
    # In applied mode every added donor must show applied or validated-final
    # support; exploratory-only alternatives are labelled explicitly.
    provenance_evidence = {}
    for barcode, row in selected_rows.items():
        provenance_fields = (
            ("reconciled_donor_genotype",)
            if candidate_set == "applied" else
            ("proposed_donor_genotype", "reconciled_donor_genotype"))
        identities = {
            str(row.get(field, "")).strip()
            for field in provenance_fields
            if str(row.get(field, "")).strip()
        }
        components = set()
        for identity in identities:
            components.update(_identity_components(identity))
        for donor in components:
            evidence = provenance_evidence.setdefault(donor, {
                "barcodes": set(), "applied_barcodes": set(),
                "unapplied_barcodes": set(), "confidences": set(),
                "event_ids": set(), "source_identities": set(),
            })
            evidence["barcodes"].add(barcode)
            if _truthy(row.get("reassignment_applied")):
                evidence["applied_barcodes"].add(barcode)
            else:
                evidence["unapplied_barcodes"].add(barcode)
            confidence = str(row.get("decision_confidence", "")).strip()
            if confidence:
                evidence["confidences"].add(confidence)
            event_id = str(row.get("event_id", "")).strip()
            if event_id:
                evidence["event_ids"].add(event_id)
            evidence["source_identities"].update(identities)

    final_receiver_cell_counts = {donor: 0 for donor in augmented_donors}
    for identity in reconciled_assignments.values():
        for donor in _identity_components(identity):
            if donor in final_receiver_cell_counts:
                final_receiver_cell_counts[donor] += 1

    provenance_path = get_identity_ambient_candidate_provenance_path(
        lib_num, candidate_set)
    provenance_lines = [
        "donor\troster_status\tinclusion_reason\tselected_rows"
        "\tapplied_rows\tunapplied_exploratory_rows\tfinal_receiver_cells"
        "\tdecision_confidences\tevent_ids\tsource_identities"
    ]
    for donor in sorted(augmented_donors):
        evidence = provenance_evidence.get(donor, {})
        applied_count = len(evidence.get("applied_barcodes", ()))
        unapplied_count = len(evidence.get("unapplied_barcodes", ()))
        final_count = final_receiver_cell_counts.get(donor, 0)
        if donor in original_donors:
            roster_status = "original"
            inclusion_reason = "original_library_ambient_candidate"
        elif applied_count:
            roster_status = "added"
            inclusion_reason = "applied_reconciliation"
        elif final_count:
            roster_status = "added"
            inclusion_reason = "validated_final_receiver"
        else:
            roster_status = "added_exploratory"
            inclusion_reason = "unapplied_exploratory_candidate"
        provenance_lines.append("\t".join((
            donor,
            roster_status,
            inclusion_reason,
            str(len(evidence.get("barcodes", ()))),
            str(applied_count),
            str(unapplied_count),
            str(final_count),
            ";".join(sorted(evidence.get("confidences", ()))) or "NA",
            ";".join(sorted(evidence.get("event_ids", ()))) or "NA",
            ";".join(sorted(evidence.get("source_identities", ()))) or "NA",
        )))
    _write_if_changed(provenance_path, "\n".join(provenance_lines) + "\n")

    scrutiny_rows = []
    all_barcodes = sorted(set(demux_assignments) | set(reconciled_assignments))
    for barcode in all_barcodes:
        demux_identity = demux_assignments.get(barcode, "")
        reconciled_identity = reconciled_assignments.get(barcode, "")
        changed = bool(
            demux_identity and reconciled_identity and
            _canonical_identity(demux_identity) != _canonical_identity(reconciled_identity))
        selected = barcode in selected_rows
        scrutinized = barcode in scrutiny
        stratum = (
            "changed_target" if changed else
            "scrutinized_other" if scrutinized else
            "background"
        )
        row = selected_rows.get(barcode, {})
        scrutiny_rows.append({
            "barcode": barcode,
            "demux_identity": demux_identity or "NA",
            "reconciled_identity": reconciled_identity or "NA",
            "proposed_identity": str(
                row.get("proposed_donor_genotype", "")).strip() or "NA",
            "selected_candidate_row": int(selected),
            "reassignment_applied": int(
                _truthy(row.get("reassignment_applied"))),
            "changed": int(changed),
            "scrutinized": int(scrutinized),
            "stratum": stratum,
            "transition": f"{demux_identity or 'NA'} -> {reconciled_identity or 'NA'}",
            "event_id": str(row.get("event_id", "")).strip() or "NA",
            "decision_confidence": str(
                row.get("decision_confidence", "")).strip() or "NA",
        })
    scrutiny_path = get_identity_ambient_scrutiny_path(lib_num, candidate_set)
    output = [
        "barcode\tdemux_identity\treconciled_identity\tproposed_identity"
        "\tselected_candidate_row\treassignment_applied\tchanged\tscrutinized"
        "\tstratum\ttransition\tevent_id\tdecision_confidence"
    ]
    output.extend("\t".join(str(row[key]) for key in (
        "barcode", "demux_identity", "reconciled_identity", "proposed_identity",
        "selected_candidate_row", "reassignment_applied", "changed", "scrutinized",
        "stratum", "transition", "event_id", "decision_confidence"))
        for row in scrutiny_rows)
    _write_if_changed(scrutiny_path, "\n".join(output) + "\n")

    plan_artifact_paths = {
        "reconciled_assignments": comparison_assignments_path,
        "scrutiny_cells": scrutiny_path,
        "ambient_candidate_provenance": provenance_path,
        "augmented_receiver_lines": augmented_receiver_path,
        "augmented_ambient_candidates": augmented_candidates_path,
    }
    if replacement_eligible:
        plan_artifact_paths.update({
            "replacement_receiver_lines": replacement_receiver_path,
            "replacement_ambient_candidates": replacement_candidates_path,
        })
    plan_artifact_records = {
        name: _identity_ambient_file_record(path)
        for name, path in plan_artifact_paths.items()
    }

    context = {
        "schema_version": 2,
        "plan_version": IDENTITY_AMBIENT_PLAN_VERSION,
        "plan_fingerprint": plan_fingerprint,
        "input_records": input_records,
        "plan_artifact_records": plan_artifact_records,
        "library": int(lib_num),
        "candidate_set": candidate_set,
        "demux_assignments": demux_assignments_path,
        "validated_reconciled_assignments": reconciled_assignments_path,
        "reconciled_assignments": comparison_assignments_path,
        "reconciled_cells": decisions_path,
        "scrutiny_cells": scrutiny_path,
        "ambient_candidate_provenance": provenance_path,
        "original_receiver_lines": expected_path,
        "original_ambient_candidates": original_candidates_path,
        "augmented_receiver_lines": augmented_receiver_path,
        "augmented_ambient_candidates": augmented_candidates_path,
        "replacement_receiver_lines": (
            replacement_receiver_path if replacement_eligible else ""),
        "replacement_ambient_candidates": (
            replacement_candidates_path if replacement_eligible else ""),
        "n_original_receivers": len(original_receivers),
        "n_original_candidates": len(original_donors),
        "n_augmented_receivers": len(augmented_receivers),
        "n_augmented_candidates": len(augmented_donors),
        "n_replacement_receivers": (
            len(replacement_receivers) if replacement_eligible else 0),
        "n_replacement_candidates": (
            len(replacement_donors) if replacement_eligible else 0),
        "n_scrutinized": len(scrutiny),
        "n_changed": sum(int(row["changed"]) for row in scrutiny_rows),
        "n_comparison_barcodes": len(reconciled_assignments),
        "n_validated_single_cell_barcodes": len(
            validated_reconciled_assignments),
        "n_preserved_non_single_cell_barcodes": (
            len(reconciled_assignments) -
            len(validated_reconciled_assignments)),
        "assignment_score_basis": "original_demux_all_arms",
        "n_background": sum(
            row["stratum"] == "background" for row in scrutiny_rows),
        "selected_candidate_identities": sorted(
            selected_candidates, key=_canonical_identity),
        "added_candidate_components": sorted(augmented_donors - original_donors),
        "fully_displaced_identity_map": displaced,
        "removed_candidate_components": sorted(
            removable_displaced_components),
        "replacement_arm_eligible": replacement_eligible,
        "replacement_arm_skip_reason": (
            "" if replacement_eligible else
            "no fully displaced source changed the ambient donor roster"),
    }
    context_path = get_identity_ambient_context_path(lib_num, candidate_set)
    _write_if_changed(
        context_path, json.dumps(context, indent=2, sort_keys=True) + "\n")
    context["context_path"] = context_path
    context["plan_dir"] = plan_dir
    context["context_record"] = _identity_ambient_file_record(context_path)
    if prepared is None:
        _IDENTITY_AMBIENT_PLAN_CACHE[cache_key] = dict(context)
    else:
        prepared.contexts[cache_key] = context
    return dict(context)


def identity_ambient_arm_inputs(lib_num, assignment_source):
    """Return concrete assignment/receiver/donor inputs for one arm."""
    if assignment_source not in IDENTITY_AMBIENT_ARMS:
        raise ValueError(f"not a reconciliation four-arm source: {assignment_source}")
    return _ambient_arm_inputs_from_context(prepare_identity_ambient_comparison(lib_num), assignment_source)


def _ambient_arm_inputs_from_context(context, assignment_source):
    spec = IDENTITY_AMBIENT_ARMS[assignment_source]
    roster_basis = spec["roster_basis"]
    if roster_basis == "original":
        receiver = context["original_receiver_lines"]
        candidates = context["original_ambient_candidates"]
    elif roster_basis == "augmented":
        # Arm B changes only ambient donors; Arm C also admits actual final
        # receiver identities. This preserves the planned factorial contrast.
        receiver = (
            context["original_receiver_lines"]
            if assignment_source == "demux_augmented" else
            context["augmented_receiver_lines"]
        )
        candidates = context["augmented_ambient_candidates"]
    else:
        if not context["replacement_arm_eligible"]:
            return None
        receiver = context["replacement_receiver_lines"]
        candidates = context["replacement_ambient_candidates"]
    return {
        **spec,
        "assignment_source": assignment_source,
        "assignments": (
            context["demux_assignments"]
            if spec["assignment_basis"] == "demux" else
            context["reconciled_assignments"]),
        "receiver_lines": receiver,
        "ambient_candidates": candidates,
        "scrutiny_cells": context["scrutiny_cells"],
        "context_path": context["context_path"],
        "candidate_set": context["candidate_set"],
        "plan_fingerprint": context["plan_fingerprint"],
        "replacement_arm_eligible": context["replacement_arm_eligible"],
        "replacement_arm_skip_reason": context["replacement_arm_skip_reason"],
    }


def load_individual_to_species_map():
    """Load panel metadata as individual -> species and species-name set."""
    if not os.path.isfile(PANEL_METADATA):
        raise FileNotFoundError(f"panel_metadata not found: {PANEL_METADATA}")
    mapping = {}
    species = set()
    with open(PANEL_METADATA, "r") as f:
        header = f.readline().rstrip("\n").split("\t")
        try:
            indiv_col = header.index("indiv_id")
            species_col = header.index("species")
        except ValueError:
            # Fallback for two-column files without the exact header names.
            indiv_col, species_col = 0, 1
            if len(header) >= 2 and header[0] != "indiv_id":
                mapping[header[indiv_col]] = header[species_col]
                species.add(header[species_col])
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) <= max(indiv_col, species_col):
                continue
            indiv = parts[indiv_col].strip()
            sp = parts[species_col].strip()
            if indiv and sp:
                mapping[indiv] = sp
                species.add(sp)
    return mapping, species


collapse_expected_lines_to_species = legacy.collapse_expected_lines_to_species


get_species_expected_lines = legacy.get_species_expected_lines


def get_bam_path(lib_num):
    """Return path to the BAM file for a library.

    Checks multiple known locations in order of preference.
    """
    lib_dir = get_lib_dir(lib_num)
    candidates = [
        os.path.join(lib_dir, "gex.bam"),
        os.path.join(lib_dir, "Aligned.sortedByCoord.out.bam"),
        os.path.join(lib_dir, "outs", "possorted_bam.bam"),
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
    return None


def _identity_ambient_contam_dir(
        lib_num, cond_abbrev, candidate_set, assignment_source):
    return os.path.join(
        get_demux_dir(lib_num), "contamination", cond_abbrev,
        IDENTITY_AMBIENT_DIRNAME, str(candidate_set), assignment_source)


def get_contam_dir(lib_num, cond_abbrev, assignment_source="demux"):
    """Return the output directory for a specific condition/library pair."""
    base = os.path.join(get_demux_dir(lib_num), "contamination", cond_abbrev)
    if assignment_source == "demux":
        return base
    if assignment_source == "reconciled":
        return os.path.join(base, "reconciled")
    if assignment_source in IDENTITY_AMBIENT_ARMS:
        return _identity_ambient_contam_dir(
            lib_num, cond_abbrev, _identity_ambient_candidate_set(),
            assignment_source)
    raise ValueError(f"unknown contamination assignment source: {assignment_source}")


def get_contam_prefix(lib_num, cond_abbrev, assignment_source="demux"):
    """Return the output prefix for a specific condition/library pair."""
    return os.path.join(get_contam_dir(lib_num, cond_abbrev, assignment_source),
                        f"lib{lib_num}_demuxed")


def _identity_ambient_required_output_suffixes(
        cond_abbrev, include_assignment_sidecar=True):
    required = [
        ".contam_rate", ".contam_prof", ".allele_ratio",
        ".contam_diagnostics.tsv", ".cell_source_profile.tsv",
        ".profile_fit_diagnostics.tsv", ".condf_coverage.tsv",
        ".run_contract.json", ".decontam.assignments",
    ]
    if include_assignment_sidecar:
        required.append(".assignments")
    cond = COND_BY_ABBREV.get(cond_abbrev)
    if cond and cond.get("runner") == "geometry_gated":
        required.extend((".geometry_gate_audit.tsv", ".ambient_endpoint_profile.tsv",
                         ".ambient_selected_state.tsv"))
    return tuple(required)


def _reusable_legacy_arm_a_prefix(lib_num, cond_abbrev):
    """Return a complete pre-applied Arm A prefix, if one exists.

    Arm A uses original demux assignments and the original ambient roster, so
    its numerical inputs are independent of candidate-set selection. Older
    releases nevertheless stored it below the candidate-set directory. This
    read-only resolver lets the applied plan reuse that completed calculation.
    """
    cond = COND_BY_ABBREV[cond_abbrev]
    inputs = identity_ambient_arm_inputs(lib_num, "demux_original")
    for legacy_set in ("supported", "exploratory"):
        prefix = os.path.join(_identity_ambient_contam_dir(
            lib_num, cond_abbrev, legacy_set, "demux_original"), f"lib{lib_num}_demuxed")
        spec = _ambient_arm_fit_spec(lib_num, cond, "demux_original", inputs=inputs,
                                     output_prefix=prefix)
        if ambient_fit_receipt.ready(spec):
            return prefix
    return None


def materialize_reusable_identity_ambient_arm_a(lib_num, cond_abbrev):
    """Copy only a verified numerical generation, then bind its current annotation."""
    import fcntl
    import shutil
    if _identity_ambient_candidate_set() != "applied":
        return None
    cond = COND_BY_ABBREV[cond_abbrev]
    spec = _ambient_arm_fit_spec(lib_num, cond, "demux_original")
    if ambient_fit_receipt.ready(spec, refresh=True):
        return None
    source = _reusable_legacy_arm_a_prefix(lib_num, cond_abbrev)
    if not source:
        return None
    Path(spec["lock"]).parent.mkdir(parents=True, exist_ok=True)
    with open(spec["lock"], "a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        source_spec = _ambient_arm_fit_spec(lib_num, cond, "demux_original", output_prefix=source)
        if not ambient_fit_receipt.ready(source_spec, refresh=True) or ambient_fit_receipt.ready(spec):
            return None
        source_receipt = json.loads(Path(source_spec["receipt"]).read_text())
        for suffix, destination in spec["outputs"].items():
            tmp = destination + "." + uuid4().hex
            try:
                shutil.copyfile(source_spec["outputs"][suffix], tmp)
                if ambient_fit_receipt.digest(tmp) != source_receipt["outputs"][suffix]:
                    raise ValueError("Arm A source changed during adoption")
                os.replace(tmp, destination)
            finally:
                Path(tmp).unlink(missing_ok=True)
        ambient_fit_receipt.seal(dict(spec, adopted=True), source_receipt["key"])
    return source


def resolve_contam_assignment_sources(value):
    """Expand the user-facing contamination assignment-source selection."""
    if value == "both":
        return list(CONTAM_ASSIGNMENT_SOURCES)
    if value in CONTAM_ASSIGNMENT_SOURCES:
        return [value]
    if value == IDENTITY_AMBIENT_SELECTOR:
        return list(IDENTITY_AMBIENT_ARM_ORDER)
    raise ValueError(f"unknown contamination assignment source: {value}")


def get_contam_assignments_path(lib_num, assignment_source):
    """Return the assignment file used by one contamination-estimator run."""
    if assignment_source in IDENTITY_AMBIENT_ARMS:
        inputs = identity_ambient_arm_inputs(lib_num, assignment_source)
        if inputs is None:
            raise ValueError(
                f"{assignment_source} is not applicable to lib{lib_num}")
        return inputs["assignments"]
    if assignment_source == "demux":
        return get_demux_prefix(lib_num) + ".assignments"
    if assignment_source == "reconciled":
        return get_reconciled_assignments_path(lib_num)
    raise ValueError(f"unknown contamination assignment source: {assignment_source}")


def contam_source_applicable(lib_num, assignment_source):
    """Return (applicable, reason) for a selected contamination source/arm."""
    if assignment_source != "reconciled_replacement":
        return True, ""
    inputs = identity_ambient_arm_inputs(lib_num, assignment_source)
    if inputs is None:
        context = prepare_identity_ambient_comparison(lib_num)
        return False, context["replacement_arm_skip_reason"]
    return True, ""


def get_empty_drops_indiv(lib_num):
    """Return path to individual-level empty drops ambient profile.

    Output lives at the raw prefix since tet_ambient_profile runs on raw
    (unfiltered) barcode counts.
    """
    out_dir = get_demux_dir(lib_num)
    raw_prefix = os.path.join(out_dir, f"lib{lib_num}_raw")
    return raw_prefix + ".contam_prof_empty"


get_empty_drops_species = legacy.get_empty_drops_species


def get_species_counts(lib_num):
    """Return path to species-diagnostic counts file."""
    return get_demux_prefix(lib_num) + ".species_counts"


def get_species_condf(lib_num):
    """Return path to species condf file alongside species_counts."""
    return get_demux_prefix(lib_num) + ".species_condf"


def get_library_analysis_dir(lib_num, name):
    """Return a shallow per-library analysis folder inside demux_nomito."""
    return os.path.join(get_demux_dir(lib_num), name)


def get_audit_root():
    """Return the root for post-hoc QC/swap-audit outputs."""
    return AUDIT_ROOT


def get_hybrid_root():
    """Return the root for post-hoc hybrid reconciliation outputs."""
    return HYBRID_ROOT


def get_mt_fusion_root():
    """Return the root for mitochondrial fusion-ratio outputs."""
    return MT_FUSION_ROOT


def get_mt_rna_ambient_variant(args):
    """Return the MT output namespace for one optional RNA ambient input.

    Historical MT paths stay byte-for-byte unchanged when the covariate is
    disabled.  Enabled runs are isolated by condition and assignment source;
    controlled four-arm runs additionally include the reconciliation candidate
    set because ``applied`` and ``exploratory`` are different scientific plans.
    """
    if args is None or not args.mt_rna_ambient_condition:
        return None
    condition = str(args.mt_rna_ambient_condition)
    source = str(args.mt_rna_ambient_assignment_source)
    leaf = source
    if source in IDENTITY_AMBIENT_ARMS:
        leaf = f"{source}__{_identity_ambient_candidate_set()}"
    leaf += f"__mt-{args.mt_assignment_source}"
    return os.path.join("rna_ambient", condition, leaf)


def get_mt_lib_dir(lib_num, args=None):
    base = os.path.join(get_mt_fusion_root(), f"lib{lib_num}")
    variant = get_mt_rna_ambient_variant(args)
    return os.path.join(base, variant) if variant else base


def get_mt_prefix(lib_num, args=None):
    return os.path.join(get_mt_lib_dir(lib_num, args), f"lib{lib_num}")


def get_mt_ratio_path(lib_num, args=None):
    return get_mt_prefix(lib_num, args) + ".mt_ratio.tsv"


def get_mt_profile_path(lib_num, args=None):
    return get_mt_prefix(lib_num, args) + ".mt_profile.tsv.gz"


def get_mt_qc_path(lib_num, args=None):
    return get_mt_prefix(lib_num, args) + ".mt_qc.tsv"


def get_refined_simple_assignments_path(lib_num):
    return os.path.join(TETRA_REFINE_ROOT, f"lib{lib_num}", f"lib{lib_num}.assignments_refined")


def _expand_mt_template(template, lib_num):
    if not template:
        return None
    return template.format(lib=lib_num, lib_num=lib_num, library=f"lib{lib_num}")


def get_mt_bam_path(lib_num, args):
    if args.mt_bam_template:
        return _expand_mt_template(args.mt_bam_template, lib_num)
    return get_bam_path(lib_num)


def get_mt_library_id(lib_num, args):
    return _expand_mt_template(args.mt_library_id_template, lib_num)


def get_mt_rna_ambient_path(lib_num, args):
    """Return the selected RNA contamination-rate covariate for MT analysis."""
    if not args.mt_rna_ambient_condition:
        return None
    return get_contam_prefix(
        lib_num, args.mt_rna_ambient_condition,
        args.mt_rna_ambient_assignment_source) + ".contam_rate"


def get_mt_rna_ambient_provenance_path(lib_num, args):
    return get_mt_prefix(lib_num, args) + ".rna_ambient_source.json"


def get_mt_rna_ambient_job_id(lib_num, args, contam_job_ids):
    """Return the exact freshly submitted CONTAM job consumed by MT, if any."""
    if not args.mt_rna_ambient_condition:
        return None
    return contam_job_ids.get((
        args.mt_rna_ambient_condition,
        args.mt_rna_ambient_assignment_source,
        lib_num,
    ))


def get_mt_rna_ambient_provenance(lib_num, args):
    """Return the exact current RNA-ambient input contract for one MT run.

    Four-arm inputs are accepted only when their completion contract matches
    the current reconciliation plan. File digests make a same-plan estimator
    rerun visible to MT rather than silently reusing ratios made from old rates.
    """
    rate_path = get_mt_rna_ambient_path(lib_num, args)
    if not rate_path:
        return None
    if not check_file_exists(rate_path):
        raise FileNotFoundError(
            f"RNA ambient contam_rate missing or empty: {rate_path}")
    source = args.mt_rna_ambient_assignment_source
    provenance = {
        "schema_version": 1,
        "library": int(lib_num),
        "condition": args.mt_rna_ambient_condition,
        "assignment_source": source,
        "mt_assignment_source": args.mt_assignment_source,
        "mt_assignments": _identity_ambient_file_record(
            get_mt_assignments_path(lib_num, args)),
        "rna_ambient_qc_max": args.mt_rna_ambient_max,
        "candidate_set": "",
        "plan_fingerprint": "",
        "contam_rate": _identity_ambient_file_record(rate_path),
        "arm_contract": None,
    }
    if source in IDENTITY_AMBIENT_ARMS:
        if not check_output_exists(
                lib_num, args.mt_rna_ambient_condition, source):
            raise ValueError(
                f"RNA ambient arm {source} is incomplete or belongs to a stale "
                f"comparison plan for lib{lib_num}")
        arm_inputs = identity_ambient_arm_inputs(lib_num, source)
        if arm_inputs is None:
            raise ValueError(
                f"RNA ambient arm {source} is not applicable to lib{lib_num}")
        arm_contract = get_contam_prefix(
            lib_num, args.mt_rna_ambient_condition,
            source) + ".identity_ambient_arm.tsv"
        provenance.update({
            "candidate_set": arm_inputs["candidate_set"],
            "plan_fingerprint": arm_inputs["plan_fingerprint"],
            "arm_contract": _identity_ambient_file_record(arm_contract),
        })
    return provenance


def mt_outputs_complete(lib_num, args):
    """Return whether MT outputs match the currently selected RNA covariate."""
    outputs = (
        get_mt_ratio_path(lib_num, args),
        get_mt_profile_path(lib_num, args),
        get_mt_qc_path(lib_num, args),
    )
    if not all(check_file_exists(path) for path in outputs):
        return False
    if not args.mt_rna_ambient_condition:
        # Preserve the historical completion contract exactly when RNA
        # contamination is not requested.
        return True
    provenance_path = get_mt_rna_ambient_provenance_path(lib_num, args)
    if not check_file_exists(provenance_path):
        return False
    try:
        with open(provenance_path, "r", encoding="utf-8") as handle:
            observed = json.load(handle)
        return observed == get_mt_rna_ambient_provenance(lib_num, args)
    except (OSError, ValueError, TypeError, json.JSONDecodeError):
        return False


def _normalize_mt_manifest_library_id(value):
    """Return a numeric library ID for manifest keys like 7, 07, or lib7."""
    text = str(value).strip()
    if text.lower().startswith("lib"):
        text = text[3:]
    if not text.isdigit():
        return None
    return int(text)


def get_mt_manifest_library_numbers(site_manifest):
    """Return library numbers that have at least one row in the MT ratio manifest."""
    libraries = set()
    with open(site_manifest, "r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "library_id" not in reader.fieldnames:
            raise ValueError(
                f"MT site manifest is missing required library_id column: {site_manifest}")
        for row in reader:
            lib_num = _normalize_mt_manifest_library_id(row.get("library_id", ""))
            if lib_num is not None:
                libraries.add(lib_num)
    return libraries


def get_identity_reconciliation_root():
    return IDENTITY_RECONCILIATION_ROOT


def get_reconciled_cells_path(lib_num):
    return os.path.join(
        get_identity_reconciliation_root(), "decisions",
        f"lib{lib_num}.reconciled_cells.tsv.gz")


def get_reconciled_assignments_path(lib_num):
    return os.path.join(
        get_identity_reconciliation_root(), "decisions",
        f"lib{lib_num}.reconciled_single_cell.assignments")


def get_downstream_eligible_cells_path(lib_num):
    return os.path.join(get_identity_reconciliation_root(), "final_assignments",
                        f"lib{lib_num}.downstream_eligible_cells.tsv.gz")


def get_downstream_eligible_assignments_path(lib_num):
    return os.path.join(get_identity_reconciliation_root(), "final_assignments",
                        f"lib{lib_num}.downstream_eligible.assignments")


def _mt_single_cell_product(lib_num, suffix, *, pending_release=False):
    root = Path(get_identity_reconciliation_root())
    final = root / "final_assignments"
    strict = final / f"lib{lib_num}.confirmed_single_cell{suffix}"
    if pending_release or strict.is_file():
        return str(strict)
    # Earlier releases validated SINGLE_CELL for every eligible row. Pin that
    # old generation instead of relying on a public link that could move.
    current = root / "aggregate" / ".identity_releases" / "current"
    try:
        generation = current.resolve(strict=True)
        from identity_release_receipts import RECEIPT
        record = json.loads((generation / "aggregate" / RECEIPT).read_text())
        legacy_name = f"lib{lib_num}.downstream_eligible{suffix}"
        if (not record["source"].get("donor_release_method")
                and f"final_assignments/{legacy_name}" in record["products"]):
            return str(generation / "final_assignments" / legacy_name)
    except (FileNotFoundError, KeyError, ValueError):
        pass
    return str(strict)


def get_mt_assignments_path(lib_num, args, prefer_future_refined=False):
    # Final MT analysis should consume the adjudicated single-cell identity product.
    # Explicit demux/refined modes remain available only for deliberate comparison runs.
    source = args.mt_assignment_source
    if source in ("auto", "reconciled"):
        return _mt_single_cell_product(lib_num, ".assignments", pending_release=prefer_future_refined)
    if source == "demux":
        return get_demux_prefix(lib_num) + ".assignments"
    if source == "refined":
        return get_refined_simple_assignments_path(lib_num)
    raise ValueError(f"unknown MT assignment source: {source}")


def get_mt_population_prefix(args):
    if args.mt_population_prefix:
        return os.path.abspath(args.mt_population_prefix)
    base = os.path.join(get_mt_fusion_root(), "population")
    variant = get_mt_rna_ambient_variant(args)
    if variant:
        base = os.path.join(base, variant)
    return os.path.join(base, "mt_population")


def get_identity_subdir(args, name):
    return os.path.join(os.path.abspath(args.identity_reconciliation_root), name)


def get_identity_candidate_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "candidates"),
        f"lib{lib_num}.identity_candidates.tsv.gz")


def get_identity_score_pair_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "score_pairs"),
        f"lib{lib_num}.reconciliation_score_pairs.tsv.gz")


def get_identity_score_pair_summary_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "score_pairs"),
        f"lib{lib_num}.reconciliation_score_pair_summary.tsv")


def get_identity_nuclear_score_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "nuclear"),
        f"lib{lib_num}.identity_hypothesis_scores.tsv.gz")


def get_identity_targeted_hypothesis_score_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "nuclear"),
        f"lib{lib_num}.reconciliation_pair_hypothesis_scores.tsv.gz")


def get_identity_targeted_fold_score_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "nuclear"),
        f"lib{lib_num}.reconciliation_pair_site_fold_scores.tsv.gz")


def get_identity_probability_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "nuclear"),
        f"lib{lib_num}.identity_pair_probabilities.tsv.gz")


def get_identity_probability_provenance_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "nuclear"),
        f"lib{lib_num}.identity_pair_probability_provenance.tsv")


def get_identity_score_output_root(args):
    if args.identity_score_output_root:
        return os.path.abspath(args.identity_score_output_root)
    requested = {
        token.strip().upper()
        for token in str(args.stage or "").split(",") if token.strip()
    }
    dirname = (
        "reconciliation_swap_score_summary_v6_1_frozen_reuse"
        if "IDENTITY_SCORE_AGGREGATE_ONLY" in requested
        else "reconciliation_swap_score_summary_v6_1"
    )
    return get_identity_subdir(args, dirname)


def get_mt_identity_score_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "mt"),
        f"lib{lib_num}.mt_identity_scores.tsv.gz")


def get_atac_identity_score_path(lib_num, args):
    return os.path.join(
        get_identity_subdir(args, "atac"),
        f"lib{lib_num}.atac_identity_scores.tsv.gz")


def get_audit_lib_dir(lib_num):
    return os.path.join(get_audit_root(), f"lib{lib_num}")


def get_hybrid_lib_dir(lib_num):
    return os.path.join(get_hybrid_root(), f"lib{lib_num}")


def get_call_qc_path(lib_num):
    return os.path.join(get_audit_lib_dir(lib_num), f"lib{lib_num}.call_qc.tsv.gz")


def get_species_qc_path(lib_num):
    return os.path.join(get_audit_lib_dir(lib_num), f"lib{lib_num}.species_qc.tsv")


def get_swap_report_path(lib_num):
    return os.path.join(get_audit_lib_dir(lib_num), f"lib{lib_num}.swap_report.tsv")


def get_hybrid_summary_path(lib_num):
    return os.path.join(get_hybrid_lib_dir(lib_num), f"lib{lib_num}.hybrid_posthoc_summary.tsv")


def get_ploidy_calls_root():
    return PLOIDY_CALLS_ROOT


def get_ploidy_calls_path(lib_num):
    return os.path.join(get_ploidy_calls_root(), f"lib{lib_num}.ploidy_calls_nn.tsv")


def get_unexpected_component_nn_root():
    """Analysis-only NN cross-check outputs under the current audit root."""
    return os.path.join(get_audit_root(), "unexpected_component_nn")


def has_unexpected_component_signal(lib_num):
    """Return True only for libraries currently flagged with a foreign component."""
    path = get_swap_report_path(lib_num)
    if not os.path.isfile(path):
        return False
    try:
        with open(path, "r", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            row = next(reader, None)
        if not row:
            return False
        return (
            str(row.get("audit_verdict", "")).strip() == "UNEXPECTED_COMPONENT_SIGNAL"
            and str(row.get("top_unexpected_component_supported", "")).strip() not in {"", "NA", "."}
        )
    except Exception:
        return False


def get_refined_assignments_path(lib_num):
    return os.path.join(TETRA_REFINE_ROOT, f"lib{lib_num}", f"lib{lib_num}.refined_assignments")


def get_refine_summary_path(lib_num):
    return os.path.join(TETRA_REFINE_ROOT, f"lib{lib_num}", f"lib{lib_num}.refine_summary")


def get_default_vcf_samples_for_audit(lib_num):
    """Use the demux sample list as the audit sample universe for that library."""
    return get_demux_prefix(lib_num) + ".samples"


def get_expected_pool_metadata():
    return EXPECTED_POOL_METADATA


def get_allowed_identities():
    return ALLOWED_IDENTITIES


def get_log_dir():
    """Return the aggregate orchestration log directory."""
    return os.path.join(AGGREGATE_ROOT, "logs")


def get_script_dir():
    """Return the aggregate generated-sbatch directory."""
    from identity_submission import active
    dispatch = active.get()
    return str(dispatch.directory) if dispatch else os.path.join(AGGREGATE_ROOT, "slurm_scripts")


def publish_figure_shortcut(analysis, target, active_aggregate_root=None):
    """Validate a physically published figure directory.

    The historical implementation created aggregate-directory symlinks.  New
    jobs already write into the centralized figure tree, so publication is a
    validation step and never creates an alias.
    """
    names = {"ambient_plots", "ambient_validation", "ambient_swap_test"}
    analysis = str(analysis).strip().lower()
    if analysis not in names:
        raise ValueError(f"unknown figure analysis: {analysis}")
    target = Path(target)
    if not target.is_dir() or target.is_symlink():
        raise RuntimeError(f"figure target is not a real directory: {target}")
    target = target.resolve()
    if target.is_symlink():
        raise RuntimeError(f"figure target may not be a symlink: {target}")
    print(f"Figure directory is physically published: {analysis}: {target}")


def get_ambient_plot_run_dir(args, cond_list, *, use_plot_label=True):
    """Return a stable, collision-resistant directory for one plot selection."""
    conditions = [condition["abbrev"] for condition in cond_list]
    assignment_sources = resolve_contam_assignment_sources(
        args.contam_assignment_source)
    if use_plot_label and args.ambient_plot_label:
        label = _ambient_condition_slug(args.ambient_plot_label)
        if args.contam_assignment_source == IDENTITY_AMBIENT_SELECTOR:
            label = _ambient_condition_slug(
                f"{label}__{args.reconciliation_candidate_set}")
    elif (len(conditions) == 1 and
          args.contam_assignment_source == IDENTITY_AMBIENT_SELECTOR):
        label = _ambient_condition_slug(
            f"{conditions[0]}__reconciliation-four-arm-"
            f"{args.reconciliation_candidate_set}")
    elif len(conditions) == 1 and assignment_sources == ["demux"]:
        label = _ambient_condition_slug(conditions[0])
    elif len(conditions) == 1 and assignment_sources == ["reconciled"]:
        label = _ambient_condition_slug(f"{conditions[0]}__reconciled")
    elif len(conditions) == 1 and assignment_sources == ["demux", "reconciled"]:
        label = _ambient_condition_slug(
            f"{conditions[0]}__demux-vs-reconciled")
    else:
        selection = [
            f"{condition}\t{source}"
            for condition in conditions for source in assignment_sources
        ]
        if args.contam_assignment_source == IDENTITY_AMBIENT_SELECTOR:
            selection.append(
                "candidate_set\t" + args.reconciliation_candidate_set)
        digest = hashlib.sha1("\n".join(selection).encode("utf-8")).hexdigest()[:10]
        candidate_suffix = (
            f"_{args.reconciliation_candidate_set}"
            if args.contam_assignment_source == IDENTITY_AMBIENT_SELECTOR else "")
        label = f"selected_{len(conditions) * len(assignment_sources)}{candidate_suffix}_{digest}"
    return os.path.join(os.path.abspath(args.ambient_plot_root), label)


def _ensure_directory_index(link_path, target_path):
    """Create one safe directory symlink used by an unchanged helper.

    The helper-facing trees contain links only; the files themselves are
    written beneath the corresponding library.  Existing real directories are
    never replaced automatically because they may contain an unmigrated run.
    """
    link_path = os.path.abspath(link_path)
    target_path = os.path.abspath(target_path)
    os.makedirs(target_path, exist_ok=True)
    os.makedirs(os.path.dirname(link_path), exist_ok=True)

    if os.path.lexists(link_path):
        if os.path.islink(link_path):
            if os.path.realpath(link_path) == os.path.realpath(target_path):
                return
            raise RuntimeError(
                f"compatibility link points somewhere else: {link_path} -> "
                f"{os.readlink(link_path)} (expected {target_path})")
        raise RuntimeError(
            f"refusing to replace existing non-symlink path: {link_path}; "
            "run the migration guide first")

    relative_target = os.path.relpath(target_path, os.path.dirname(link_path))
    os.symlink(relative_target, link_path)


def prepare_output_layout(lib_nums, cond_list, stages, args):
    """Create the shallow production folders and helper compatibility indexes."""
    os.makedirs(AGGREGATE_ROOT, exist_ok=True)
    os.makedirs(get_log_dir(), exist_ok=True)
    os.makedirs(get_script_dir(), exist_ok=True)

    condition_names = {c["abbrev"] for c in cond_list}
    if "TETRA_REFINE" in stages and args.refine_contam_condition:
        condition_names.add(args.refine_contam_condition)
    if "HYBRID" in stages:
        for name in (
                args.hybrid_individual_condition,
                args.hybrid_species_condition,
                args.hybrid_fixed_species_condition):
            if name:
                condition_names.add(name)

    for lib_num in lib_nums:
        if {"CONTAM", "GEX_AMBIENT", "TETRA_REFINE", "HYBRID"} & set(stages):
            for condition in sorted(condition_names):
                _ensure_directory_index(
                    os.path.join(CONDITION_INDEX_ROOT, condition, f"lib{lib_num}"),
                    get_contam_dir(lib_num, condition))

        if (AUDIT_ROOT == DEFAULT_AUDIT_ROOT and
                ({"POSTHOC", "POSTHOC_SUMMARY", "UNEXPECTED_COMPONENT_NN",
                  "IDENTITY_RECONCILIATION", "IDENTITY_RECONCILE_ONLY",
                  "IDENTITY_SCORE"} & set(stages))):
            _ensure_directory_index(
                os.path.join(AUDIT_ROOT, f"lib{lib_num}"),
                get_library_analysis_dir(lib_num, "posthoc"))

        if HYBRID_ROOT == DEFAULT_HYBRID_ROOT and "HYBRID" in stages:
            _ensure_directory_index(
                os.path.join(HYBRID_ROOT, f"lib{lib_num}"),
                get_library_analysis_dir(lib_num, "hybrid"))

        if TETRA_REFINE_ROOT == DEFAULT_TETRA_REFINE_ROOT and (
                {"TETRA_REFINE", "POSTHOC", "IDENTITY_RECONCILIATION",
                 "IDENTITY_RECONCILE_ONLY", "IDENTITY_SCORE"} & set(stages)):
            _ensure_directory_index(
                os.path.join(TETRA_REFINE_ROOT, f"lib{lib_num}"),
                get_library_analysis_dir(lib_num, "tetra_refine"))

        if MT_FUSION_ROOT == DEFAULT_MT_FUSION_ROOT and (
                {"MT_FUSION", "MT_POPULATION"} & set(stages)):
            _ensure_directory_index(
                os.path.join(MT_FUSION_ROOT, f"lib{lib_num}"),
                get_library_analysis_dir(lib_num, "mt_fusion"))

    for root in (AUDIT_ROOT, HYBRID_ROOT, MT_FUSION_ROOT,
                 TETRA_REFINE_ROOT, PLOIDY_CALLS_ROOT,
                 IDENTITY_RECONCILIATION_ROOT, CONDITION_INDEX_ROOT):
        os.makedirs(root, exist_ok=True)
    if "AMBIENT_SWAP_TEST" in stages:
        os.makedirs(os.path.abspath(args.ambient_plot_root), exist_ok=True)
    if "GEX_AMBIENT" in stages:
        os.makedirs(os.path.abspath(args.gex_ambient_root), exist_ok=True)


def module_block(modules=None):
    """Return a module load block for sbatch scripts."""
    if modules is None:
        modules = MODULES
    lines = ["module purge"]
    lines.extend(f"module load {m}" for m in modules)
    lines.extend([
        'module list 2>&1',
        'echo "Runtime host: $(hostname)"',
        'echo "SLURM job: ${SLURM_JOB_ID:-not-set}"',
        'free -h || true',
    ])
    return "\n".join(lines)


def _vcf_daemon_safe_token(value):
    """Return a short token safe in POSIX-shm names and SLURM job names."""
    token = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value)).strip("_.-")
    return token[:72] or "run"


def get_vcf_daemon_nodes():
    """Return the explicit nodes that can run daemon-backed CONDF/DEMUX."""
    nodes = []
    for raw in DAEMON_NODELIST.split(","):
        node = raw.strip()
        if node and node not in nodes:
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", node):
                raise ValueError(f"invalid daemon node name: {node!r}")
            nodes.append(node)
    return nodes


def configure_managed_vcf_segments():
    """Select collision-free shared-memory names for this orchestration run."""
    global MANAGED_VCF_RUN_ID, MANAGED_VCF_READY_FILE
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    MANAGED_VCF_RUN_ID = _vcf_daemon_safe_token(f"{stamp}_{os.getpid()}")
    base = f"/tetvcf_{MANAGED_VCF_RUN_ID}"
    SHARED_VCF["interindiv_20M"] = base
    SHARED_VCF["interindiv_het_10M"] = base + "_het"
    SHARED_VCF["species_20M"] = base + "_species"
    MANAGED_VCF_READY_FILE = f"/dev/shm/{base[1:]}.ready.tsv"
    return MANAGED_VCF_RUN_ID


def get_vcf_daemon_state_dir(run_id=None):
    token = run_id or MANAGED_VCF_RUN_ID
    if not token:
        raise RuntimeError("managed VCF daemon run ID has not been configured")
    return os.path.join(VCF_DAEMON_STATE_ROOT, _vcf_daemon_safe_token(token))


def resolve_vcf_daemon_reference_bam(lib_nums):
    """Choose the first selected BAM as the shared chromosome/TID authority."""
    for lib_num in lib_nums:
        bam = get_bam_path(lib_num)
        if bam and check_file_exists(bam):
            return os.path.abspath(bam)
    return None


def vcf_segment_wait_block(required_segments):
    """Return the compute-node readiness gate for daemon-backed consumers."""
    required = [str(segment) for segment in required_segments]
    tests = " && ".join(
        f'[[ -s "/dev/shm/{segment.lstrip("/")}" ]]' for segment in required)
    if MANAGED_VCF_READY_FILE:
        ended_marker = os.path.join(get_vcf_daemon_state_dir(), "HOLDERS_ENDED")
        ready_test = f'[[ -s "{MANAGED_VCF_READY_FILE}" ]] && {tests}'
        detail = (
            f'echo "  Ready marker: {MANAGED_VCF_READY_FILE}" >&2\n'
            f'echo "  Required segments: {", ".join(required)}" >&2')
        return f'''echo "Waiting for orchestrator-managed VCF daemon readiness on $(hostname)"
VCF_WAIT_DEADLINE=$(( $(date +%s) + {VCF_DAEMON_CREATE_WAIT_SECONDS} ))
while ! ( {ready_test} ); do
    if [[ -e {shlex.quote(ended_marker)} ]]; then
        echo "ERROR: all managed VCF holders for this run ended before the required panel was available" >&2
        {detail}
        exit 1
    fi
    if [[ $(date +%s) -ge "$VCF_WAIT_DEADLINE" ]]; then
        echo "ERROR: timed out waiting for the managed VCF daemon on $(hostname)" >&2
        {detail}
        exit 1
    fi
    sleep 5
done
echo "Managed VCF daemon ready on $(hostname): {', '.join(required)}"'''
    return f'''if ! ( {tests} ); then
    echo "ERROR: required externally managed VCF segment(s) missing on $(hostname): {', '.join(required)}" >&2
    exit 1
fi'''


def generate_vcf_daemon_holder_script(node, reference_bam, run_id, include_het=True):
    """Compatibility entry; implementation: orchestrator_jobs.generate_vcf_daemon_holder_script."""
    return orchestrator_jobs.generate_vcf_daemon_holder_script(node, reference_bam, run_id, include_het)


def generate_vcf_daemon_cleanup_script(run_id, holder_job_ids, consumer_job_ids):
    """Compatibility entry; implementation: orchestrator_jobs.generate_vcf_daemon_cleanup_script."""
    return orchestrator_jobs.generate_vcf_daemon_cleanup_script(run_id, holder_job_ids, consumer_job_ids)


def resolve_process_script(script_name):
    """Resolve POSTHOC/HYBRID helper scripts from the installed CellBouncer bin.

    SLURM jobs may run on nodes that cannot see the login-node source tree.
    Therefore generated sbatch files must use the deployed shared install path,
    not /home/b/... or the directory containing this orchestrator.
    """
    owner_bin = TET_MITO_BIN if script_name.startswith("mt_") else SOFTWARE_BIN
    return os.path.join(owner_bin, script_name)


def required_posthoc_scripts():
    return [
        resolve_process_script("swap_audit_prepare.py"),
        resolve_process_script("swap_audit_summarize.py"),
        resolve_process_script("swap_audit_aggregate.py"),
    ]


required_hybrid_scripts = legacy.required_hybrid_scripts


def required_mt_population_scripts():
    return [resolve_process_script("mt_population_structure.py")]


def resolve_geometry_gate_script():
    """Resolve the gated helper only from compute-visible shared paths."""
    candidates = [
        os.path.join(SOFTWARE_BIN, "geometry_gated_contam_estimate.py"),
        os.path.join(PROCESS_SCRIPTS_DIR, "geometry_gated_contam_estimate.py"),
    ]
    seen = set()
    for candidate in candidates:
        normalized = os.path.abspath(candidate)
        if normalized in seen:
            continue
        seen.add(normalized)
        if not normalized.startswith(("/mnt/beegfs/", "/nvme/")):
            continue
        if os.path.isfile(normalized):
            return normalized
    return os.path.join(SOFTWARE_BIN, "geometry_gated_contam_estimate.py")


def required_geometry_gate_scripts():
    return [resolve_geometry_gate_script()]


def resolve_contam_r_script():
    """Resolve contam.R from the deployed tree, then a source checkout."""
    candidates = (
        CONTAM_R,
        os.path.abspath(os.path.join(PROCESS_SCRIPTS_DIR, "..", "plot", "contam.R")),
        os.path.abspath(os.path.join(PROCESS_SCRIPTS_DIR, "..", "Plot", "contam.R")),
    )
    for candidate in candidates:
        if os.path.isfile(candidate):
            return candidate
    return CONTAM_R


def required_ploidy_nn_scripts():
    return [resolve_process_script("run_ploidy_nn_inference.py"), resolve_process_script("ploidy_nn_input.py")]


def required_tetra_refine_scripts():
    return [resolve_process_script("run_tetra_refine_for_library.py")]


species_profile_alias_block = legacy.species_profile_alias_block


# =============================================================================
# File existence checks
# =============================================================================

def check_file_exists(path):
    """Return True if file exists and is non-empty."""
    proposed = plan_inputs.proposed_text(path)
    return bool(proposed) if proposed is not None else bool(path) and os.path.isfile(path) and os.path.getsize(path) > 0


def identity_validation_summary_passes(path):
    """Require a populated validation ledger whose every check passed."""
    if not check_file_exists(path):
        return False, "missing"
    try:
        with open(path, newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        if not rows:
            return False, "empty"
        failed = [
            row for row in rows
            if str(row.get("status", "")).strip().upper() != "PASS"
            or int(float(row.get("n_failures", -1))) != 0
        ]
        if failed:
            return False, ",".join(
                str(row.get("check", "UNKNOWN")) for row in failed[:5]
            )
        return True, "PASS"
    except Exception as exc:
        return False, f"unreadable: {exc}"


def demux_outputs_complete(
        lib_num, individual_only=False, require_pileup=False):
    """Return whether the complete selected DEMUX bundle is nonempty."""
    prefix = get_demux_prefix(lib_num)
    required = [prefix + suffix for suffix in (
        ".counts", ".assignments", ".summary", ".diagnostics.gz",
        ".runner_ups.gz", ".samples")]
    if not individual_only:
        raw_prefix = os.path.join(get_demux_dir(lib_num), f"lib{lib_num}_raw")
        required.extend(prefix + suffix for suffix in (
            ".condf", ".species_counts", ".species_condf",
            ".species_condf_basis.tsv", ".species_samples",
            ".species_assignments"))
        required.extend(raw_prefix + suffix for suffix in (
            ".counts", ".samples", ".condf", ".species_counts",
            ".species_condf", ".species_condf_basis.tsv",
            ".species_samples"))
    if require_pileup:
        required.extend(prefix + suffix for suffix in (
            ".pileup_sites.tsv.gz", ".pileup_obs.tsv.gz",
            ".pileup_molecules.tsv.gz"))
    return all(check_file_exists(path) for path in required)


def demux_filtered_bundle_paths(lib_num, require_pileup=False):
    """Return the filtered products used by fused/recovery checks."""
    prefix = get_demux_prefix(lib_num)
    required = [prefix + suffix for suffix in (
        ".counts", ".assignments", ".summary", ".diagnostics.gz",
        ".runner_ups.gz", ".samples", ".condf", ".species_counts",
        ".species_condf", ".species_condf_basis.tsv", ".species_samples",
        ".species_assignments")]
    if require_pileup:
        required.extend(prefix + suffix for suffix in (
            ".pileup_sites.tsv.gz", ".pileup_obs.tsv.gz",
            ".pileup_molecules.tsv.gz"))
    return required


def demux_raw_bundle_paths(lib_num):
    """Return the self-contained raw products required by empty-drop estimation."""
    prefix = os.path.join(get_demux_dir(lib_num), f"lib{lib_num}_raw")
    return [prefix + suffix for suffix in (
        ".counts", ".samples", ".condf", ".species_counts",
        ".species_condf", ".species_condf_basis.tsv",
        ".species_samples")]


def shell_nonempty_files_test(paths):
    """Build a shell predicate that is true only for a complete file bundle."""
    return " && ".join(f'[[ -s "{path}" ]]' for path in paths)


def tetra_refine_outputs_complete(lib_num):
    """Return whether every downstream-facing refinement product is ready."""
    return all(check_file_exists(path) for path in (
        get_refined_assignments_path(lib_num),
        get_refined_simple_assignments_path(lib_num),
        get_refine_summary_path(lib_num),
    ))


def check_upstream_ready(lib_num, cond, create_derived=True):
    """Check all prerequisites for running a condition on a library.

    Returns (ready, missing_list) where missing_list has human-readable
    descriptions of what is missing.
    """
    missing = []

    # Native modes intentionally validate only the native bundle they consume.
    prefix = get_demux_prefix(lib_num)
    if cond["mode"] in (2, 4, 5):
        for ext in [".species_counts", ".species_condf", ".species_samples", ".species_assignments"]:
            if not check_file_exists(prefix + ext):
                missing.append(f"species-native demux output: {prefix}{ext}")
        # Native species estimator now consumes original individual assignments
        # to derive weighted species-composition vectors for hybrid fusions.
        for ext in [".assignments", ".samples"]:
            if not check_file_exists(prefix + ext):
                missing.append(f"individual-native assignment metadata for weighted species composition: {prefix}{ext}")
        if not check_file_exists(PANEL_METADATA):
            missing.append(f"panel_metadata for weighted species composition: {PANEL_METADATA}")
    else:
        for ext in [".counts", ".condf", ".assignments", ".samples"]:
            if not check_file_exists(prefix + ext):
                missing.append(f"individual-native demux output: {prefix}{ext}")

    # Native modes need expected_lines at the matching resolution.
    if cond["mode"] in (2, 4, 5):
        try:
            el = get_species_expected_lines(lib_num)
        except Exception as e:
            el = None
            missing.append(f"species expected_lines file ({e})")
        if el is None:
            missing.append("species expected_lines file")
    else:
        el = get_expected_lines(lib_num)
        if el is None:
            missing.append("expected_lines file")

    # Every individual-native estimator receives an explicit library-derived
    # donor roster. CK requires it, and applying it to matched non-CK conditions
    # keeps the candidate universe identical across comparisons.
    if cond["mode"] in (1, 3, "1+SR", LEGACY2C_MODE):
        try:
            candidates = get_individual_ambient_candidates(
                lib_num, create=create_derived)
        except Exception as e:
            missing.append(f"individual ambient candidates ({e})")
        else:
            if candidates is None or not check_file_exists(candidates):
                missing.append("individual ambient candidates file")

    # Only explicit joint/regularization mode needs panel_metadata at solve time.
    if cond["mode"] == "1+SR":
        if not check_file_exists(PANEL_METADATA):
            missing.append(f"panel_metadata: {PANEL_METADATA}")
        if cond["needs_species_counts"]:
            for ext in [".species_counts", ".species_condf", ".species_samples"]:
                if not check_file_exists(prefix + ext):
                    missing.append(f"joint species artifact: {prefix}{ext}")

    # Warm start conditions need empty drops output
    if cond["needs_empty_drops"] == "individual":
        if not check_file_exists(get_empty_drops_indiv(lib_num)):
            missing.append(f"empty_drops_indiv: {get_empty_drops_indiv(lib_num)}")
    elif cond["needs_empty_drops"] in ("species", "species_fixed"):
        if not check_file_exists(get_empty_drops_species(lib_num)):
            missing.append(f"empty_drops_species: {get_empty_drops_species(lib_num)}")

    return (len(missing) == 0, missing)


def check_output_exists(lib_num, cond_abbrev, assignment_source="demux", *, refresh_annotation=False):
    """Check if outputs already exist for a condition/library pair.

    Species-level conditions are not complete unless the native .species_prof
    exists too. This prevents old SP/SP_WS runs with only .contam_rate from
    being treated as finished after the tet_contam_estimate write-gate fix.
    """
    prefix = get_contam_prefix(lib_num, cond_abbrev, assignment_source)
    if assignment_source in IDENTITY_AMBIENT_ARMS:
        try:
            spec = _ambient_arm_fit_spec(lib_num, COND_BY_ABBREV[cond_abbrev], assignment_source)
            return bool(spec and ambient_fit_receipt.ready(spec, refresh=refresh_annotation))
        except (OSError, ValueError, KeyError):
            return False
    if not check_file_exists(prefix + ".contam_rate"):
        return False

    if not check_file_exists(prefix + ".contam_prof"):
        return False

    cond = COND_BY_ABBREV.get(cond_abbrev)
    if cond and cond.get("runner") == "geometry_gated":
        return all(check_file_exists(prefix + suffix) for suffix in (
            ".contam_rate",
            ".contam_prof",
            ".allele_ratio",
            ".contam_diagnostics.tsv",
            ".profile_fit_diagnostics.tsv",
            ".condf_coverage.tsv",
            ".run_contract.json",
            ".geometry_gate_audit.tsv",
        ))
    if cond and cond.get("final_ck_condition") and cond.get("runner") != "geometry_gated":
        return all(check_file_exists(prefix + suffix) for suffix in (
            ".contam_rate",
            ".contam_prof",
            ".allele_ratio",
            ".contam_diagnostics.tsv",
            ".profile_fit_diagnostics.tsv",
            ".condf_coverage.tsv",
            ".run_contract.json",
        ))
    if cond and cond["mode"] == LEGACY2C_MODE:
        return (check_file_exists(prefix + ".decontam.assignments") and
                check_file_exists(prefix + ".legacy2c_candidates.txt") and
                check_file_exists(prefix + ".condf_coverage.tsv") and
                check_file_exists(prefix + ".profile_fit_diagnostics.tsv") and
                check_file_exists(prefix + ".legacy2c_diagnostics.tsv") and
                check_file_exists(prefix + ".run_contract.json"))
    if cond and cond["mode"] in (2, 4, 5, "1+SR"):
        # Native species runs write .contam_prof; the orchestrator also creates
        # .species_prof as an explicit alias for downstream clarity. Accept the
        # primary profile when diagnosing older completed runs whose alias was
        # not created yet.
        return (check_file_exists(prefix + ".species_prof") or
                check_file_exists(prefix + ".contam_prof"))

    return True


# =============================================================================
# Stage 1 CONDF: .condf generation
# =============================================================================

def generate_condf_script(vcf_key, force=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_condf_script."""
    return orchestrator_jobs.generate_condf_script(vcf_key, force)


# =============================================================================
# Stage 2 DEMUX: Demux (per library)
# =============================================================================

def generate_demux_script(lib_num, condf_job_ids=None, force=False, het_enabled=False, individual_only=False, filtered_threads=80, resume_failed_raw=False, require_pileup=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_demux_script."""
    return orchestrator_jobs.generate_demux_script(lib_num, condf_job_ids, force, het_enabled, individual_only, filtered_threads, resume_failed_raw, require_pileup)


# =============================================================================
# ATAC_DEMUX: direct-BCF demux (per library)
# =============================================================================

def _checked_atac_input(lib_num, args, selected, *, expected_raw=None, original=False):
    """Validate the capture and RNA roster when an input is a published partition."""
    from atac_mate_inputs import prepared_partition
    import orchestrate_atac_rna_cb_split as split
    selected = Path(selected)
    if not selected.is_file():
        if expected_raw is not None:
            raise ValueError(f"Published ATAC library {lib_num} has no called BAM: {selected}")
        return str(selected)
    product = split.partition_source(selected)
    if product.name not in (split.MATCH, split.SCORE, split.FULL_SCORE, split.REST):
        return str(selected)
    spec = prepared_partition(product, get_atac_demux_whitelist(lib_num, args))
    if spec is None:
        raise ValueError(f"Missing ATAC partition provenance for library {lib_num}: {selected}")
    source = Path(spec["bam"]["path"])
    source_capture = re.fullmatch(re.escape(ATAC_LIB_PREFIX) + r"([1-9]\d*)", source.parent.name)
    if source_capture and int(source_capture[1]) != int(lib_num):
        raise ValueError(f"Partition for library {lib_num} points to capture {source_capture[1]}: {source}")
    if expected_raw is not None and not source.samefile(expected_raw):
        raise ValueError(f"Published ATAC library {lib_num} was built from {source}, expected {expected_raw}")
    return str(source if original else selected)


def _project_atac_bam(lib_num, args, selected_root, *, original=False):
    """Choose the matching published partition or the full input for this capture."""
    import orchestrate_atac_rna_cb_split as split
    library = f"{ATAC_LIB_PREFIX}{lib_num}"
    root = Path(selected_root or ATAC_MAPPING_ROOT).absolute()
    raw = root / library / "atac.bam"
    published_root = root if selected_root else root.with_name(split.OUTPUT_ROOT.name)
    partition = published_root / library / split.MATCH
    # An explicit mapping root selects its original full BAM. An explicit
    # split root has no atac.bam and selects the partition published there.
    if not (selected_root and raw.is_file()) and (partition.exists() or (partition.parent / split.INPUTS).exists()):
        return _checked_atac_input(lib_num, args, partition, expected_raw=None if selected_root else raw, original=original)
    return _checked_atac_input(lib_num, args, raw, original=original)


def get_atac_demux_bam(lib_num, args):
    return _project_atac_bam(lib_num, args, args.atac_demux_atac_root)


def get_atac_demux_source_bam(lib_num, args):
    """Return the original mapping directory's BAM for panel-independent products."""
    return _project_atac_bam(lib_num, args, args.atac_demux_atac_root, original=True)


def get_atac_demux_whitelist(lib_num, args):
    root = getattr(args, "atac_demux_rna_barcode_root", None) or BEEGFS_ROOT
    folder = Path(root).absolute() / f"{LIB_PREFIX}{lib_num}" / "filtered"
    compressed = folder / "barcodes.tsv.gz"
    plain = folder / "barcodes.tsv"
    return str(plain if not compressed.exists() and plain.is_file() else compressed)


def get_atac_demux_dir(lib_num, args):
    """Return the ATAC demux output directory for one selected library."""
    return os.path.join(
        os.path.abspath(args.atac_demux_output_root), f"lib{lib_num}")


def get_atac_demux_prefix(lib_num, args):
    """Return the ATAC demux output prefix for one selected library."""
    return os.path.join(
        get_atac_demux_dir(lib_num, args), f"lib{lib_num}_atac_demuxed")


def get_atac_demux_roster(lib_num, args):
    """Render the selected library's legal identity roster from pool metadata."""
    metadata = os.path.abspath(EXPECTED_POOL_METADATA)
    matches = []
    with open(metadata, "r", encoding="utf-8-sig", newline="") as handle:
        for line_number, row in enumerate(
                csv.reader(handle, delimiter="\t"), 1):
            if not row or not any(value.strip() for value in row):
                continue
            library_text = row[0].strip()
            if library_text == "library_id":
                continue
            if not re.fullmatch(r"[0-9]+", library_text):
                continue
            if int(library_text) != lib_num:
                continue
            if len(row) != 2:
                raise ValueError(
                    f"{metadata}:{line_number}: selected library requires "
                    "exactly two tab-delimited fields")
            matches.append((line_number, row[1].strip()))
    if not matches:
        raise ValueError(
            f"pool metadata has no identity roster for lib{lib_num}: {metadata}")
    if len(matches) != 1:
        raise ValueError(
            f"pool metadata has duplicate identity rosters for lib{lib_num}: {metadata}")
    line_number, identities_text = matches[0]
    identities = identities_text.split(",")
    if (not identities_text or any(not identity for identity in identities)
            or any(identity != identity.strip() for identity in identities)
            or len(identities) != len(set(identities))):
        raise ValueError(
            f"{metadata}:{line_number}: identities must be nonempty, unique, "
            "and comma-delimited")
    roster = os.path.join(
        os.path.abspath(args.atac_demux_output_root),
        "expected_lines", f"lib{lib_num}_expected_lines.txt")
    return _write_if_changed(roster, "".join(
        f"{identity}\n" for identity in identities))


def resolve_atac_demux_inputs(lib_num, args):
    """Resolve only the files consumed by the direct-BCF ATAC command."""
    from atac_mate_inputs import coordinate_index
    bam = get_atac_demux_bam(lib_num, args)
    main_vcf = os.path.abspath(args.atac_demux_main_vcf)
    return {
        "demux_parallel": os.path.join(SOFTWARE_BIN, "demux_parallel"),
        "bam": bam,
        "bai": str(coordinate_index(bam)),
        "whitelist": get_atac_demux_whitelist(lib_num, args),
        "main_vcf": main_vcf,
        "main_csi": main_vcf + ".csi",
        "roster": get_atac_demux_roster(lib_num, args),
    }


def atac_demux_outputs_complete(lib_num, args):
    """Return whether the complete ATAC demux output bundle is nonempty."""
    prefix = get_atac_demux_prefix(lib_num, args)
    if not all(check_file_exists(prefix + suffix) for suffix in ATAC_DEMUX_REQUIRED_SUFFIXES):
        return False
    from atac_mate_inputs import direct_cache_key
    try:
        with open(prefix + ATAC_DEMUX_RECEIPT) as receipt:
            return json.load(receipt).get("generation") == direct_cache_key(resolve_atac_demux_inputs(lib_num, args), args)
    except (OSError, ValueError):
        return False


def _atac_demux_option_errors(args):
    """Return operational configuration errors for the integrated stage."""
    errors = []
    path_options = (
        ("--atac-demux-output-root", args.atac_demux_output_root),
        ("--atac-demux-atac-root", args.atac_demux_atac_root or ATAC_MAPPING_ROOT),
        ("--atac-demux-main-vcf", args.atac_demux_main_vcf),
    )
    if args.atac_demux_rna_barcode_root:
        path_options += ((
            "--atac-demux-rna-barcode-root",
            args.atac_demux_rna_barcode_root),)
    for option, value in path_options:
        if not value:
            errors.append(f"{option} is required for ATAC_DEMUX")
        elif not os.path.isabs(value):
            errors.append(f"{option} must be an absolute path: {value}")
    if not 0 <= args.atac_demux_min_mapq <= 255:
        errors.append("--atac-demux-min-mapq must be in [0,255]")
    if not 0 <= args.atac_demux_exclude_flags <= 0xFFFF:
        errors.append("--atac-demux-exclude-flags must be in [0,0xFFFF]")
    if args.atac_demux_threads < 1:
        errors.append("--atac-demux-threads must be positive")
    if args.atac_demux_cpus < args.atac_demux_threads:
        errors.append("--atac-demux-cpus must be at least --atac-demux-threads")
    if not 0 <= args.atac_demux_variant_qual <= 255:
        errors.append("--atac-demux-variant-qual must be in [0,255]")
    if not 0.0 <= args.atac_demux_doublet_rate <= 1.0:
        errors.append("--atac-demux-doublet-rate must be in [0,1]")
    if not (0.0 <= args.atac_demux_error_ref <= 1.0
            and 0.0 <= args.atac_demux_error_alt <= 1.0
            and args.atac_demux_error_sigma > 0.0):
        errors.append(
            "ATAC demux error rates must be in [0,1] and sigma must be positive")
    if args.atac_demux_runner_ups < 1:
        errors.append("--atac-demux-runner-ups must be positive")
    if args.atac_demux_close_threshold <= 0.0:
        errors.append("--atac-demux-close-threshold must be positive")
    if not re.fullmatch(r"[0-9]+[KMGTP]", args.atac_demux_memory):
        errors.append(
            "--atac-demux-memory must be a SLURM memory token such as 1000G")
    if not re.fullmatch(
            r"(?:[0-9]+-[0-9]{2}:[0-9]{2}:[0-9]{2}|"
            r"[0-9]+:[0-9]{2}:[0-9]{2})", args.atac_demux_time):
        errors.append(
            "--atac-demux-time must be a SLURM duration such as 7-00:00:00")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.atac_demux_partition):
        errors.append("--atac-demux-partition contains unsafe characters")
    return errors


def _atac_demux_input_errors(inputs):
    """Return missing or unreadable direct demux inputs."""
    errors = []
    binary = inputs["demux_parallel"]
    if (not os.path.isfile(binary) or os.path.getsize(binary) == 0
            or not os.access(binary, os.X_OK)):
        errors.append(f"demux_parallel missing, empty, or not executable: {binary}")
    for label in ("bam", "bai", "whitelist", "main_vcf", "main_csi", "roster"):
        path = inputs[label]
        if (not os.path.isfile(path) or os.path.getsize(path) == 0
                or not os.access(path, os.R_OK)):
            errors.append(f"{label} missing, empty, or unreadable: {path}")
    return errors


def generate_atac_demux_script(lib_num, args, inputs=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_atac_demux_script."""
    return orchestrator_jobs.generate_atac_demux_script(lib_num, args, inputs)


def run_atac_demux(args, lib_nums):
    """Render and optionally submit one independent worker per selected library."""
    if (getattr(args, "analysis_output_root", None)
            and os.path.abspath(args.analysis_output_root) !=
            os.path.abspath(PRODUCTION_ANALYSIS_ROOT)
            and args.atac_demux_output_root == DEFAULT_ATAC_DEMUX_OUTPUT_ROOT):
        args.atac_demux_output_root = os.path.join(
            AGGREGATE_ROOT, "atac_demux")
    option_errors = _atac_demux_option_errors(args)
    if option_errors:
        for detail in option_errors:
            print(f"  ERROR: {detail}")
        return 1

    output_root = os.path.abspath(args.atac_demux_output_root)
    try:
        os.makedirs(output_root, exist_ok=True)
    except OSError as exc:
        print(f"  ERROR: cannot create ATAC demux output root {output_root}: {exc}")
        return 1

    print("=" * 72)
    print("ATAC_DEMUX")
    print(f"  Release: {ORCHESTRATOR_RELEASE}")
    print("  Libraries: " + " ".join(f"lib{lib}" for lib in lib_nums))
    print(f"  Main BCF: {args.atac_demux_main_vcf}")
    print(f"  Output root: {output_root}")
    print(f"  Submit: {'YES' if args.submit else 'NO'}")
    print("=" * 72)

    generated = []
    failed_libraries = set()
    for lib_num in lib_nums:
        if atac_demux_outputs_complete(lib_num, args) and not args.force:
            print(f"  lib{lib_num}: complete outputs exist, skipping")
            continue
        try:
            inputs = resolve_atac_demux_inputs(lib_num, args)
        except (OSError, UnicodeError, ValueError) as exc:
            failed_libraries.add(lib_num)
            print(f"  ERROR lib{lib_num}: {exc}")
            continue
        if not args.skip_validation:
            input_errors = _atac_demux_input_errors(inputs)
            if input_errors:
                failed_libraries.add(lib_num)
                for detail in input_errors:
                    print(f"  ERROR lib{lib_num}: {detail}")
                continue
        try:
            script_path = generate_atac_demux_script(
                lib_num, args, inputs=inputs)
        except (OSError, UnicodeError, ValueError) as exc:
            failed_libraries.add(lib_num)
            print(f"  ERROR lib{lib_num}: could not render worker: {exc}")
            continue
        generated.append(script_path)
        print(f"  Rendered lib{lib_num}: {script_path}")
        if args.submit:
            try:
                job_id = submit_job(script_path)
            except (OSError, RuntimeError, ValueError) as exc:
                failed_libraries.add(lib_num)
                print(f"  ERROR lib{lib_num}: submission failed: {exc}")
                continue
            print(f"  Submitted lib{lib_num}: job {job_id}")

    print(
        f"ATAC_DEMUX summary: {len(generated)} worker(s) rendered, "
        f"{len(failed_libraries)} library failure(s)")
    return 1 if failed_libraries else 0


# =============================================================================
# JOINT_DOUBLET: all-library candidate discovery and frozen scoring
# =============================================================================

JOINT_DOUBLET_TASK_FIELDS = doublet.JOINT_DOUBLET_TASK_FIELDS


_joint_doublet_runtime_block = doublet._joint_doublet_runtime_block


_joint_doublet_task_records = doublet._joint_doublet_task_records


_joint_doublet_write_task_manifest = doublet._joint_doublet_write_task_manifest


_joint_doublet_task_loader = doublet._joint_doublet_task_loader


_joint_doublet_array_header = doublet._joint_doublet_array_header


_joint_doublet_write_script = doublet._joint_doublet_write_script


_joint_doublet_render_scripts = doublet._joint_doublet_render_scripts


_joint_doublet_submit = doublet._joint_doublet_submit


_joint_doublet_read_task_manifest = doublet._joint_doublet_read_task_manifest


_joint_doublet_job_record_path = doublet._joint_doublet_job_record_path


_joint_doublet_valid_job_id = doublet._joint_doublet_valid_job_id


_joint_doublet_resolve_job_ids = doublet._joint_doublet_resolve_job_ids


_joint_doublet_write_job_record = doublet._joint_doublet_write_job_record


_joint_doublet_elapsed_seconds = doublet._joint_doublet_elapsed_seconds


_joint_doublet_sacct_states = doublet._joint_doublet_sacct_states


_joint_doublet_squeue_tasks = doublet._joint_doublet_squeue_tasks


_joint_doublet_job_active = doublet._joint_doublet_job_active


_joint_doublet_existing_records = doublet._joint_doublet_existing_records


_joint_doublet_status = doublet._joint_doublet_status


_joint_doublet_trim = doublet._joint_doublet_trim


_joint_doublet_partial_worker = doublet._joint_doublet_partial_worker


_joint_doublet_partial_submit = doublet._joint_doublet_partial_submit


_joint_doublet_analysis_paths = doublet._joint_doublet_analysis_paths


_joint_doublet_analysis_validate_inputs = doublet._joint_doublet_analysis_validate_inputs


_joint_doublet_analysis_worker = doublet._joint_doublet_analysis_worker


_joint_doublet_analysis_submit = doublet._joint_doublet_analysis_submit


_joint_doublet_scheduler_resource_errors = doublet._joint_doublet_scheduler_resource_errors


_joint_doublet_model_parameter_errors = doublet._joint_doublet_model_parameter_errors


_joint_doublet_option_errors = doublet._joint_doublet_option_errors


_joint_doublet_validation_action = doublet._joint_doublet_validation_action


run_joint_doublet = doublet.run_joint_doublet


# =============================================================================
# Stage 3 EMPTY_DROPS: Empty drops ambient profile (per library)
# =============================================================================

def generate_empty_drops_script(lib_num, demux_job_id=None, force=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_empty_drops_script."""
    return orchestrator_jobs.generate_empty_drops_script(lib_num, demux_job_id, force)


# =============================================================================
# Stage 4 CONTAM: Contamination estimation (per condition x library)
# =============================================================================

def build_contam_command(lib_num, cond, assignment_source="demux",
                         out_prefix_override=None, fixed_ambient=None,
                         input_overrides=None, demux_prefix_override=None):
    """Build the selected contamination-estimator command for a condition/library.

    Returns the full command string.
    """
    mode = cond["mode"]
    binary_name = ("tet_contam_estimate" if mode in (1, 3) else
                   legacy.contam_binary_name(mode))
    binary = os.path.join(SOFTWARE_BIN, binary_name)
    prefix = demux_prefix_override or get_demux_prefix(lib_num)
    arm_inputs = dict(input_overrides) if input_overrides else (
        identity_ambient_arm_inputs(lib_num, assignment_source)
        if assignment_source in IDENTITY_AMBIENT_ARMS else None
    )
    if assignment_source in IDENTITY_AMBIENT_ARMS and arm_inputs is None:
        raise ValueError(
            f"{assignment_source} is not applicable to lib{lib_num}")
    el = (
        arm_inputs["receiver_lines"] if arm_inputs else
        get_expected_lines(lib_num)
    )
    individual_candidates = (
        arm_inputs["ambient_candidates"] if arm_inputs else
        get_individual_ambient_candidates(lib_num)
        if cond["mode"] in (1, 3, "1+SR", LEGACY2C_MODE) else None
    )
    species_el = get_species_expected_lines(lib_num) if cond["mode"] in (2, 4, 5) else None
    out_prefix = (
        os.path.abspath(out_prefix_override) if out_prefix_override else
        get_contam_prefix(lib_num, cond["abbrev"], assignment_source)
    )
    if (not input_overrides and assignment_source == "reconciled" and
            cond["mode"] in (1, 3, "1+SR", LEGACY2C_MODE)):
        # Reconciliation may identify a cross-library swap whose true receiver
        # identity is absent from the original library roster. The job builds
        # this receiver-only union while leaving ambient_candidates restricted
        # to the original library donor roster.
        el = out_prefix + ".reconciled_expected_lines.txt"

    extra = cond["flags"]
    if arm_inputs:
        # Controlled A-D comparisons must hold supplied receiver identities
        # fixed while retaining the estimator's normal outer convergence.
        extra = (extra + " --freeze_assignments").strip()
    if fixed_ambient:
        extra = (
            extra + f' --fixed_ambient "{os.path.abspath(fixed_ambient)}"'
            ' --fixed_ambient_basis library'
        ).strip()

    # Resolve template placeholders in extra flags
    sc = get_species_counts(lib_num)
    extra = extra.replace("{sc}", f'"{sc}"')

    # Build base command by mode
    condf_interindiv = prefix + ".condf"
    species_condf = get_species_condf(lib_num)
    if cond.get("runner") == "geometry_gated":
        helper = resolve_geometry_gate_script()
        gate_version = cond["geometry_gate_version"]
        if arm_inputs and gate_version == "CK_GEOMETRY_GATE_V1":
            gate_version = "CK_GEOMETRY_GATE_SYMMETRIC_V2"
        symmetric_flag = "--symmetric-parent-axis " if gate_version == "CK_GEOMETRY_GATE_SYMMETRIC_V2" else ""
        estimator_args = (
            f'-o "{out_prefix}" --interindividual -X "{el}" '
            f'--ambient_candidates "{individual_candidates}" '
            f'--condf "{condf_interindiv}" '
            f'--strict_condf --run_class production '
            f'--assignments_basis library --expected_lines_basis library '
            f'--ambient_candidates_basis library '
            f'--condition_key "{cond["abbrev"]}" '
            f'--run_contract "{out_prefix}.run_contract.json" '
            f'--profile_restarts {PROFILE_RESTARTS}'
        )
        if extra.strip():
            estimator_args += f" {extra}"
        estimator_args += ' -T "${SLURM_CPUS_PER_TASK}"'
        return (
            f'python3 "{helper}" '
            f'--estimator-binary "{binary}" '
            f'--condition-key "{cond["abbrev"]}" '
            f'--gate-version "{gate_version}" {symmetric_flag}'
            f'--base-strength {cond["base_source_exclusion_strength"]:.17g} '
            f'--fallback-strength {cond["fallback_source_exclusion_strength"]:.17g} '
            f'--parent-axis-alpha-threshold {cond["geometry_gate_parent_axis_alpha_min"]:.17g} '
            f'--ambient-orthogonal-norm-threshold {cond["geometry_gate_ambient_orthogonal_norm_max"]:.17g} '
            f'--parent-mass-threshold {cond["geometry_gate_parent_mass_min"]:.17g} '
            f'-- {estimator_args}'
        )
    if mode == 1:
        cmd = (f'{binary} -o "{out_prefix}" --interindividual -X "{el}" '
               f'--ambient_candidates "{individual_candidates}" '
               f'--condf "{condf_interindiv}" '
               f'--profile_restarts {PROFILE_RESTARTS}')
    elif mode == 3:
        if fixed_ambient:
            # A frozen profile replaces, rather than supplements, the Mode-3
            # warm start; the estimator intentionally rejects both together.
            cmd = (f'{binary} -o "{out_prefix}" --interindividual -X "{el}" '
                   f'--ambient_candidates "{individual_candidates}" '
                   f'--condf "{condf_interindiv}" '
                   f'--profile_restarts {PROFILE_RESTARTS}')
        else:
            ed_ind = os.path.join(os.path.dirname(prefix), f"lib{lib_num}_raw.contam_prof_empty")
            cmd = (f'{binary} -o "{out_prefix}" --interindividual -X "{el}" '
                   f'--ambient_candidates "{individual_candidates}" '
                   f'--condf "{condf_interindiv}" '
                   f'--warm_start "{ed_ind}" '
                   f'--profile_restarts {PROFILE_RESTARTS}')
    else:
        cmd = legacy.build_contam_mode_command(
            lib_num, cond, binary, out_prefix, el, individual_candidates,
            condf_interindiv, species_el, species_condf)

    if cond.get("final_ck_condition") or arm_inputs:
        cmd += (
            f' --strict_condf --run_class production'
            f' --assignments_basis library'
            f' --expected_lines_basis library'
            f' --ambient_candidates_basis library'
            f' --run_contract "{out_prefix}.run_contract.json"'
        )
        if cond["mode"] == 3:
            cmd += ' --warm_start_basis library'

    if extra.strip():
        cmd += f" {extra}"

    cmd += ' -T "${SLURM_CPUS_PER_TASK}"'
    return cmd


def _plot_arm_fit_spec(spec, library, item):
    """Interpret the bundle's mapping root even when it differs from the run defaults."""
    binding = spec["identity_arm_applicability"][str(library)]
    context_path = binding["context_path"]
    context = dict(json.loads(plan_inputs.input_text(context_path)), context_path=context_path)
    try:
        inputs = _ambient_arm_inputs_from_context(context, item["arm_key"])
    except KeyError:
        # A preceding legacy context may identify its scope but omit model inputs.
        # Such a job can be described while its numerical readiness stays false.
        return {}
    prefixes = ambient_condition_prefix_candidates(
        spec["mapping_root"], library, item["condition"], item["arm_key"],
        spec["library_prefix"], spec["demux_subdir"], spec["contamination_subdir"],
        spec["identity_ambient_candidate_set"])
    prefix = next((p for p in prefixes if os.path.isfile(p+".contam_rate")), prefixes[0])
    demux = os.path.join(spec["mapping_root"], spec["library_prefix"]+str(library),
                         spec["demux_subdir"], f"lib{library}_demuxed")
    return _ambient_arm_fit_spec(library, COND_BY_ABBREV[item["condition"]], item["arm_key"],
                                 inputs=inputs, output_prefix=prefix, demux_prefix=demux)


def _ambient_arm_fit_spec(lib_num, cond, arm_key, *, inputs=None, plan=None, output_prefix=None, demux_prefix=None):
    """Describe the executed estimator command independently from cohort annotations."""
    demux = demux_prefix or get_demux_prefix(lib_num)
    fixed = None
    if plan is None:
        inputs = inputs or identity_ambient_arm_inputs(lib_num, arm_key)
        if inputs is None:
            return None
        prefix = output_prefix or get_contam_prefix(lib_num, cond["abbrev"], arm_key)
        job = "generate_contam_script"
        annotation = {k: inputs[k] for k in (
            "arm", "assignment_basis", "roster_basis", "candidate_set", "plan_fingerprint",
            "receiver_lines", "ambient_candidates", "scrutiny_cells", "context_path")}
        annotation.update(assignment_path=inputs["assignments"], assignment_update_mode="iterative_frozen",
                          assignment_score_basis="original_demux_all_arms")
        invariant = ["assignment_basis", "roster_basis", "assignment_update_mode", "assignment_score_basis"]
        annotation_suffix = ".identity_ambient_arm.tsv"
    else:
        arm = AMBIENT_SWAP_TEST_ARMS[arm_key]
        inputs = dict(assignments=plan[arm["assignment_key"]], receiver_lines=plan["receiver_lines"],
                      ambient_candidates=plan["production_roster"])
        prefix = get_ambient_swap_test_arm_prefix(lib_num, cond["abbrev"], arm_key, plan["discovery_id"])
        job = "generate_ambient_swap_arm_script"
        if arm["profile_mode"] == "fixed":
            fixed = plan["fixed_profile"]
        annotation = dict(arm=arm["arm"], profile_mode=arm["profile_mode"],
                          reference_fixed_profile=plan["fixed_profile"],
                          swap_test_plan_fingerprint=plan["plan_fingerprint"])
        invariant = ["profile_mode"]
        annotation_suffix = ".ambient_swap_test_arm.tsv"
    annotation.update(library=f"lib{lib_num}", condition=cond["abbrev"], arm_key=arm_key)
    files = {k: demux+"."+k for k in ("counts", "condf", "samples")}
    files.update(assignments=inputs["assignments"], donors=inputs["ambient_candidates"],
                 receivers=inputs["receiver_lines"], estimator=os.path.join(SOFTWARE_BIN, "tet_contam_estimate"))
    if fixed:
        files["fixed_profile"] = fixed
    if cond.get("runner") == "geometry_gated":
        files["gate"] = resolve_geometry_gate_script()
    elif cond["mode"] == 3 and not fixed:
        files["warm_start"] = os.path.join(os.path.dirname(demux), f"lib{lib_num}_raw.contam_prof_empty")
    threads = int(_RUN_PARAMETERS["project"]["SBATCH_RESOURCES"][job]["cpus"])
    command = build_contam_command(lib_num, cond, out_prefix_override=prefix,
                                   fixed_ambient=fixed, input_overrides=inputs, demux_prefix_override=demux)
    # Paths route files. Their resolved bytes, including ordered sample labels,
    # identify model inputs. Output and metadata paths cannot change a fit.
    actual_argv = shlex.split(command)
    for i, token in enumerate(actual_argv):
        for flag in ("--profile_holdout_barcodes", "--r_c_surface_selector"):
            if token == flag or token.startswith(flag + "="):
                files[flag[2:]] = actual_argv[i+1] if token == flag else token.split("=", 1)[1]
    tokens = {v: "@"+k for k,v in files.items()}
    tokens.update({prefix: "@output", prefix+".run_contract.json": "@contract",
                   "${SLURM_CPUS_PER_TASK}": str(threads)})
    argv = [tokens.get(x, x) for x in actual_argv]
    suffixes = list(_identity_ambient_required_output_suffixes(cond["abbrev"]))
    if plan is not None:
        suffixes.append(".model_fit.tsv")
    fit_spec = dict(scope=dict(kind="controlled_arm" if plan else "four_arm", library=int(lib_num),
                           condition=cond["abbrev"], arm_key=arm_key),
                files=files, parameters=dict(argv=argv, threads=threads),
                outputs={s: prefix+s for s in suffixes}, receipt=prefix+".fit_receipt.json",
                annotation=annotation, annotation_path=prefix+annotation_suffix,
                invariant_fields=["library", "condition", "arm", "arm_key", *invariant],
                lock=prefix+".writer.lock", demux_weight_source=demux+".assignments")
    if plan is not None:
        fit_spec["annotation_view_path"] = os.path.join(plan["plan_dir"],
            f"{cond['abbrev']}.{arm_key}.ambient_swap_test_arm.tsv")
    return fit_spec


def _fit_receipt_command(action, spec):
    helper = resolve_process_script("ambient_fit_receipt.py")
    return shlex.join(["python3", helper, action, json.dumps(spec, sort_keys=True)])


def generate_contam_script(lib_num, cond, dep_job_id=None, force=False, assignment_source='demux'):
    """Compatibility entry; implementation: orchestrator_jobs.generate_contam_script."""
    return orchestrator_jobs.generate_contam_script(lib_num, cond, dep_job_id, force, assignment_source)


# =============================================================================
# Stage 5 PLOIDY_NN: optional NN ploidy inference
# =============================================================================

def _lib_range_for_ploidy_nn(lib_nums):
    """Return the comma-separated syntax expected by run_ploidy_nn_inference.py."""
    return ",".join(str(x) for x in sorted(set(lib_nums)))


def generate_ploidy_nn_script(lib_nums, force=False, args=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_ploidy_nn_script."""
    return orchestrator_jobs.generate_ploidy_nn_script(lib_nums, force, args)


# =============================================================================
# Stage 6 TETRA_REFINE: optional biological assignment refinement
# =============================================================================

def generate_tetra_refine_script(lib_num, dep_job_ids=None, force=False, args=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_tetra_refine_script."""
    return orchestrator_jobs.generate_tetra_refine_script(lib_num, dep_job_ids, force, args)


# =============================================================================
# Stage 7 POSTHOC: tetra_score_calls + sample-swap audit
# =============================================================================

def generate_posthoc_script(lib_num, dep_job_id=None, force=False, require_native=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_posthoc_script."""
    return orchestrator_jobs.generate_posthoc_script(lib_num, dep_job_id, force, require_native)


def _posthoc_summaries_exist(lib_num):
    return all(check_file_exists(path) for path in (
        get_call_qc_path(lib_num), get_species_qc_path(lib_num), get_swap_report_path(lib_num)))


def _needs_rna_pair_audits(stages, args):
    return "IDENTITY_RECONCILIATION" in stages and args.identity_evidence_mode == "rna-atac"


def _posthoc_supplies_identity_audit(args):
    return os.path.realpath(args.identity_audit_root) == os.path.realpath(get_audit_root())


# =============================================================================
# POSTHOC_SUMMARY: re-summarize existing audit outputs only
# =============================================================================

def generate_posthoc_summary_script(lib_num, dep_job_id=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_posthoc_summary_script."""
    return orchestrator_jobs.generate_posthoc_summary_script(lib_num, dep_job_id)


# =============================================================================
# UNEXPECTED_COMPONENT_NN: genotype-alert cells x existing NN ploidy calls
# =============================================================================

def generate_unexpected_component_nn_script(lib_num, dep_job_id=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_unexpected_component_nn_script."""
    return orchestrator_jobs.generate_unexpected_component_nn_script(lib_num, dep_job_id)


def generate_unexpected_component_nn_aggregate_script(dep_job_ids=None, libraries=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_unexpected_component_nn_aggregate_script."""
    return orchestrator_jobs.generate_unexpected_component_nn_aggregate_script(dep_job_ids, libraries)


# =============================================================================
# POSTHOC final aggregation: one shared job after per-library POSTHOC jobs
# =============================================================================

def generate_posthoc_aggregate_script(dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_posthoc_aggregate_script."""
    return orchestrator_jobs.generate_posthoc_aggregate_script(dep_job_ids)


# =============================================================================
# Stage 6 HYBRID: post-hoc independent individual/species reconciliation
# =============================================================================

generate_hybrid_script = legacy.generate_hybrid_script


# =============================================================================
# Stage 9 MT_FUSION: per-cell mitochondrial ratios
# =============================================================================

def _mt_ratio_context(pending_release=False):
    from types import SimpleNamespace
    context = SimpleNamespace(**globals())
    context.SOFTWARE_BIN = TET_MITO_BIN
    context.get_reconciled_cells_path = lambda n: _mt_single_cell_product(n, "_cells.tsv.gz", pending_release=pending_release)
    context.module_block = lambda: ("module purge\n"
        f"export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(RUN_PARAMETERS_PATH)}\n"
        "module load miniforge/3 genomics-base/latest htslib/1.20 cellbouncer/dev tet-mito/dev\n"
        "module list 2>&1")
    return context


def generate_mt_fusion_script(lib_num, dep_job_ids=None, force=False, args=None, prefer_future_refined=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_mt_fusion_script."""
    return orchestrator_jobs.generate_mt_fusion_script(lib_num, dep_job_ids, force, args, prefer_future_refined)


def generate_mt_population_script(lib_nums, dep_job_ids=None, force=False, args=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_mt_population_script."""
    return orchestrator_jobs.generate_mt_population_script(lib_nums, dep_job_ids, force, args)



# =============================================================================
# IDENTITY_RECONCILIATION: post-hoc identity reconciliation and final evidence
# =============================================================================

def _identity_helper(name):
    return resolve_process_script(name)


def _candidate_axis_paths(args):
    root = os.path.abspath(
        args.identity_candidate_axis_output_root or os.path.join(
            args.identity_reconciliation_root, "candidate_axis"))
    aggregate = (
        root if os.path.isfile(os.path.join(
            root, "candidate_axis_cell_scores.tsv.gz"))
        else os.path.join(root, "aggregate"))
    return {
        "root": root,
        "pairs": os.path.join(root, "score_pairs"),
        "scorer": os.path.join(root, "scorer"),
        "aggregate": aggregate,
        "logs": os.path.join(root, "logs"),
    }


def _candidate_axis_open_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    return opener(path, "rt", newline="")


def _candidate_axis_finalized_event_keys(lib_num, args):
    decisions = os.path.join(
        get_identity_subdir(args, "decisions"),
        f"lib{lib_num}.reconciled_cells.tsv.gz",
    )
    info = os.stat(decisions)
    stamp = (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)
    return _candidate_axis_keys_from_decisions(int(lib_num), decisions, stamp)


@lru_cache(maxsize=128)
def _candidate_axis_keys_from_decisions(lib_num, decisions, stamp):
    # Cache only the eligible keys, keyed to this generation of the ledger.
    # The planner consults them during discovery, reuse checks and submission.
    keys = set()
    with _candidate_axis_open_tsv(decisions) as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
        required = ("final_action", "event_class", "event_id",
                    "proposed_donor_genotype", "original_demux_assignment")
        missing = set(required).difference(header)
        if missing:
            raise ValueError(
                f"candidate-axis decision schema missing {sorted(missing)}: {decisions}")
        # DictReader uses the last occurrence of a duplicate column name.
        columns = {field: index for index, field in enumerate(header)}
        action, event_class, event_id, proposal, original = (columns[field] for field in required)
        for row in reader:
            if not row:
                continue
            if len(row) < len(header):
                row.extend([None] * (len(header) - len(row)))
            if str(row[action]).strip().upper() != "REASSIGN_GENOTYPE" or str(row[event_class]).strip().upper() not in {
                    "LIKELY_UNEXPECTED_INTACT_BIOLOGICAL_LINE", "LIKELY_UNEXPECTED_SINGLET_POPULATION"}:
                continue
            eid = str(row[event_id]).strip()
            candidate = _canonical_identity(row[proposal])
            current = _canonical_identity(row[original])
            if eid and candidate and current and candidate != current:
                keys.add((f"lib{lib_num}", eid, candidate))
    info = os.stat(decisions)
    if (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns) != stamp:
        raise ValueError(f"candidate-axis decisions changed during discovery: {decisions}")
    return frozenset(keys)


def _candidate_axis_has_finalized_event(lib_num, args):
    return bool(_candidate_axis_finalized_event_keys(lib_num, args))


def _candidate_axis_frozen_parameters(args, lib_num, has_finalized_event=None):
    """Reference-axis settings; retired probability outputs are never inputs."""
    if has_finalized_event is None:
        has_finalized_event = _candidate_axis_has_finalized_event(lib_num, args)
    poor_fit = float(args.identity_poor_fit_residual)
    if not math.isfinite(poor_fit) or not 0 <= poor_fit <= 1:
        raise ValueError("identity poor_fit_residual is outside [0,1]")
    return {
        "error_ref": "0.001", "error_alt": "0.001",
        "min_evidence": str(CANDIDATE_AXIS_MIN_EVIDENCE),
        "min_evidence_source": CANDIDATE_AXIS_MIN_EVIDENCE_SOURCE,
        "poor_fit_residual": format(poor_fit, ".17g"),
        "applicability": "APPLICABLE" if has_finalized_event else "NOT_APPLICABLE_ZERO_EVENT",
    }


IDENTITY_READINESS_FIELDS = (
    "library", "core_demux_complete", "ploidy_nn_complete",
    "posthoc_audit_complete", "production_ambient_complete",
    "candidate_bundle_complete", "nuclear_evidence_complete",
    "rna_candidate_fit_complete", "atac_evidence_complete", "all_cell_assessment_complete",
    "mt_evidence_complete", "atac_audit_complete",
    "decision_table_complete", "reconciled_assignment_complete",
    "final_assignment_complete", "aggregate_ledger_membership",
    "downstream_safe_output_complete",
    "upstream_ready",
    "reconciliation_evidence_complete", "canonical_output_complete",
    "overall_status", "required_action", "missing_items",
)


def _identity_readiness_paths(lib_num, args):
    prefix = get_demux_prefix(lib_num)
    candidate_root = get_identity_subdir(args, "candidates")
    audit_root = os.path.join(args.identity_audit_root, f"lib{lib_num}")
    final_root = os.path.abspath(args.identity_reconciliation_root)
    return {
        "demux counts": prefix + ".counts",
        "demux samples": prefix + ".samples",
        "demux assignments": prefix + ".assignments",
        "demux diagnostics": prefix + ".diagnostics.gz",
        "pileup sites": prefix + ".pileup_sites.tsv.gz",
        "pileup observations": prefix + ".pileup_obs.tsv.gz",
        "ploidy NN": get_ploidy_calls_path(lib_num),
        "posthoc call QC": os.path.join(
            audit_root, f"lib{lib_num}.call_qc.tsv.gz"),
        "posthoc swap report": os.path.join(
            audit_root, f"lib{lib_num}.swap_report.tsv"),
        "candidate table": get_identity_candidate_path(lib_num, args),
        "candidate event summary": os.path.join(
            candidate_root, ".per_library", f"lib{lib_num}",
            "all_libraries.identity_events_candidates.tsv"),
        "nuclear scores": get_identity_nuclear_score_path(lib_num, args),
        "nuclear fold scores": os.path.join(
            get_identity_subdir(args, "nuclear"),
            f"lib{lib_num}.identity_site_fold_scores.tsv.gz"),
        "MT identity scores": get_mt_identity_score_path(lib_num, args),
        "decision table": get_reconciled_cells_path(lib_num),
        "reconciled assignment": get_reconciled_assignments_path(lib_num),
        "final assignment": os.path.join(
            final_root,
            "final_assignments", f"lib{lib_num}.reconciled.assignments"),
        "downstream-safe aggregate": os.path.join(
            final_root, "aggregate",
            "identity_reconciliation_downstream_safe_cells.tsv.gz"),
        "three-state assignments": os.path.join(
            final_root, "aggregate", "identity_assignments.tsv.gz"),
        "three-state status summary": os.path.join(
            final_root, "aggregate",
            "identity_assignment_status_summary.tsv"),
        "three-state applied changes": os.path.join(
            final_root, "aggregate", "identity_applied_changes.tsv"),
        "three-state review cells": os.path.join(
            final_root, "aggregate", "identity_review_needed.tsv.gz"),
        "three-state review transitions": os.path.join(
            final_root, "aggregate",
            "identity_review_transition_summary.tsv"),
        "held-change audit": os.path.join(
            final_root, "aggregate",
            "identity_reconciliation_held_changed_audit.tsv.gz"),
        "held-change transitions": os.path.join(
            final_root, "aggregate",
            "identity_reconciliation_held_changed_transition_summary.tsv"),
        "joint-supported held transitions": os.path.join(
            final_root, "aggregate",
            "identity_reconciliation_joint_supported_held_transitions.tsv"),
        "joint-supported held transition plot": os.path.join(
            os.path.abspath(args.reconciliation_figure_root),
            "identity_reconciliation_joint_supported_held_transitions.png"),
    }


def _identity_table_contract(path, columns, values=None):
    """Small producer-header check; detailed row validation stays on compute."""
    try:
        with _candidate_axis_open_tsv(path) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = reader.fieldnames or ()
            if not set(columns) <= set(fields) or len(fields) != len(set(fields)):
                return False
            first = next(reader, None)
            return first is None or (None not in first and
                all(value is not None for value in first.values()) and
                all(first.get(key) == value for key, value in (values or {}).items()))
    except (OSError, EOFError, ValueError, csv.Error):
        return False


def require_current_atac_stage(lib_num, args, stage):
    from atac_refresh import identity_audit_current
    from identity_reconciliation import candidate_atac_audits_current
    if (not identity_audit_current(lib_num, args) or not candidate_atac_audits_current(
            get_identity_subdir(args, "candidates"), get_identity_atac_refresh_root(args),
            lib_num, args.identity_audit_root)):
        raise ValueError(f"lib{lib_num}: pair audits or candidate provenance missing or stale for current inputs. "
                         "Run IDENTITY_RECONCILIATION to reuse corrected counts.")
    orchestrator_workers.require_audited_identity_stage(
        args.identity_reconciliation_root, get_identity_atac_refresh_root(args), lib_num, stage)


def identity_reconciliation_readiness(lib_nums, args, write_report=True):
    """Audit the exact per-library contract needed for an all-library refresh."""
    condition = COND_BY_ABBREV[AMBIENT_PLOT_DEFAULT_CONDITION]
    aggregate_ledger = os.path.join(
        os.path.abspath(args.identity_reconciliation_root), "aggregate",
        "identity_reconciliation_final_cells.tsv.gz")
    aggregate_libraries = set()
    unassessed_libraries = set()
    if check_file_exists(aggregate_ledger):
        try:
            with _candidate_axis_open_tsv(aggregate_ledger) as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                for record in reader:
                    raw = str(record.get("library", "")).strip()
                    match = re.fullmatch(r"(?:lib)?(\d+)", raw, flags=re.I)
                    if match:
                        number = int(match.group(1))
                        aggregate_libraries.add(number)
                        if str(record.get("assessment_status", "")).strip() not in {
                                "AVAILABLE", "PARTIAL", "UNAVAILABLE"}:
                            unassessed_libraries.add(number)
        except (OSError, ValueError, csv.Error):
            aggregate_libraries = set()
    from identity_release_receipts import require_current_final, require_validated_decisions
    try:
        require_validated_decisions(args.identity_reconciliation_root,lib_nums,args.identity_evidence_mode,
                                    require_mt=getattr(args,"identity_require_mt",False))
        source=require_current_final(Path(aggregate_ledger).parent)["source"]
        signed_cohort=(source["libraries"]==sorted(map(int,lib_nums)) and source["mode"]==args.identity_evidence_mode)
    except (OSError,ValueError,KeyError,TypeError):
        signed_cohort=False
    rows = []
    for lib_num in lib_nums:
        paths = _identity_readiness_paths(lib_num, args)
        paths["RNA ambient candidate fits"] = os.path.join(
            get_identity_subdir(args, "nuclear"), f"lib{lib_num}.ambient_candidate_fits.tsv")
        with_atac = args.identity_evidence_mode == "rna-atac"
        if with_atac:
            from atac_refresh import identity_audit_current, identity_audit_receipt_path
            from identity_reconciliation import candidate_atac_audits_current, rna_native_audits_ready
            candidate_root = get_identity_subdir(args, "candidates")
            paths["ATAC candidate scores"] = get_atac_identity_score_path(lib_num, args)
            paths["ATAC pair audits"] = identity_audit_receipt_path(lib_num, args)
            paths["ATAC audit candidate provenance"] = os.path.join(
                candidate_root, f"lib{lib_num}.atac_audit_inputs.json")
        core_labels = (
            "demux counts", "demux samples", "demux assignments",
            "demux diagnostics", "pileup sites", "pileup observations",
        )
        posthoc_labels = ("posthoc call QC", "posthoc swap report")
        candidate_labels = ("candidate table", "candidate event summary")
        nuclear_labels = ("nuclear scores", "nuclear fold scores")
        core_ok = all(check_file_exists(paths[label]) for label in core_labels)
        ploidy_ok = check_file_exists(paths["ploidy NN"])
        posthoc_ok = all(
            check_file_exists(paths[label]) for label in posthoc_labels)
        if with_atac:
            posthoc_ok = posthoc_ok and rna_native_audits_ready(args.identity_audit_root, lib_num)
        ambient_ok = check_output_exists(
            lib_num, condition["abbrev"], "demux")
        ambient_ok = ambient_ok and all(check_file_exists(
            get_contam_prefix(lib_num, condition["abbrev"], "demux") + suffix)
            for suffix in (".ambient_endpoint_profile.tsv", ".ambient_selected_state.tsv"))
        candidate_ok = all(
            check_file_exists(paths[label]) for label in candidate_labels)
        nuclear_ok = all(
            check_file_exists(paths[label]) for label in nuclear_labels) and _identity_table_contract(
                paths["nuclear fold scores"], ("schema_version",),
                {"schema_version": "identity_site_fold_scores_v3_nearest_rival"})
        rna_fit_ok = _identity_table_contract(paths["RNA ambient candidate fits"],
            ("model_version", "fit_status"), {"model_version": "native_conditional_common_receiver_basis_v2"})
        from atac_ambient import model_version
        atac_mode = getattr(args, "atac_ambient_model", "three-component")
        atac_ok = (args.identity_evidence_mode != "rna-atac" or
                   _identity_table_contract(paths["ATAC candidate scores"],
                       ("schema_version", "atac_comparison_model", "atac_nearest_rival_status", "atac_competition_scope",
                        "atac_competition_status", "atac_competition_expected_rival_count",
                        "atac_competition_rival_count", "atac_competition_min_discriminating_fragments",
                        "atac_winner_hypothesis_id", "atac_winner_donor_genotype",
                        "atac_winner_discriminating_fragments", "atac_winner_comparison_status"),
                       {"schema_version": model_version(atac_mode),
                        "atac_comparison_model": model_version(atac_mode, fixed=True)}))
        assessment_ok = lib_num in aggregate_libraries and lib_num not in unassessed_libraries
        mt_ok = check_file_exists(paths["MT identity scores"])
        audit_ok = not with_atac or identity_audit_current(lib_num, args)
        if with_atac:
            candidate_ok = candidate_ok and candidate_atac_audits_current(
                candidate_root, get_identity_atac_refresh_root(args), lib_num, args.identity_audit_root)
        decision_ok = check_file_exists(paths["decision table"])
        reconciled_ok = os.path.isfile(paths["reconciled assignment"])
        final_ok = check_file_exists(paths["final assignment"])
        aggregate_ok = lib_num in aggregate_libraries
        downstream_safe_ok = all(check_file_exists(paths[label]) for label in (
            "downstream-safe aggregate", "three-state assignments",
            "three-state status summary", "three-state applied changes",
            "three-state review cells", "three-state review transitions",
            "held-change audit",
            "held-change transitions", "joint-supported held transitions",
        ))
        upstream_ok = core_ok and ploidy_ok and posthoc_ok
        evidence_ok = candidate_ok and nuclear_ok and rna_fit_ok and atac_ok and mt_ok and audit_ok
        if with_atac:
            current_stage = orchestrator_workers.audited_identity_stage_current
            stage_args = (args.identity_reconciliation_root, get_identity_atac_refresh_root(args), lib_num)
            evidence_ok = evidence_ok and current_stage(*stage_args, "scores")
            decision_ok = decision_ok and evidence_ok and current_stage(*stage_args, "decisions")
            final_ok = final_ok and decision_ok and current_stage(*stage_args, "finalized")
            assessment_ok = assessment_ok and final_ok and current_stage(*stage_args, "assessed")
        canonical_ok = (
            signed_cohort and decision_ok and reconciled_ok and final_ok and aggregate_ok
            and downstream_safe_ok and assessment_ok)

        missing = [
            f"{label}={path}" for label, path in paths.items()
            if not check_file_exists(path)
        ]
        if with_atac:
            if not posthoc_ok:
                missing.append("RNA posthoc pair audits or summaries incomplete")
            if not audit_ok:
                missing.append("ATAC pair audits missing or stale for the primary count cache")
            if not candidate_ok:
                missing.append("candidate products missing or stale for the ATAC pair audits")
            elif not evidence_ok or not assessment_ok:
                missing.append("scores or downstream outputs have yet to complete for the audited candidate generation")
        if not ambient_ok:
            missing.append(
                "production ambient=" + get_contam_prefix(
                    lib_num, condition["abbrev"], "demux"))
        if not aggregate_ok:
            missing.append(
                f"aggregate ledger lacks lib{lib_num}={aggregate_ledger}")
        actions = []
        if not upstream_ok:
            actions.append("BLOCKED_UPSTREAM")
        if not ambient_ok:
            actions.append("RUN_PRODUCTION_AMBIENT")
        if not evidence_ok:
            actions.append("RUN_FULL_LIBRARY_RECONCILIATION_EVIDENCE")
        if not canonical_ok:
            actions.append("REBUILD_ALL_LIBRARY_DECISIONS_AND_FINAL_LEDGER")
        if not actions:
            actions.append("READY")
        rows.append({
            "library": f"lib{lib_num}",
            "core_demux_complete": int(core_ok),
            "ploidy_nn_complete": int(ploidy_ok),
            "posthoc_audit_complete": int(posthoc_ok),
            "production_ambient_complete": int(ambient_ok),
            "candidate_bundle_complete": int(candidate_ok),
            "nuclear_evidence_complete": int(nuclear_ok),
            "rna_candidate_fit_complete": int(rna_fit_ok),
            "atac_evidence_complete": int(atac_ok),
            "all_cell_assessment_complete": int(assessment_ok),
            "mt_evidence_complete": int(mt_ok),
            "atac_audit_complete": int(audit_ok) if with_atac else "NA",
            "decision_table_complete": int(decision_ok),
            "reconciled_assignment_complete": int(reconciled_ok),
            "final_assignment_complete": int(final_ok),
            "aggregate_ledger_membership": int(aggregate_ok),
            "downstream_safe_output_complete": int(downstream_safe_ok),
            "upstream_ready": int(upstream_ok),
            "reconciliation_evidence_complete": int(evidence_ok),
            "canonical_output_complete": int(canonical_ok),
            "overall_status": (
                "READY" if upstream_ok and ambient_ok and evidence_ok
                and canonical_ok else "INCOMPLETE"),
            "required_action": ";".join(actions),
            "missing_items": ";".join(missing) or "NONE",
        })

    if write_report:
        report_dir = os.path.join(
            os.path.abspath(args.identity_reconciliation_root), "readiness")
        os.makedirs(report_dir, exist_ok=True)
        report = os.path.join(
            report_dir, "identity_reconciliation_readiness.tsv")
        tmp = report + f".tmp.{os.getpid()}"
        with open(tmp, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=IDENTITY_READINESS_FIELDS,
                delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(tmp, report)
        print(f"IDENTITY_RECONCILIATION readiness report: {report}")

    ready = [row["library"] for row in rows if row["overall_status"] == "READY"]
    incomplete = [
        row["library"] for row in rows if row["overall_status"] != "READY"]
    ambient_missing = [
        row["library"] for row in rows
        if not int(row["production_ambient_complete"])]
    evidence_missing = [
        row["library"] for row in rows
        if not int(row["reconciliation_evidence_complete"])]
    blocked = [
        row["library"] for row in rows if not int(row["upstream_ready"])]
    print(
        "IDENTITY_RECONCILIATION readiness: "
        f"ready={len(ready)} incomplete={len(incomplete)} "
        f"ambient_missing={len(ambient_missing)} "
        f"evidence_missing={len(evidence_missing)} blocked={len(blocked)}")
    if incomplete:
        print("  incomplete: " + " ".join(incomplete))
    if ambient_missing:
        print("  production ambient missing: " + " ".join(ambient_missing))
    if evidence_missing:
        print("  reconciliation evidence missing: " + " ".join(evidence_missing))
    if blocked:
        print("  blocked upstream: " + " ".join(blocked))
    return rows


def _identity_deps(dep_job_ids):
    deps = [str(x) for x in (dep_job_ids or []) if x]
    return f"#SBATCH --dependency=afterok:{':'.join(deps)}" if deps else ""


def _write_identity_sbatch(job_name, body, dep_job_ids=None, cpus=2, mem='8G', time=None, modules=None, commands=(), nodelist=None, partition=None, array=None):
    """Compatibility entry; implementation: orchestrator_jobs._write_identity_sbatch."""
    return orchestrator_jobs._write_identity_sbatch(job_name, body, dep_job_ids, cpus, mem, time, modules, commands, nodelist, partition, array)


def generate_identity_metadata_script(lib_nums, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_metadata_script."""
    return orchestrator_jobs.generate_identity_metadata_script(lib_nums, args, dep_job_ids)


def identity_metadata_outputs_complete(args):
    """Return whether the shared identity metadata contract is complete."""
    metadata = get_identity_subdir(args, "metadata")
    return all(check_file_exists(path) for path in (
        os.path.join(metadata, "library_expected_genotypes.tsv"),
        os.path.join(metadata, "global_biological_lines.tsv"),
        os.path.join(metadata, "global_donors.tsv"),
        os.path.join(metadata, "nuclear_panel_distinguishability.tsv"),
    ))


def generate_identity_candidates_script(lib_num, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_candidates_script."""
    return orchestrator_jobs.generate_identity_candidates_script(lib_num, args, dep_job_ids)


def generate_identity_candidates_aggregate_script(lib_nums, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_candidates_aggregate_script."""
    return orchestrator_jobs.generate_identity_candidates_aggregate_script(lib_nums, args, dep_job_ids)

def generate_identity_doublet_context_script(lib_nums, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_doublet_context_script."""
    return orchestrator_jobs.generate_identity_doublet_context_script(lib_nums, args, dep_job_ids)


def generate_identity_nuclear_script(lib_num, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_nuclear_script."""
    return orchestrator_jobs.generate_identity_nuclear_script(lib_num, args, dep_job_ids)


def _write_candidate_axis_sbatch(job_name, body, args, dep_job_ids=None, logical_dependencies=None, cpus=2, mem='8G', modules=('miniforge/3', 'genomics-base/latest'), commands=('python3',)):
    """Compatibility entry; implementation: orchestrator_jobs._write_candidate_axis_sbatch."""
    return orchestrator_jobs._write_candidate_axis_sbatch(job_name, body, args, dep_job_ids, logical_dependencies, cpus, mem, modules, commands)


def generate_identity_candidate_axis_pairs_script(lib_num, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_candidate_axis_pairs_script."""
    return orchestrator_jobs.generate_identity_candidate_axis_pairs_script(lib_num, args, dep_job_ids)


def generate_identity_candidate_axis_score_script(lib_num, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_candidate_axis_score_script."""
    return orchestrator_jobs.generate_identity_candidate_axis_score_script(lib_num, args, dep_job_ids)


def generate_identity_candidate_axis_aggregate_script(lib_nums, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_candidate_axis_aggregate_script."""
    return orchestrator_jobs.generate_identity_candidate_axis_aggregate_script(lib_nums, args, dep_job_ids)


def generate_identity_mt_script(lib_num, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_mt_script."""
    return orchestrator_jobs.generate_identity_mt_script(lib_num, args, dep_job_ids)


def _identity_expand_path(template, lib_num):
    if not template:
        return ""
    return template.format(lib=lib_num, lib_num=lib_num, library=f"lib{lib_num}")


def get_identity_atac_bam(lib_num, args):
    if args.identity_atac_bam_template:
        return _checked_atac_input(lib_num, args, _identity_expand_path(args.identity_atac_bam_template, lib_num))
    return _project_atac_bam(lib_num, args, args.identity_atac_root)


def get_identity_atac_refresh_root(args):
    return os.path.abspath(args.atac_refresh_output_root or os.path.join(
        args.atac_demux_output_root, "full_length_refresh_v2"))


def generate_identity_atac_script(lib_num, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_atac_script."""
    return orchestrator_jobs.generate_identity_atac_script(lib_num, args, dep_job_ids)


def generate_identity_reconcile_script(lib_nums, args, dep_job_ids=None, scores_generated=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_reconcile_script."""
    return orchestrator_jobs.generate_identity_reconcile_script(lib_nums, args, dep_job_ids, scores_generated)


def generate_identity_validate_script(lib_nums, args, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_validate_script."""
    return orchestrator_jobs.generate_identity_validate_script(lib_nums, args, dep_job_ids)


def generate_identity_finalize_script(lib_nums, args, candidate_axis_root='', frozen_ambient_root='', four_arm_root='', dep_job_ids=None, checkpoint_only=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_finalize_script."""
    return orchestrator_jobs.generate_identity_finalize_script(lib_nums, args, candidate_axis_root, frozen_ambient_root, four_arm_root, dep_job_ids, checkpoint_only)


def selected_ambient_outputs_current(prefix):
    outputs = [prefix + suffix for suffix in (
        ".ambient_endpoint_profile.tsv", ".ambient_selected_state.tsv")]
    try:
        if not all(check_file_exists(path) for path in outputs):
            return False
        completed_at = min(os.stat(path).st_mtime_ns for path in outputs)
        return all(os.stat(prefix + suffix).st_mtime_ns <= completed_at
                   for suffix in (".counts", ".samples", ".condf", ".assignments"))
    except OSError:
        return False


def schedule_identity_assessment(lib_nums, args, dep_job_ids=None, generated=None,
                                 aggregate_only=False):
    """Compatibility entry; implementation: orchestrator_jobs.schedule_identity_assessment."""
    return orchestrator_jobs.schedule_identity_assessment(
        lib_nums, args, dep_job_ids, generated, aggregate_only)


def _candidate_stage_current(args, stage, libraries):
    from identity_job_contracts import candidate_spec, is_current
    return bool(libraries) and is_current(candidate_spec(sys.modules[__name__], args, stage, libraries))


def _identity_candidate_axis_library_outputs_complete(lib_num, args):
    return all(_candidate_stage_current(args, stage, [lib_num]) for stage in ("pairs", "score"))


def _identity_worker_configure(args, *, for_plots=False):
    global AUDIT_ROOT, HYBRID_ROOT, MT_FUSION_ROOT
    global IDENTITY_RECONCILIATION_ROOT, TETRA_REFINE_ROOT, PLOIDY_CALLS_ROOT
    global EXPECTED_POOL_METADATA, ALLOWED_IDENTITIES, PANEL_METADATA
    global DEMUX_OUTPUT_ROOT, CONDF_DIR, CONDF_PATHS
    global IDENTITY_AMBIENT_CANDIDATE_SET
    global SLURM_TIME
    SLURM_TIME = getattr(args, 'time', None) or SLURM_TIME
    configure_runtime_roots(args)
    AUDIT_ROOT = args.audit_root
    HYBRID_ROOT = args.hybrid_root
    MT_FUSION_ROOT = os.path.abspath(args.mt_output_root)
    IDENTITY_RECONCILIATION_ROOT = os.path.abspath(
        args.identity_reconciliation_root)
    TETRA_REFINE_ROOT = args.refined_assignments_root
    PLOIDY_CALLS_ROOT = args.ploidy_calls_root
    EXPECTED_POOL_METADATA = args.expected_pool_metadata
    ALLOWED_IDENTITIES = args.allowed_identities
    PANEL_METADATA = os.path.abspath(args.panel_metadata)
    DEMUX_OUTPUT_ROOT = (
        os.path.abspath(args.demux_output_root)
        if args.demux_output_root else None)
    CONDF_DIR = os.path.abspath(args.condf_dir)
    CONDF_PATHS = {
        "interindiv_20M": os.path.join(CONDF_DIR, "demux_input_20M.condf"),
        "interindiv_het_10M": os.path.join(
            CONDF_DIR, "demux_input_HET_10M.condf"),
        "species_20M": os.path.join(CONDF_DIR, "demux_input_species_20M.condf"),
    }
    _track_plot_parents(args)
    if for_plots:
        IDENTITY_AMBIENT_CANDIDATE_SET = args.reconciliation_candidate_set
        return
    IDENTITY_AMBIENT_CANDIDATE_SET = "applied"
    args.reconciliation_candidate_set = "applied"
    args.contam_assignment_source = IDENTITY_AMBIENT_SELECTOR
    args.identity_candidate_axis_event_id = None
    args.identity_candidate_axis_proposal = None
    if not args.identity_candidate_axis_output_root:
        args.identity_candidate_axis_output_root = os.path.join(
            IDENTITY_RECONCILIATION_ROOT, "candidate_axis")


def _identity_selected_event_libraries(lib_nums, args):
    """Return event-bearing libraries restricted to the explicit selection."""
    selected = set(int(value) for value in lib_nums)
    with _candidate_axis_open_tsv(get_identity_event_path(args)) as handle:
        return {
            int(match.group(1))
            for row in csv.DictReader(handle, delimiter="\t")
            for match in [re.fullmatch(
                r"(?:lib)?(\d+)", str(row.get("library", "")).strip(),
                flags=re.I)]
            if match and int(match.group(1)) in selected
        }


def _plan_candidate_axis(graph, args, libraries, force, allowed):
    """Choose each reusable pair/score/gather once and pin its immutable tables."""
    from identity_job_contracts import aggregate_generation, candidate_spec, is_current, pin_aggregate
    if not libraries:
        return "", None, lambda: ""
    score_jobs = []
    for lib in libraries:
        pairs_ok = not force and _candidate_stage_current(args, "pairs", [lib])
        score_ok = pairs_ok and _candidate_stage_current(args, "score", [lib])
        if score_ok:
            continue
        allowed(lib, "candidate-axis pairs or scores")
        pair = None
        if not pairs_ok:
            pair = graph.add(f"IDENTITY_CANDIDATE_AXIS_PAIRS_lib{lib}", libraries=[lib],
                             build=lambda resolve, n=lib: generate_identity_candidate_axis_pairs_script(n, args))
        score_jobs.append(graph.add(f"IDENTITY_CANDIDATE_AXIS_SCORE_lib{lib}", libraries=[lib],
            afterok=[pair], programs=["tetra_score_calls"], build=lambda resolve, n=lib: generate_identity_candidate_axis_score_script(n, args)))

    spec = candidate_spec(sys.modules[__name__], args, "aggregate", libraries)
    generation = None if score_jobs or args.force else aggregate_generation(spec)
    gather = bool(score_jobs or args.force or (generation is None and not is_current(spec)))

    @lru_cache(maxsize=1)
    def view():
        if generation is not None:
            return str(generation)
        directory = Path(get_script_dir())
        directory.mkdir(parents=True, exist_ok=True)
        pin = Path(tempfile.mkdtemp(prefix="candidate_view_", dir=directory)) / "aggregate"
        if not gather:
            pin_aggregate(spec, pin)
        return str(pin)

    def make_gather(resolve):
        worker_args = argparse.Namespace(**vars(args))
        worker_args._candidate_axis_pin = view()
        return generate_identity_candidate_axis_aggregate_script(libraries, worker_args, [])

    job = graph.add("IDENTITY_CANDIDATE_AXIS_AGGREGATE", libraries=libraries, afterok=score_jobs,
                    build=make_gather) if gather else None
    return str(generation or _candidate_axis_paths(args)["aggregate"]), job, view


def _four_arm_plan_bundle(args, libraries, condition):
    return orchestrator_jobs.ambient_generate_plot_job_bundle(
        orchestrator_path=os.path.abspath(__file__), mapping_root=get_demux_mapping_root(),
        aggregate_root=AGGREGATE_ROOT, plot_root=get_ambient_plot_run_dir(args,[condition]),
        numerical_plot_root=get_ambient_plot_run_dir(args, [condition], use_plot_label=False),
        libraries=libraries, r_libraries=None, conditions=[condition["abbrev"]],
        assignment_sources=IDENTITY_AMBIENT_ARM_ORDER, script_dir=get_script_dir(),
        log_dir=os.path.join(get_log_dir(),"IDENTITY_RECONCILIATION","four_arm"),
        upstream_job_ids=None, partition=SLURM_PARTITION, library_prefix=LIB_PREFIX,
        demux_subdir=DEMUX_SUBDIR, contamination_subdir=AMBIENT_CONTAMINATION_SUBDIR,
        deployed_contam_r=AMBIENT_DEPLOYED_CONTAM_R, r_array_parallelism=None,
        plot_formats=("pdf","png"),reference_condition=None,identity_ambient_candidate_set="applied",
        identity_evidence=True,render_reports=False,describe=True)


def _plan_four_arm(graph, args, libraries, condition, force, allowed):
    from four_arm_evidence import numeric_current_generation, pin_numeric_generation
    if not libraries:
        return "", None, lambda: ""
    for lib in libraries:
        prepare_identity_ambient_comparison(lib, candidate_set="applied")
    bundle = _four_arm_plan_bundle(args, libraries, condition)
    fits = {}
    arms = []
    for row in bundle["report_rows"]:
        lib, arm = int(row["library"]), row["arm_key"]
        arms.append(arm)
        spec = bundle["worker_spec"]["identity_arm_fit_specs"][str(lib)][row["series_key"]]
        if not force and spec and ambient_fit_receipt.ready(spec, refresh=True):
            continue
        allowed(lib, "four-arm " + arm)
        fits[lib, arm] = graph.add(f"qc_{condition['abbrev']}_arm{row['arm']}_lib{lib}", libraries=[lib],
            arms=[arm], programs=["tet_contam_estimate"], build=lambda resolve, n=lib, a=arm: generate_contam_script(
                n, condition, force=args.force, assignment_source=a))

    materialized = lru_cache(maxsize=1)(bundle["materialize"])
    generation = None if fits or args.force else numeric_current_generation(bundle["worker_spec"])
    def final_view():
        if generation is None:
            return materialized(render_reports=False)["numeric_view"]
        directory = Path(get_script_dir())
        directory.mkdir(parents=True, exist_ok=True)
        view = tempfile.mkdtemp(prefix="four_arm_view_", dir=directory)
        pin_numeric_generation(view, generation)
        return view

    numeric = None
    if generation is None:
        numeric = graph.add(bundle["numeric_name"], libraries=libraries, arms=sorted(set(arms)),
                            afterok=fits.values(), build=lambda resolve: materialized(render_reports=False)["numeric_sbatch"])

    return str(generation or ""), numeric, final_view


def _plan_controlled(graph, args, libraries, condition, force, allowed):
    from controlled_ambient_evidence import current
    try:
        discovery = discover_ambient_swap_events(args)
    except ValueError as exc:
        if "no supported exact-identity" in str(exc):
            return "", None
        raise
    plans = {}
    comparisons = []
    applicable = []
    for lib in libraries:
        plan = prepare_ambient_swap_test_plan(lib, args, discovery=discovery)
        plans[lib] = plan
        if not plan.get("applicable"):
            continue
        applicable.append(lib)
        profile_needed = force or not ambient_validation_profile_outputs_complete(plan)
        profile = None
        if profile_needed:
            allowed(lib, "controlled ambient profile")
            profile = graph.add(f"ambS_profile_lib{lib}", libraries=[lib], programs=["tet_ambient_profile"],
                build=lambda resolve, n=lib, p=plan: generate_ambient_swap_profile_script(n,p,force=args.force))
        missing = []
        for key, arm in AMBIENT_SWAP_TEST_ARMS.items():
            if force or (profile_needed and arm["profile_mode"] == "fixed"):
                missing.append(key)
            else:
                spec = _ambient_arm_fit_spec(lib, condition, key, plan=plan)
                if not ambient_fit_receipt.ready(spec, refresh=True):
                    missing.append(key)
        if missing:
            allowed(lib, "controlled ambient comparison")
            comparisons.append(graph.add(f"ambS_arms_{condition['abbrev']}_lib{lib}", libraries=[lib],
                arms=missing, afterok=[profile], programs=["tet_contam_estimate"], build=lambda resolve, n=lib, p=plan:
                generate_ambient_swap_arm_script(n,condition,p,force=args.force)))
    if not applicable:
        return "", None
    bundle = orchestrator_jobs.generate_ambient_swap_aggregate_script(
        args, [condition], plans, discovery, None, science_only=True, describe=True)
    job = None
    if comparisons or args.force or not current(bundle["spec"],bundle["output_root"]):
        job = graph.add(bundle["name"], libraries=applicable, afterok=comparisons,
                        build=lambda resolve: bundle["materialize"]([])["script"])
    return bundle["output_root"], job


def _prior_assessment_receipts(args,libraries):
    from identity_tail_receipts import assessment_record, assessment_settings_match
    for lib in libraries:
        spec=orchestrator_jobs._assessment_spec(lib,args)
        try:
            prior=json.loads(assessment_record(spec).read_text())
            if (prior["sources"]["version"] == 1 and prior["products"]
                    and assessment_settings_match(prior["sources"]["settings"], spec["settings"])):
                return True
        except (OSError,KeyError,ValueError,TypeError):
            continue
    return False


def _tail_planner_script(args, libraries, aggregate_only=False):
    from identity_submission import active
    directory=Path(get_script_dir())
    directory.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w",dir=directory,prefix="identity_tail_",suffix=".json",delete=False) as payload:
        json.dump({"group":str(active.get().directory),"libraries":libraries,"args":vars(args),
                   "aggregate_only":aggregate_only},payload)
    body=shlex.join(["python3","-B",_identity_helper("orchestrate_tetraploid_swap.py"),
                     "--_identity-tail-worker",payload.name])
    return _write_identity_sbatch("identity_tail_planner",body,cpus=1,mem="4G")


def _add_identity_tail_planner(graph, args, libraries, parents, *, reason, aggregate_only=False):
    fixed = int(bool(getattr(args, "_atac_refresh_completion", None)))
    mt_libraries = getattr(args, "_identity_followup_mt_libraries", ())
    if getattr(args, "_identity_followup_mt", False) and mt_libraries:
        if getattr(args, "_identity_followup_mt_fusion", False):
            fixed += len(mt_libraries)
        fixed += int(bool(getattr(args, "_identity_followup_mt_population", False)))
    bound = fixed + 1 + (0 if aggregate_only else len(libraries))
    if getattr(args, "_report_droplet_evidence", False):
        bound += len(libraries) + 1
    if not aggregate_only and not getattr(args, "_fixed_evidence_scope", False):
        bound += 2 + len(libraries) * (2 if args.identity_evidence_mode == "rna-atac" else 1)
    return graph.add("identity_tail_planner", libraries=libraries, afterok=parents,
        deferred=dict(libraries=list(libraries), minimum=fixed, maximum=bound, reason=reason),
        build=lambda resolve: _tail_planner_script(args, libraries, aggregate_only))


def _build_identity_evidence_plan(args, libraries, *, reuse_only=False, fill_scope=None):
    from identity_plan_preview import JobPlan
    from identity_release_receipts import final_outputs_current, require_validated_decisions
    from occupancy_cassette_support import require_origin_decision_manifest
    if reuse_only or fill_scope is not None:
        from copy import copy
        args = copy(args)
        args._fixed_evidence_scope = True
    require_origin_decision_manifest(get_identity_reconciliation_manifest_path(args))
    require_validated_decisions(args.identity_reconciliation_root,libraries,args.identity_evidence_mode,
                                require_mt=args.identity_require_mt)
    graph = JobPlan()
    def allowed(lib, reason):
        if reuse_only:
            raise ValueError(f"IDENTITY_FINAL_EVIDENCE_ONLY selected-library evidence incomplete: lib{lib} ({reason})")
        if fill_scope is not None and lib not in fill_scope:
            raise ValueError(f"IDENTITY_RECONCILIATION_FILL_MISSING refused to expand its frozen repair scope: lib{lib} ({reason})")

    force = args.force and not reuse_only
    condition = COND_BY_ABBREV[AMBIENT_PLOT_DEFAULT_CONDITION]
    axis_libs = [lib for lib in libraries if _candidate_axis_has_finalized_event(lib,args)]
    axis_root,axis_job,axis_view=_plan_candidate_axis(graph,args,axis_libs,force,allowed)
    event_libs=sorted(_identity_selected_event_libraries(libraries,args))
    four_root,numeric_job,numeric_view=_plan_four_arm(graph,args,event_libs,condition,force,allowed)
    controlled_root,controlled_job=_plan_controlled(graph,args,libraries,condition,force,allowed)
    dependencies=[job for job in (axis_job,numeric_job,controlled_job) if job]
    current = not dependencies and not args.force and final_outputs_current(
        args.identity_reconciliation_root, libraries, args.identity_evidence_mode,
        candidate_axis_root=axis_root, frozen_ambient_root=controlled_root, four_arm_root=four_root,
        review_input=args.identity_review_input, auto_apply=args.identity_auto_apply,
        demux_root=get_demux_mapping_root(), candidate_root=get_identity_subdir(args,"candidates"),
        copy_controls=getattr(args, "identity_copy_controls", None))
    final = None
    if not current:
        final=graph.add("identity_finalize",libraries=libraries,afterok=dependencies,
            build=lambda resolve: generate_identity_finalize_script(libraries,args,
                candidate_axis_root=axis_view(), frozen_ambient_root=controlled_root, four_arm_root=numeric_view()))
    if final and not args.force and _prior_assessment_receipts(args,libraries):
        _add_identity_tail_planner(graph, args, libraries, [final],
            reason="Assessment and droplet inputs depend on new finalized labels")
    else:
        orchestrator_jobs.build_final_tail(graph,libraries,args,[final] if final else [],final_current=current)
    return graph


def _plan_identity_evidence(data, *, submit=False, args=None):
    from identity_plan_inputs import prepared_inputs
    if args is None:
        args = argparse.Namespace(**data["args"])
        _identity_worker_configure(args)
    libraries = [int(n) for n in data["libraries"]]
    if data.get("fill_missing") and "fill_scope_libraries" not in data:
        raise ValueError("Final-evidence repair lacks its frozen library scope")
    with prepared_inputs() as inputs:
        graph = _build_identity_evidence_plan(args,libraries,reuse_only=data.get("reuse_only",False),
                    fill_scope=set(data["fill_scope_libraries"]) if data.get("fill_missing") else None)
        if not getattr(args, "skip_validation", False):
            for program in sorted({program for job in graph.jobs for program in job.programs}):
                executable = Path(SOFTWARE_BIN) / program
                if not executable.is_file() or not os.access(executable, os.X_OK):
                    raise ValueError(f"Required program missing or not executable: {executable}")
        finish_plot_plan(graph, args, libraries)
        result = graph.describe()
        if submit:
            print("Checked downstream task graph before submission: " + json.dumps(result,sort_keys=True),flush=True)
            inputs.publish()
    if submit:
        graph.execute(sys.modules[__name__])
    return result


def identity_tail_worker(payload):
    from identity_file_checks import verification_cache
    from identity_plan_preview import JobPlan
    from identity_submission import continue_dispatch
    from identity_release_receipts import require_current_final, require_validated_decisions
    data=json.loads(Path(payload).read_text())
    args=argparse.Namespace(**data["args"])
    args._build_assignment_index = True
    _identity_worker_configure(args)
    cache = Path(get_identity_subdir(args, "timing")) / "verified_file_generations.json"
    with continue_dispatch(AGGREGATE_ROOT,data["group"]) as dispatch, verification_cache(cache):
        if getattr(args, "_identity_chain_timing", None):
            from identity_chain_timing import attach_legacy_status
            attach_legacy_status(args._identity_chain_timing, dispatch.root, "identity_tail_planner.sbatch")
        source=require_current_final(Path(args.identity_reconciliation_root)/"aggregate")["source"]
        libraries=data["libraries"]
        requested = sorted(map(int, libraries))
        scope_ok = (set(requested) <= set(source["libraries"]) if getattr(args, "_assessment_checkpoint", False)
                    else requested == source["libraries"])
        if not scope_ok or args.identity_evidence_mode!=source["mode"]:
            raise ValueError("Finalized generation does not match the queued assessment scope")
        if getattr(args, "_assessment_checkpoint", False):
            orchestrator_jobs.check_assessment_checkpoint(requested, args, data.get("aggregate_only", False))
        else:
            require_validated_decisions(args.identity_reconciliation_root, requested, args.identity_evidence_mode,
                                        require_mt=args.identity_require_mt)
        if getattr(args,"_atac_refresh_completion",None):
            dispatch.refresh_root=Path(args._atac_refresh_completion).parent
        graph=JobPlan()
        orchestrator_jobs.build_final_tail(graph,libraries,args,[],final_current=True,
                                          aggregate_only=data.get("aggregate_only", False))
        finish_plot_plan(graph, args, libraries)
        print("Finalized assessment task graph: " + json.dumps(graph.describe(),sort_keys=True),flush=True)
        graph.execute(sys.modules[__name__])
        dispatch.finished()


def require_final_checkpoint(lib_nums, args):
    """Checkpoint replay consumes the authenticated finalized ledger for this selection."""
    from identity_release_receipts import require_current_final, require_validated_decisions
    if args.identity_review_input:
        raise ValueError("Checkpoint-only replay uses embedded review decisions; select IDENTITY_FINAL_EVIDENCE for a new review")
    require_validated_decisions(args.identity_reconciliation_root, lib_nums, args.identity_evidence_mode, require_mt=getattr(args,"identity_require_mt",False))
    source = require_current_final(Path(args.identity_reconciliation_root) / "aggregate")["source"]
    if sorted(map(int,lib_nums)) != source["libraries"] or args.identity_evidence_mode != source["mode"]:
        raise ValueError("The final checkpoint does not cover the requested libraries and evidence mode")


def identity_final_evidence_worker(payload):
    """Expand validated, data-dependent reconciliation evidence work.

    This is an internal scheduler bridge, not a user-facing scientific stage.
    It exists so zero-event libraries never receive artificial candidate-axis
    or reconciliation-specific ambient jobs.
    """
    data = json.loads(payload)
    old_status = data["args"].pop("_identity_chain_timing", None)
    data["args"]["submit"] = True
    args = argparse.Namespace(**data["args"])
    _identity_worker_configure(args)
    from identity_submission import claim,record_child
    from identity_job_contracts import digest
    # Scientific request identity includes execution options. Status follows parent
    # job IDs and does not enter the request, including for older generated scripts.
    request=digest(data)
    with claim(AGGREGATE_ROOT,wait_for_reports=args.identity_ambient_reports) as owned:
        if getattr(args,"_atac_refresh_completion",None):
            owned.refresh_root = Path(args._atac_refresh_completion).parent
        deferred = owned.state["deferred"].get(request)
        legacy = owned.state.get("deferred_tracking", {})
        own = os.environ.get("SLURM_JOB_ID")
        if old_status or own in legacy:
            from identity_chain_timing import attach_legacy_status
            previous = legacy.get(own, {}).get("timings", ())
            script = "identity_final_evidence_only.sbatch" if data.get("reuse_only") else "identity_final_evidence.sbatch"
            attach_legacy_status(old_status, owned.root, script)
            attach_legacy_status(previous, owned.root, script)
        # A changed CLI default can alter a prior-version request key. If an
        # exact reattachment is impossible, never race that live old planner.
        unmatched = set(owned.state["deferred"].values()) & legacy.keys()
        if not deferred and unmatched and own not in legacy:
            raise RuntimeError("An earlier-version final-evidence planner is still queued with different request "
                               "options. Retry after Slurm job(s) " + ", ".join(sorted(unmatched)) + " finish.")
        if deferred or owned.predecessors:
            if deferred:
                record_child(owned.root,os.environ.get("SLURM_JOB_ID"),deferred,"identity_final_evidence.sbatch")
            else:
                script = generate_identity_final_evidence_planner_script(
                    data["libraries"],args,reuse_only=data.get("reuse_only",False),
                    fill_missing=data.get("fill_missing",False),fill_scope_libraries=data.get("fill_scope_libraries"))
                owned.deferred_key=request
                deferred=submit_job(script,extra_args=("--dependency=afterany:"+":".join(owned.predecessors),))
            print("Resuming final-evidence checks after preceding writers: job " + deferred)
        else:
            _plan_identity_evidence(data,submit=True,args=args)
        owned.finished()
    return 0


def generate_identity_final_evidence_planner_script(lib_nums, args, dep_job_ids=None, reuse_only=False, fill_missing=False, fill_scope_libraries=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_identity_final_evidence_planner_script."""
    return orchestrator_jobs.generate_identity_final_evidence_planner_script(lib_nums, args, dep_job_ids, reuse_only, fill_missing, fill_scope_libraries)


# =============================================================================
# AMBIENT_SWAP_TEST: automatically discovered fixed-profile candidate evaluation
# =============================================================================

_AMBIENT_SWAP_DISCOVERY_CACHE = {}
AMBIENT_SWAP_SUPPORTED_EVENT_CLASSES = {
    "LIKELY_UNEXPECTED_INTACT_BIOLOGICAL_LINE",
    "LIKELY_UNEXPECTED_SINGLET_POPULATION",
}
AMBIENT_SWAP_SUPPORTED_EVENT_CONFIDENCES = {"STRONG", "DECISIVE"}


def get_identity_event_path(args):
    return os.path.join(
        get_identity_subdir(args, "decisions"),
        "all_libraries.identity_events.tsv")


def get_identity_reconciliation_manifest_path(args):
    return os.path.join(
        get_identity_subdir(args, "decisions"),
        "reconciliation_manifest.json")


def discover_ambient_swap_events(args):
    """Discover supported unexpected populations from reconciliation output.

    The reconciliation event table is authoritative.  This stage does not
    reproduce nuclear thresholds and does not consume a hand-maintained list.
    It selects only exact-identity, library-unexpected biological populations
    that the upstream occupancy-aware policy classified STRONG or DECISIVE.
    """
    event_path = get_identity_event_path(args)
    manifest_path = get_identity_reconciliation_manifest_path(args)
    for path in (event_path, manifest_path):
        if not check_file_exists(path):
            raise FileNotFoundError(
                f"ambient swap discovery input missing: {path}")
    cache_key = (
        event_path, os.path.getsize(event_path), os.stat(event_path).st_mtime_ns,
        manifest_path, os.path.getsize(manifest_path),
        os.stat(manifest_path).st_mtime_ns,
    )
    cached = _AMBIENT_SWAP_DISCOVERY_CACHE.get(cache_key)
    if cached is not None:
        return {
            **cached,
            "by_library": {
                library: [dict(row) for row in rows]
                for library, rows in cached["by_library"].items()
            },
        }
    with open(manifest_path, "r", encoding="utf-8") as handle:
        manifest = json.load(handle)
    if not manifest.get("occupancy_aware_reconciliation"):
        raise ValueError(
            "AMBIENT_SWAP_TEST requires occupancy-aware reconciliation output")
    if not manifest.get("library_exchange_inference"):
        raise ValueError(
            "AMBIENT_SWAP_TEST requires reconciliation library-exchange inference")
    min_cells = int(manifest.get("event_min_cells", 0))
    if min_cells <= 0:
        raise ValueError(
            "reconciliation manifest lacks a valid event_min_cells policy")

    by_library = {}
    audit_rows = []
    with _open_text_auto(event_path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "event_id", "library", "event_scope", "unexpected_component",
            "n_implicated_cells", "event_class", "event_confidence",
            "event_reason", "singlet_library_relationship",
        }
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError(
                f"identity event schema missing {sorted(missing)}: {event_path}")
        for row in reader:
            library_text = str(row.get("library", "")).strip()
            match = re.fullmatch(r"(?:lib)?(\d+)", library_text,
                                 flags=re.IGNORECASE)
            if not match:
                raise ValueError(
                    f"identity event has invalid library: {library_text!r}")
            library = int(match.group(1))
            raw_identity = str(row.get("unexpected_component", "")).strip()
            raw_components = _identity_components(raw_identity)
            identity = _canonical_identity(raw_identity)
            try:
                n_cells = int(float(str(
                    row.get("n_implicated_cells", "0")).strip() or 0))
            except ValueError as exc:
                raise ValueError(
                    f"identity event {row.get('event_id')} has invalid "
                    "n_implicated_cells") from exc
            reasons = []
            if str(row.get("event_scope", "")).strip() != "EXACT_IDENTITY":
                reasons.append("not_exact_identity")
            if str(row.get("event_class", "")).strip() not in \
                    AMBIENT_SWAP_SUPPORTED_EVENT_CLASSES:
                reasons.append("unsupported_event_class")
            if str(row.get("event_confidence", "")).strip() not in \
                    AMBIENT_SWAP_SUPPORTED_EVENT_CONFIDENCES:
                reasons.append("below_supported_event_confidence")
            if n_cells < min_cells:
                reasons.append("below_event_mass_policy")
            if (len(raw_components) > 1 and
                    len(set(raw_components)) == 1):
                reasons.append("homotet_ploidy_event_not_sample_swap")
            if not identity:
                reasons.append("empty_candidate_identity")
            selected = not reasons
            audit = {
                **row,
                "library_num": library,
                "candidate_identity": identity,
                "n_implicated_cells_int": n_cells,
                "ambient_swap_selected": selected,
                "ambient_swap_exclusion_reason": ";".join(reasons) or "NA",
            }
            audit_rows.append(audit)
            if selected:
                by_library.setdefault(library, []).append(audit)
    selected_events = sum(len(rows) for rows in by_library.values())
    if selected_events == 0:
        raise ValueError(
            "reconciliation contains no supported exact-identity unexpected "
            "events for ambient swap testing")
    result = {
        "event_path": event_path,
        "event_record": _identity_ambient_file_record(event_path),
        "manifest_path": manifest_path,
        "manifest_record": _identity_ambient_file_record(manifest_path),
        "manifest": manifest,
        "by_library": by_library,
        "audit_rows": audit_rows,
        "selected_event_count": selected_events,
        "selected_library_count": len(by_library),
        "event_min_cells": min_cells,
    }
    _AMBIENT_SWAP_DISCOVERY_CACHE[cache_key] = result
    return {
        **result,
        "by_library": {
            library: [dict(row) for row in rows]
            for library, rows in by_library.items()
        },
    }


def ambient_swap_discovery_id(discovery):
    policy = re.sub(
        r"[^A-Za-z0-9_.-]+", "_",
        str(discovery["manifest"].get("policy_version", "policy")))
    generation_basis = "\n".join((
        discovery["event_record"]["sha256"],
        AMBIENT_SWAP_TEST_PLAN_VERSION,
        "heterotypic_proposal_requires_tetraploid_metadata=true",
        "post_gate_event_mass_required=true",
    ))
    generation_hash = hashlib.sha256(
        generation_basis.encode("utf-8")).hexdigest()[:10]
    return f"auto_{policy[:40]}_{generation_hash}"


def get_ambient_swap_test_root(lib_num, discovery_id):
    return os.path.join(
        get_demux_dir(lib_num), AMBIENT_SWAP_TEST_DIRNAME, discovery_id)


def get_ambient_swap_test_arm_prefix(
        lib_num, condition, arm_key, discovery_id):
    if arm_key not in AMBIENT_SWAP_TEST_ARMS:
        raise ValueError(f"unknown ambient swap-test arm: {arm_key}")
    root = get_ambient_swap_test_root(lib_num, discovery_id)
    plan_path = Path(root, "plan", f"lib{lib_num}.ambient_swap_test_plan.json")
    if check_file_exists(plan_path):
        plan = json.loads(plan_inputs.input_text(plan_path))
        tag = plan.get("arm_cache_tags", {}).get(arm_key)
        if tag:
            return os.path.join(os.path.dirname(root), "numerical_fits", tag, str(condition),
                                arm_key, f"lib{lib_num}_demuxed")
    return os.path.join(root, "conditions", str(condition), arm_key, f"lib{lib_num}_demuxed")


def get_ambient_swap_test_output_root(args, cond_list, discovery_id, *, names=None):
    names = AMBIENT_CONDITION_SHORT_NAMES if names is None else names
    conditions = [condition["abbrev"] for condition in cond_list]
    short_conditions = [
        names.get(condition, condition)
        for condition in conditions]
    if len(conditions) == 1:
        label = _ambient_condition_slug(
            f"{short_conditions[0]}__ambient-swap-test")
    else:
        digest = hashlib.sha1(
            "\n".join(conditions).encode("utf-8")).hexdigest()[:10]
        label = f"selected_{len(conditions)}__ambient-swap-test_{digest}"
    return os.path.join(
        os.path.abspath(args.ambient_plot_root), label, discovery_id)


def _read_reconciliation_decision_rows(path):
    with _open_text_auto(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "barcode", "original_demux_assignment",
            "current_refined_assignment", "current_ploidy",
            "proposed_donor_genotype", "proposed_droplet_state",
            "proposed_biological_ploidy",
            "proposed_biological_admissibility", "final_action",
            "decision_confidence", "reassignment_applied",
            "explicit_multiplet_evidence", "occupancy_resolution_status",
            "library_exchange_evidence_eligible", "event_id",
        }
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError(
                f"reconciliation decision schema missing {sorted(missing)}: "
                f"{path}")
        rows = {}
        for row in reader:
            barcode = str(row.get("barcode", "")).strip()
            if not barcode:
                raise ValueError(
                    f"reconciliation decision row has empty barcode: {path}")
            if barcode in rows:
                raise ValueError(
                    f"duplicate reconciliation barcode {barcode}: {path}")
            rows[barcode] = row
    return rows


def _ambient_swap_diploid_to_heterotypic(row):
    """Return whether one proposal crosses diploid -> heterotypic tetraploid."""
    proposed_components = _identity_components(
        row.get("proposed_donor_genotype", ""))
    if (len(proposed_components) != 2 or
            len(set(proposed_components)) != 2):
        return False

    current_ploidy = str(row.get("current_ploidy", "")).strip().upper()
    if current_ploidy in {
            "T", "TET", "TETRAPLOID", "HOMOTYPIC", "HETEROTYPIC"}:
        return False
    if current_ploidy in {"D", "DIP", "DIPLOID"}:
        return True

    current_identity = (
        row.get("current_refined_assignment", "") or
        row.get("original_demux_assignment", ""))
    current_components = _identity_components(current_identity)
    return len(set(current_components)) == 1


def _ambient_swap_row_eligibility(row):
    """Return the upstream-policy basis for testing one proposed assignment."""
    proposed = _canonical_identity(row.get("proposed_donor_genotype", ""))
    original = _canonical_identity(
        row.get("current_refined_assignment", "") or
        row.get("original_demux_assignment", ""))
    if not proposed or proposed == original:
        return False, "no_identity_change"
    if str(row.get("proposed_droplet_state", "")).strip() != "SINGLE_CELL":
        return False, "not_single_cell"
    if str(row.get("proposed_biological_admissibility", "")).strip() not in {
            "BIOLOGICAL_SINGLE_CELL_ALLOWED", "SINGLET_IDENTITY_CANDIDATE"}:
        return False, "biologically_inadmissible"
    if _truthy(row.get("explicit_multiplet_evidence")):
        return False, "explicit_multiplet_evidence"
    if str(row.get("occupancy_resolution_status", "")).strip() in {
            "DONOR_PAIR_CELLULAR_ORIGIN_UNRESOLVED",
            "HOMOTET_VS_SAME_DONOR_DOUBLET_UNRESOLVED"}:
        return False, "occupancy_unresolved"
    if _ambient_swap_diploid_to_heterotypic(row):
        if str(row.get("proposed_biological_ploidy", "")).strip().upper() \
                != "TETRAPLOID":
            return False, "heterotypic_proposal_lacks_tetraploid_metadata"
    if _truthy(row.get("reassignment_applied")):
        return True, "upstream_reassignment_applied"
    if _truthy(row.get("library_exchange_evidence_eligible")):
        return True, "upstream_library_exchange_eligible"
    confidence = str(row.get("decision_confidence", "")).strip()
    if confidence == "DECISIVE":
        return True, "upstream_decisive_not_applied"
    if confidence == "STRONG_NOT_AUTOAPPLIED":
        return True, "upstream_strong_not_autoapplied"
    return False, "not_supported_by_upstream_policy"


def _swap_profile_spec(lib_num, raw_prefix, roster, profile=None, diagnostics=None):
    files = {k: raw_prefix + "." + k for k in ("counts", "condf", "samples")}
    files.update(donors=roster, filtered=get_filtered_barcodes(lib_num),
                 producer=os.path.join(SOFTWARE_BIN, "tet_ambient_profile"))
    spec = dict(scope=dict(kind="empty_profile", library=int(lib_num)),
                files=files, parameters=dict(
                    max_empty=AMBIENT_VALIDATION_PROFILE_MAX_EMPTY, seed=AMBIENT_VALIDATION_PROFILE_SEED,
                    starts=AMBIENT_VALIDATION_PROFILE_STARTS, bootstrap=0, cell_fraction=0,
                    panel="interindividual", error_ref=.001, error_alt=.001,
                    min_successful=AMBIENT_VALIDATION_PROFILE_MIN_SUCCESSFUL_STARTS,
                    threads=int(_RUN_PARAMETERS["project"]["SBATCH_RESOURCES"]
                                ["generate_ambient_swap_profile_script"]["cpus"])))
    if profile is not None:
        spec.update(outputs=dict(profile=profile, diagnostics=diagnostics), receipt=profile+".fit_receipt.json",
                    lock=profile+".writer.lock")
    return spec


def prepare_ambient_swap_test_plan(lib_num, args, discovery=None):
    """Build one active-current-versus-proposed overlay per library."""
    discovery = discovery or discover_ambient_swap_events(args)
    discovery_id = ambient_swap_discovery_id(discovery)
    requested_rows = list(discovery["by_library"].get(int(lib_num), ()))
    requested = {
        _canonical_identity(row["candidate_identity"]): row
        for row in requested_rows
    }
    if len(requested) != len(requested_rows):
        raise ValueError(
            f"lib{lib_num} reconciliation emitted duplicate supported exact-"
            "identity events")
    if not requested:
        return {
            "schema_version": 1,
            "plan_version": AMBIENT_SWAP_TEST_PLAN_VERSION,
            "library": int(lib_num),
            "discovery_id": discovery_id,
            "event_path": discovery["event_path"],
            "applicable": False,
            "skip_reason": (
                "reconciliation found no supported unexpected exact-identity "
                "event in this library"),
            "candidate_identities": [],
        }

    demux_prefix = get_demux_prefix(lib_num)
    original_assignments_path = demux_prefix + ".assignments"
    samples_path = demux_prefix + ".samples"
    decisions_path = get_reconciled_cells_path(lib_num)
    original_receivers_path = get_expected_lines(lib_num)
    original_donors_path = get_individual_ambient_candidates(lib_num)
    required = (
        original_assignments_path, samples_path, decisions_path,
        original_receivers_path, original_donors_path,
    )
    missing = [path for path in required if not check_file_exists(path)]
    if missing:
        raise FileNotFoundError(
            "ambient swap test requires completed demux and reconciliation; "
            "missing: " + ", ".join(missing))

    demux_rows = _read_assignment_rows(original_assignments_path)
    decision_rows = _read_reconciliation_decision_rows(decisions_path)
    unknown_barcodes = sorted(set(decision_rows) - set(demux_rows))
    if unknown_barcodes:
        raise ValueError(
            "reconciliation ledger contains barcodes absent from demux "
            "assignments (first 10): " + ", ".join(unknown_barcodes[:10]))

    selected = {}
    excluded_counts = {
        identity: {} for identity in requested
    }
    matched_rows = {identity: 0 for identity in requested}
    requested_event_ids = {
        identity: str(row.get("event_id", "")).strip()
        for identity, row in requested.items()
    }
    for barcode, row in decision_rows.items():
        proposed = _canonical_identity(
            row.get("proposed_donor_genotype", ""))
        if proposed not in requested:
            continue
        if (str(row.get("event_id", "")).strip() !=
                requested_event_ids[proposed]):
            continue
        matched_rows[proposed] += 1
        eligible, basis = _ambient_swap_row_eligibility(row)
        if not eligible:
            counts = excluded_counts[proposed]
            counts[basis] = counts.get(basis, 0) + 1
            continue
        recorded_original = _canonical_identity(
            row.get("original_demux_assignment", ""))
        observed_original = _canonical_identity(demux_rows[barcode][1])
        if not recorded_original or recorded_original != observed_original:
            raise ValueError(
                f"lib{lib_num} reconciliation/demux identity mismatch for "
                f"{barcode}: {recorded_original!r} != {observed_original!r}")
        comparison_current = _canonical_identity(
            row.get("current_refined_assignment", "")) or observed_original
        selected[barcode] = {
            "row": row,
            "original_identity": comparison_current,
            "candidate_identity": proposed,
            "inclusion_basis": basis,
        }

    # Event mass was established upstream before this stage's independent
    # cell-level NN/occupancy gates. Reapply the same floor to the surviving
    # cells so a handful of eligible outliers cannot keep an identity alive.
    post_gate_counts = {identity: 0 for identity in requested}
    for item in selected.values():
        post_gate_counts[item["candidate_identity"]] += 1
    below_mass = {
        identity for identity, count in post_gate_counts.items()
        if 0 < count < discovery["event_min_cells"]
    }
    if below_mass:
        for barcode in list(selected):
            identity = selected[barcode]["candidate_identity"]
            if identity not in below_mass:
                continue
            del selected[barcode]
            counts = excluded_counts[identity]
            reason = "below_event_mass_after_cell_eligibility"
            counts[reason] = counts.get(reason, 0) + 1

    if not selected:
        details = "; ".join(
            f"{identity}: matched={matched_rows[identity]}, "
            f"eligible={post_gate_counts[identity]}"
            for identity in sorted(requested))
        return {
            "schema_version": 1,
            "plan_version": AMBIENT_SWAP_TEST_PLAN_VERSION,
            "library": int(lib_num),
            "discovery_id": discovery_id,
            "event_path": discovery["event_path"],
            "applicable": False,
            "skip_reason": (
                "no discovered-event cell passed upstream reconciliation "
                f"eligibility ({details})"),
            "candidate_identities": sorted(requested),
        }

    selected_candidates = sorted({
        item["candidate_identity"] for item in selected.values()})
    original_receivers = _read_identity_lines(original_receivers_path)
    receiver_keys = {_canonical_identity(x) for x in original_receivers}
    receiver_lines = list(original_receivers)
    for identity in selected_candidates:
        if identity not in receiver_keys:
            receiver_lines.append(identity)
            receiver_keys.add(identity)
    production_donors = set(_read_identity_lines(original_donors_path))
    for identity in selected_candidates:
        production_donors.update(_identity_components(identity))
    samples = set(_read_identity_lines(samples_path))
    unknown_donors = sorted(production_donors - samples)
    if unknown_donors:
        raise ValueError(
            f"lib{lib_num} discovered candidate components absent from .samples: "
            + ", ".join(unknown_donors))

    root = get_ambient_swap_test_root(lib_num, discovery_id)
    plan_dir = os.path.join(root, "plan")
    profile_dir = os.path.join(root, "fixed_profile")
    paths = {
        "current_assignments": os.path.join(
            plan_dir, f"lib{lib_num}.comparison_current_overlay.assignments"),
        "candidate_assignments": os.path.join(
            plan_dir, f"lib{lib_num}.candidate_overlay.assignments"),
        "receiver_lines": os.path.join(
            plan_dir, f"lib{lib_num}.receiver_lines.txt"),
        "production_roster": os.path.join(
            plan_dir, f"lib{lib_num}.production_roster.txt"),
        "candidate_cells": os.path.join(
            plan_dir, f"lib{lib_num}.candidate_cells.tsv"),
        "cell_strata": os.path.join(
            plan_dir, f"lib{lib_num}.cell_strata.tsv"),
        "event_discovery": os.path.join(
            plan_dir, f"lib{lib_num}.event_discovery.tsv"),
    }

    current_lines = []
    overlay_lines = []
    selected_originals = {
        item["original_identity"] for item in selected.values()}
    for barcode, demux_row in demux_rows.items():
        decision = decision_rows.get(barcode, {})
        current_identity = (
            _canonical_identity(decision.get("current_refined_assignment", ""))
            or _canonical_identity(demux_row[1]))
        current_type = "D" if "+" in current_identity else "S"
        current_lines.append("\t".join((
            barcode, current_identity, current_type, demux_row[3])))
        identity = (
            selected[barcode]["candidate_identity"]
            if barcode in selected else current_identity)
        assignment_type = "D" if "+" in identity else "S"
        overlay_lines.append("\t".join((
            barcode, identity, assignment_type, demux_row[3])))
    _write_if_changed(
        paths["current_assignments"],
        "\n".join(current_lines) + "\n")
    _write_if_changed(
        paths["candidate_assignments"],
        "\n".join(overlay_lines) + "\n")
    _write_if_changed(
        paths["receiver_lines"],
        "".join(f"{identity}\n" for identity in receiver_lines))
    _write_if_changed(
        paths["production_roster"],
        "".join(f"{identity}\n" for identity in sorted(production_donors)))

    candidate_header = (
        "barcode\toriginal_identity\tcandidate_identity\tevent_id"
        "\tdecision_confidence\tfinal_action\treassignment_applied"
        "\tlibrary_exchange_evidence_eligible\tinclusion_basis"
        "\tcurrent_ploidy\tproposed_biological_ploidy"
        "\tnn_prob_tetraploid\tnn_qc_pass")
    candidate_lines = [candidate_header]
    basis_counts = {identity: {} for identity in requested}
    applied_counts = {identity: 0 for identity in requested}
    selected_counts = {identity: 0 for identity in requested}
    for barcode in sorted(selected):
        item = selected[barcode]
        row = item["row"]
        identity = item["candidate_identity"]
        selected_counts[identity] += 1
        basis = item["inclusion_basis"]
        basis_counts[identity][basis] = basis_counts[identity].get(basis, 0) + 1
        applied_counts[identity] += int(_truthy(row.get("reassignment_applied")))
        candidate_lines.append("\t".join((
            barcode,
            item["original_identity"],
            identity,
            str(row.get("event_id", "")).strip() or "NA",
            str(row.get("decision_confidence", "")).strip() or "NA",
            str(row.get("final_action", "")).strip() or "NA",
            "TRUE" if _truthy(row.get("reassignment_applied")) else "FALSE",
            "TRUE" if _truthy(row.get(
                "library_exchange_evidence_eligible")) else "FALSE",
            basis,
            str(row.get("current_ploidy", "")).strip() or "NA",
            str(row.get("proposed_biological_ploidy", "")).strip() or "NA",
            str(row.get("nn_prob_tetraploid", "")).strip() or "NA",
            "TRUE" if _truthy(row.get("nn_qc_pass")) else "FALSE",
        )))
    _write_if_changed(
        paths["candidate_cells"], "\n".join(candidate_lines) + "\n")

    strata_lines = [
        "barcode\toriginal_identity\tcandidate_identity\tstratum"]
    for barcode, demux_row in demux_rows.items():
        decision = decision_rows.get(barcode, {})
        original = (
            _canonical_identity(decision.get("current_refined_assignment", ""))
            or _canonical_identity(demux_row[1]))
        if barcode in selected:
            candidate = selected[barcode]["candidate_identity"]
            stratum = "candidate_cell"
        elif original in selected_originals:
            candidate = "NA"
            stratum = "source_control"
        else:
            candidate = "NA"
            stratum = "background"
        strata_lines.append("\t".join((
            barcode, original, candidate, stratum)))
    _write_if_changed(
        paths["cell_strata"], "\n".join(strata_lines) + "\n")

    match_lines = [
        "library\tcandidate_identity\tevent_id\tevent_class"
        "\tevent_confidence\tn_implicated_cells\tevent_min_cells_policy"
        "\tmatched_decision_rows\tselected_cells\tapplied_selected_cells"
        "\tinclusion_bases\texclusion_reasons\tevent_reason"]
    for identity in sorted(requested):
        event_row = requested[identity]
        match_lines.append("\t".join((
            f"lib{lib_num}",
            identity,
            str(event_row.get("event_id", "")).strip() or "NA",
            str(event_row.get("event_class", "")).strip() or "NA",
            str(event_row.get("event_confidence", "")).strip() or "NA",
            str(event_row.get("n_implicated_cells_int", 0)),
            str(discovery["event_min_cells"]),
            str(matched_rows[identity]),
            str(selected_counts[identity]),
            str(applied_counts[identity]),
            ";".join(
                f"{key}:{value}" for key, value in
                sorted(basis_counts[identity].items())) or "NA",
            ";".join(
                f"{key}:{value}" for key, value in
                sorted(excluded_counts[identity].items())) or "NA",
            str(event_row.get("event_reason", "")).strip() or "NA",
        )))
    _write_if_changed(
        paths["event_discovery"], "\n".join(match_lines) + "\n")

    raw_prefix = os.path.join(get_demux_dir(lib_num), f"lib{lib_num}_raw")
    inputs = {
        "identity_events": discovery["event_record"],
        "reconciliation_manifest": discovery["manifest_record"],
        "demux_original_assignments": _identity_ambient_file_record(
            original_assignments_path),
        "comparison_current_assignments": _identity_ambient_file_record(
            paths["current_assignments"]),
        "reconciled_cells": _identity_ambient_file_record(decisions_path),
        "raw_counts": _identity_ambient_file_record(
            raw_prefix + ".counts"),
        "raw_condf": _identity_ambient_file_record(raw_prefix + ".condf"),
        "raw_samples": _identity_ambient_file_record(raw_prefix + ".samples"),
        "demux_counts": _identity_ambient_file_record(demux_prefix + ".counts"),
        "demux_condf": _identity_ambient_file_record(demux_prefix + ".condf"),
        "samples": _identity_ambient_file_record(samples_path),
        "filtered_barcodes": _identity_ambient_file_record(
            get_filtered_barcodes(lib_num)),
    }
    rosters = {
        key: _identity_ambient_file_record(path)
        for key, path in paths.items()
    }
    payload = {
        "plan_version": AMBIENT_SWAP_TEST_PLAN_VERSION,
        "library": int(lib_num),
        "discovery_id": discovery_id,
        "applicable": True,
        "profile_method": {
            "max_empty": AMBIENT_VALIDATION_PROFILE_MAX_EMPTY,
            "seed": AMBIENT_VALIDATION_PROFILE_SEED,
            "bootstrap": 0,
            "profile_starts": AMBIENT_VALIDATION_PROFILE_STARTS,
            "roster": "original_donors_plus_discovered_candidate_components",
        },
        "cell_eligibility": {
            "heterotypic_proposal_requires_tetraploid_metadata": True,
            "event_mass_reapplied_after_cell_gates": True,
            "event_min_cells": discovery["event_min_cells"],
        },
        "inputs": inputs,
        "rosters": rosters,
    }
    fingerprint = hashlib.sha256(json.dumps(
        payload, sort_keys=True, separators=(",", ":")).encode(
            "utf-8")).hexdigest()
    profile_spec = _swap_profile_spec(lib_num, raw_prefix, paths["production_roster"])
    profile_tag = ambient_fit_receipt.numerical_inputs(profile_spec)["key"]
    profile_dir = os.path.join(os.path.dirname(root), "fixed_profiles", profile_tag)
    tags = {}
    for arm_key, arm in AMBIENT_SWAP_TEST_ARMS.items():
        local_inputs = {k: inputs[k]["sha256"] for k in ("demux_counts", "demux_condf", "samples")}
        local_inputs.update({k: rosters[k]["sha256"] for k in
                             ("receiver_lines", "production_roster",
                              "current_assignments" if arm["assignment_key"] == "original_assignments"
                              else arm["assignment_key"])})
        if arm["profile_mode"] == "fixed":
            local_inputs["profile_recipe"] = profile_tag
        tags[arm_key] = ambient_fit_receipt.fingerprint(local_inputs)
    plan = {
        **payload,
        **paths,
        "schema_version": 1,
        "plan_fingerprint": fingerprint,
        "root": root,
        "plan_dir": plan_dir,
        "profile_dir": profile_dir,
        "event_path": discovery["event_path"],
        "reconciliation_manifest": discovery["manifest_path"],
        "original_assignments": paths["current_assignments"],
        "raw_prefix": raw_prefix,
        "demux_prefix": demux_prefix,
        "fixed_profile": os.path.join(
            profile_dir,
            f"lib{lib_num}.discovered_candidates_50k_{profile_tag}.contam_prof"),
        "fixed_diagnostics": os.path.join(
            profile_dir,
            f"lib{lib_num}.discovered_candidates_50k_{profile_tag}.diagnostics.tsv"),
        "candidate_identities": selected_candidates,
        "requested_candidate_identities": sorted(requested),
        "n_selected_cells": len(selected),
        "n_source_controls": sum(
            1 for line in strata_lines[1:] if line.endswith("\tsource_control")),
        "production_roster_list": sorted(production_donors),
        "skip_reason": "",
    }
    plan["profile_spec"] = _swap_profile_spec(
        lib_num, raw_prefix, paths["production_roster"], plan["fixed_profile"], plan["fixed_diagnostics"])
    plan["profile_key"] = profile_tag
    plan["arm_cache_tags"] = tags
    plan_path = os.path.join(
        plan_dir, f"lib{lib_num}.ambient_swap_test_plan.json")
    plan["plan_path"] = plan_path
    _write_if_changed(
        plan_path, json.dumps(plan, indent=2, sort_keys=True) + "\n")
    return plan


# =============================================================================
# AMBIENT_VALIDATE: production fixed-profile assignment validation
# =============================================================================

def get_ambient_validation_root(lib_num, candidate_set="applied"):
    return os.path.join(
        get_demux_dir(lib_num), IDENTITY_AMBIENT_DIRNAME,
        _identity_ambient_candidate_set(candidate_set),
        AMBIENT_VALIDATION_DIRNAME)


def get_ambient_validation_fixed_prefix(
        lib_num, condition, arm_key, candidate_set="applied"):
    if arm_key not in AMBIENT_VALIDATION_FIXED_ARMS:
        raise ValueError(f"unknown ambient validation arm: {arm_key}")
    return os.path.join(
        get_ambient_validation_root(lib_num, candidate_set),
        "conditions", str(condition), arm_key, f"lib{lib_num}_demuxed")


def _ambient_validation_large_file_record(path):
    """Record a large immutable payload without an expensive content scan."""
    path = os.path.abspath(path)
    stat_result = os.stat(path)
    return {
        "path": path,
        "size_bytes": int(stat_result.st_size),
        "mtime_ns": int(stat_result.st_mtime_ns),
        "sha256": "",
        "fingerprint_basis": "size_mtime",
    }


def prepare_ambient_validation_plan(lib_num, candidate_set="applied"):
    """Freeze the applied targets and production donor roster for E/F.

    Libraries without an applied donor addition are valid but not applicable;
    callers skip them rather than failing an all-library production run.
    """
    candidate_set = _identity_ambient_candidate_set(candidate_set)
    if candidate_set != "applied":
        raise ValueError(
            "AMBIENT_VALIDATE always uses the applied reconciliation set")
    comparison = prepare_identity_ambient_comparison(
        lib_num, candidate_set=candidate_set)
    targets = sorted(set(comparison.get("added_candidate_components", ())))
    if not targets:
        return {
            "schema_version": 1,
            "plan_version": AMBIENT_VALIDATION_PLAN_VERSION,
            "library": int(lib_num),
            "candidate_set": candidate_set,
            "applicable": False,
            "skip_reason": "no applied reconciliation added a donor component",
            "targets_list": [],
            "identity_ambient_plan_fingerprint": comparison["plan_fingerprint"],
        }
    production = sorted(set(_read_identity_lines(
        comparison["augmented_ambient_candidates"])))
    samples_path = get_demux_prefix(lib_num) + ".samples"
    samples = _read_identity_lines(samples_path)
    unknown = sorted(set(production) - set(samples))
    if unknown:
        raise ValueError(
            f"lib{lib_num} production donors absent from .samples: "
            + ", ".join(unknown))
    root = get_ambient_validation_root(lib_num, candidate_set)
    plan_dir = os.path.join(root, "plan")
    profile_dir = os.path.join(root, "fixed_profile")
    paths = {
        "targets": os.path.join(plan_dir, f"lib{lib_num}.targets.txt"),
        "production_roster": os.path.join(
            plan_dir, f"lib{lib_num}.production_roster.txt"),
    }
    values = {
        "targets": targets,
        "production_roster": production,
    }
    for key, path in paths.items():
        _write_if_changed(path, "".join(f"{value}\n" for value in values[key]))

    payload = {
        "plan_version": AMBIENT_VALIDATION_PLAN_VERSION,
        "library": int(lib_num),
        "candidate_set": candidate_set,
        "applicable": True,
        "identity_ambient_plan_fingerprint": comparison["plan_fingerprint"],
        "profile_method": {
            "max_empty": AMBIENT_VALIDATION_PROFILE_MAX_EMPTY,
            "seed": AMBIENT_VALIDATION_PROFILE_SEED,
            "bootstrap": 0,
            "profile_starts": AMBIENT_VALIDATION_PROFILE_STARTS,
            "roster": "applied_production_augmented",
        },
        "inputs": {
            "raw_counts": _ambient_validation_large_file_record(os.path.join(
                get_demux_dir(lib_num), f"lib{lib_num}_raw.counts")),
            "raw_condf": _identity_ambient_file_record(os.path.join(
                get_demux_dir(lib_num), f"lib{lib_num}_raw.condf")),
            "samples": _identity_ambient_file_record(samples_path),
            "filtered_barcodes": _identity_ambient_file_record(
                get_filtered_barcodes(lib_num)),
            "scrutiny_cells": _identity_ambient_file_record(
                comparison["scrutiny_cells"]),
        },
        "rosters": {
            key: _identity_ambient_file_record(path)
            for key, path in paths.items()
        },
    }
    fingerprint = hashlib.sha256(json.dumps(
        payload, sort_keys=True, separators=(",", ":")).encode(
            "utf-8")).hexdigest()
    profile_tag = fingerprint[:12]
    plan = {
        **payload,
        **paths,
        "schema_version": 1,
        "plan_fingerprint": fingerprint,
        "root": root,
        "plan_dir": plan_dir,
        "profile_dir": profile_dir,
        "context_path": comparison["context_path"],
        "scrutiny_cells": comparison["scrutiny_cells"],
        "raw_prefix": os.path.join(get_demux_dir(lib_num), f"lib{lib_num}_raw"),
        "demux_prefix": get_demux_prefix(lib_num),
        "fixed_profile": os.path.join(
            profile_dir,
            f"lib{lib_num}.production_50k_{profile_tag}.contam_prof"),
        "fixed_diagnostics": os.path.join(
            profile_dir,
            f"lib{lib_num}.production_50k_{profile_tag}.diagnostics.tsv"),
        "targets_list": targets,
        "production_roster_list": production,
        "skip_reason": "",
    }
    plan_path = os.path.join(
        plan_dir, f"lib{lib_num}.fixed_profile_validation_plan.json")
    plan["plan_path"] = plan_path
    _write_if_changed(
        plan_path, json.dumps(plan, indent=2, sort_keys=True) + "\n")
    return plan


def ambient_validation_profile_outputs_complete(plan):
    if "profile_spec" in plan:
        return ambient_fit_receipt.ready(plan["profile_spec"])
    if not all(check_file_exists(path) for path in (
            plan["fixed_profile"], plan["fixed_diagnostics"])):
        return False
    metrics = {}
    try:
        with open(plan["fixed_diagnostics"], "r", encoding="utf-8") as handle:
            for row in csv.reader(handle, delimiter="\t"):
                if len(row) >= 2 and row[0] != "metric":
                    metrics[row[0]] = row[1]
        successful_starts = int(float(
            metrics.get("profile_starts_successful", "0")))
    except (OSError, TypeError, ValueError):
        return False
    return (
        successful_starts >=
        AMBIENT_VALIDATION_PROFILE_MIN_SUCCESSFUL_STARTS and
        metrics.get("bulk_log_likelihood_valid", "").lower() == "true"
    )


def _ambient_validation_plan_guard_shell(plan):
    return f'''python3 - "{plan['plan_path']}" "{plan['plan_fingerprint']}" <<'PY'
import hashlib
import json
import os
import sys

path, expected_fingerprint = sys.argv[1:]
with open(path, "r", encoding="utf-8") as handle:
    plan = json.load(handle)
if plan.get("plan_fingerprint") != expected_fingerprint:
    raise SystemExit("ERROR: ambient validation plan fingerprint changed")
for section in ("inputs", "rosters"):
    records = plan.get(section, {{}})
    if not records:
        raise SystemExit(f"ERROR: ambient validation plan lacks {{section}} records")
    for name, record in records.items():
        record_path = str(record.get("path", ""))
        if not os.path.isfile(record_path):
            raise SystemExit(f"ERROR: ambient validation {{section}} file missing: {{name}}: {{record_path}}")
        if os.path.getsize(record_path) != int(record.get("size_bytes", -1)):
            raise SystemExit(f"ERROR: ambient validation {{section}} size changed: {{name}}")
        expected_mtime = record.get("mtime_ns")
        if (expected_mtime is not None and
                os.stat(record_path).st_mtime_ns != int(expected_mtime)):
            raise SystemExit(f"ERROR: ambient validation {{section}} mtime changed: {{name}}")
        expected_digest = str(record.get("sha256", ""))
        if not expected_digest:
            continue
        digest = hashlib.sha256()
        with open(record_path, "rb") as source:
            for block in iter(lambda: source.read(1024 * 1024), b""):
                digest.update(block)
        if digest.hexdigest() != expected_digest:
            raise SystemExit(f"ERROR: ambient validation {{section}} digest changed: {{name}}")
PY'''


def generate_ambient_validation_profile_script(lib_num, plan, force=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_ambient_validation_profile_script."""
    return orchestrator_jobs.generate_ambient_validation_profile_script(lib_num, plan, force)


def _ambient_validation_output_cleanup(prefix):
    suffixes = (
        ".contam_prof", ".contam_rate", ".allele_ratio",
        ".contam_diagnostics.tsv", ".cell_source_profile.tsv",
        ".profile_fit_diagnostics.tsv", ".condf_coverage.tsv",
        ".run_contract.json", ".decontam.assignments", ".model_fit.tsv",
        ".geometry_gate_audit.tsv", ".pass1.contam_prof",
        ".pass1.contam_rate", ".pass1.decontam.assignments",
        ".fixed_ambient_validation_arm.tsv",
    )
    return " ".join(shlex.quote(prefix + suffix) for suffix in suffixes)


def ambient_validation_fixed_outputs_complete(prefix, cond):
    required = (
        ".contam_prof", ".contam_rate", ".allele_ratio",
        ".contam_diagnostics.tsv", ".cell_source_profile.tsv",
        ".profile_fit_diagnostics.tsv", ".condf_coverage.tsv",
        ".run_contract.json", ".decontam.assignments", ".model_fit.tsv",
        ".fixed_ambient_validation_arm.tsv",
    )
    if cond.get("runner") == "geometry_gated":
        required += (".geometry_gate_audit.tsv",)
    return all(check_file_exists(prefix + suffix) for suffix in required)


def generate_ambient_validation_fixed_script(lib_num, cond, args, plan, dep_job_id=None, force=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_ambient_validation_fixed_script."""
    return orchestrator_jobs.generate_ambient_validation_fixed_script(lib_num, cond, args, plan, dep_job_id, force)


def _ambient_validation_read_two_column(path):
    """Compatibility entry; implementation: ambient_figures._ambient_validation_read_two_column."""
    return _ambient_figures()._ambient_validation_read_two_column(path)


def ambient_validation_worker(spec_path):
    """Compatibility entry; implementation: ambient_figures.ambient_validation_worker."""
    return _ambient_figures().ambient_validation_worker(spec_path)


def generate_ambient_validation_aggregate_script(args, cond_list, plans, fixed_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_ambient_validation_aggregate_script."""
    return orchestrator_jobs.generate_ambient_validation_aggregate_script(args, cond_list, plans, fixed_job_ids)


def generate_ambient_swap_profile_script(lib_num, plan, force=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_ambient_swap_profile_script."""
    return orchestrator_jobs.generate_ambient_swap_profile_script(lib_num, plan, force)


def ambient_swap_arm_outputs_complete(lib_num, cond, plan, *, refresh_annotation=False):
    try:
        return all(ambient_fit_receipt.ready(
            _ambient_arm_fit_spec(lib_num, cond, k, plan=plan), refresh=refresh_annotation)
            for k in AMBIENT_SWAP_TEST_ARMS)
    except (OSError, ValueError, KeyError):
        return False


def generate_ambient_swap_arm_script(lib_num, cond, plan, dep_job_id=None, force=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_ambient_swap_arm_script."""
    return orchestrator_jobs.generate_ambient_swap_arm_script(lib_num, cond, plan, dep_job_id, force)



def generate_ambient_swap_aggregate_script(args, cond_list, plans, discovery, arm_job_ids=None, *, science_only=False, describe=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_ambient_swap_aggregate_script."""
    return orchestrator_jobs.generate_ambient_swap_aggregate_script(args, cond_list, plans, discovery, arm_job_ids, science_only=science_only, describe=describe)


# =============================================================================
# CLEANUP_RESULTS: retain newest completed products across all stage families
# =============================================================================

def _cleanup_nonempty_file(path):
    """Compatibility entry; implementation: orchestrator_workers._cleanup_nonempty_file."""
    return orchestrator_workers._cleanup_nonempty_file(path)


def _cleanup_profile_rank(generation):
    """Compatibility entry; implementation: orchestrator_workers._cleanup_profile_rank."""
    return orchestrator_workers._cleanup_profile_rank(generation)


def cleanup_results_worker(spec_path):
    """Compatibility entry; implementation: orchestrator_workers.cleanup_results_worker."""
    return orchestrator_workers.cleanup_results_worker(spec_path)


def generate_cleanup_results_script(lib_nums):
    """Compatibility entry; implementation: orchestrator_jobs.generate_cleanup_results_script."""
    return orchestrator_jobs.generate_cleanup_results_script(lib_nums)


# =============================================================================
# Job submission
# =============================================================================

_FULL_SUBMISSION = None
# Shared with shallow copies of the current CLI options. A deferred planner serializes
# this list after its sibling jobs have been submitted; scoring can proceed in parallel.
_PLOT_PARENT_JOBS = None


def _track_plot_parents(args):
    global _PLOT_PARENT_JOBS
    _PLOT_PARENT_JOBS = vars(args).setdefault("_plot_parent_jobs", [])
    # Also accept saved planner payloads produced before terminal plotting existed.
    if not hasattr(args, "_plot_conditions"):
        args._plot_conditions = args.conditions or [
            condition["abbrev"] for condition in resolve_condition_set(args.condition_set)]
        args._plot_assignment_source = args.contam_assignment_source
        args._plot_candidate_set = args.reconciliation_candidate_set


def _plot_script(args, libraries):
    options = dict(vars(args), contam_assignment_source=args._plot_assignment_source,
                   reconciliation_candidate_set=args._plot_candidate_set)
    options.pop("_plot_parent_jobs", None)
    payload = json.dumps({"args": options, "libraries": list(libraries)}, separators=(",", ":"))
    job = shlex.join(["python3", "-B", "-u", _identity_helper("orchestrate_tetraploid_swap.py"),
                      "--_render-plots", payload])
    return _write_identity_sbatch("plots", 'export MPLCONFIGDIR="$TMPDIR/matplotlib" MPLBACKEND=Agg\n' + job,
                                  cpus=args.identity_assessment_cpus, mem=args.identity_assessment_memory,
                                  modules=(*AMBIENT_PYTHON_MODULES, AMBIENT_R_MODULE))


def finish_plot_plan(graph, args, libraries):
    """Append the terminal renderer here, or let the last data-dependent planner do it."""
    if getattr(args, "donor_inventory_only", False):
        return
    deferred = [job for job in graph.jobs if job.deferred]
    if deferred:
        # The inventory/assessment payload must see the accepted IDs of parallel
        # reports too. Neither the planner nor its scientific children wait on them.
        if len(deferred) != 1:
            raise ValueError("Expected a single continuation for the final figures")
        last = deferred[0]
        graph.jobs.remove(last)
        graph.jobs.append(last)
        last.deferred["minimum"] += 1
        last.deferred["maximum"] += 1
        return

    # Slurm forgets terminal jobs after MinJobAge. Only still-live siblings from
    # previous dispatches can be referenced in a new job's dependency string.
    previous = set(getattr(args, "_plot_parent_jobs", ()))
    siblings = []
    if args.submit and previous:
        from getpass import getuser
        queue = subprocess.run(["squeue", "--noheader", "--user", getuser(), "--format=%i"],
                               check=True, capture_output=True, text=True)
        live = {row.partition("_")[0] for row in queue.stdout.split()}
        siblings = sorted(previous & live)
    return graph.add("plots", libraries=libraries, afterok=[job.id for job in graph.jobs], afterany=siblings,
                     build=lambda resolve: _plot_script(args, libraries))


def _schedule_plots(args, libraries, parents=()):
    from identity_plan_preview import JobPlan
    graph = JobPlan()
    graph.add("plots", libraries=libraries, afterok=parents,
              build=lambda resolve: _plot_script(args, libraries))
    from pipeline_figures import archive_path
    print("PLOTS: one final figure job using saved outputs for "
          f"{len(libraries)} libraries. Archive: {archive_path(sys.modules[__name__], args, libraries)}", flush=True)
    root = Path(args.identity_reconciliation_root)
    current = root / "aggregate/.identity_releases/current"
    print(f"  Identity results: {root}")
    if current.is_symlink():
        print(f"  Published now: {current.readlink().name}. PLOTS resolves the current release when its job starts.")
    if args.submit:
        graph.execute(sys.modules[__name__])
    return 0


class _FullRunSubmission:
    """Record each scheduler request before sending it and each received job ID."""

    def __init__(self, stream, submit):
        self.stream = stream
        self.submit = submit
        self.requested = False

    def record(self, event, **fields):
        row = dict(time=datetime.now(timezone.utc).isoformat(), event=event, **fields)
        self.stream.write(json.dumps(row, sort_keys=True) + "\n")
        self.stream.flush()
        os.fsync(self.stream.fileno())

    def request(self, command):
        if not self.submit:
            raise RuntimeError("A full-run planning invocation attempted a Slurm submission")
        self.record("request", argv=command)
        self.requested = True


def _run_full_workflow(args):
    """Protect generated job scripts while planning or submitting in this directory."""
    global _FULL_SUBMISSION
    work = Path(args.full_reconciliation_run)
    if not work.is_absolute():
        raise SystemExit("--full-reconciliation-run requires an absolute path")
    work.mkdir(parents=True, exist_ok=True)
    journal = work / "submission.jsonl"
    legacy = work / "submission.json"
    if legacy.exists():
        raise SystemExit(f"A submission is already recorded in {legacy}. Inspect that run and Slurm.")
    try:
        stream = journal.open("x", encoding="utf-8")
    except FileExistsError:
        raise SystemExit(f"Full-run launch already recorded or active. Inspect {journal} and Slurm before recovery.")
    with stream:
        ledger = _FullRunSubmission(stream, args.submit)
        _FULL_SUBMISSION = ledger
        try:
            ledger.record("launch" if args.submit else "plan",
                          pid=os.getpid(), host=os.uname().nodename, argv=sys.argv)
            status = run(args)
            if ledger.requested:
                ledger.record("submitted" if not status else "review_partial_submission", exit_code=status or 0)
            return status
        except BaseException as exc:
            if ledger.requested:
                ledger.record("review_partial_submission", error=f"{type(exc).__name__}: {exc}")
                print(f"Review the scheduler requests and accepted job IDs in {journal}.", file=sys.stderr)
            raise
        finally:
            _FULL_SUBMISSION = None
            if not ledger.requested:
                journal.unlink()


def submit_job(script_path, extra_args=(), chdir=None, *, held_dependencies=None):
    """Submit one script and return the Slurm job ID."""
    command = ["sbatch", "--parsable", f"--chdir={chdir or AGGREGATE_ROOT}",
               *extra_args, str(script_path)]
    # In a protected full launch the scheduler may have accepted a request
    # even if the reply is lost. Leave that case for accounting to resolve.
    ledger = _FULL_SUBMISSION
    if ledger is not None:
        ledger.request(command)
    from identity_submission import active, submission_rejected
    dispatch = active.get()
    token = dispatch.request(script_path, extra_args, held_dependencies) if dispatch else None
    if token:
        command.insert(1, "--comment="+token)
        if "--kill-on-invalid-dep=yes" not in extra_args:
            command.insert(2, "--kill-on-invalid-dep=yes")
    attempts = 1 if ledger is not None or dispatch else 2
    for attempt in range(1, attempts + 1):
        try:
            result = subprocess.run(command, capture_output=True, text=True, check=False)
        except OSError as exc:
            if dispatch:
                dispatch.rejected(token)
            detail = str(exc)
        else:
            response = result.stdout.strip()
            if result.returncode == 0:
                match = re.fullmatch(r"(\d+)(?:;[^;\s]+)?", response)
                if match is None:
                    raise RuntimeError(
                        f"sbatch returned success for {script_path} without a usable job ID: {response!r}. "
                        "Inspect Slurm before retrying.")
                job_id = match.group(1)
                if _PLOT_PARENT_JOBS is not None:
                    _PLOT_PARENT_JOBS.append(job_id)
                if dispatch:
                    dispatch.accepted(token,job_id)
                    refresh = getattr(dispatch, "refresh_root", None)
                    if refresh:
                        from identity_submission import record_refresh_jobs
                        record_refresh_jobs(refresh,[job_id])
                if ledger is not None:
                    ledger.record("accepted", job_id=job_id, response=response, script=str(script_path))
                return job_id
            detail = result.stderr.strip() or response or f"exit {result.returncode}"
            if dispatch and submission_rejected(detail):
                dispatch.rejected(token)
        if attempt < attempts:
            print(f"  WARNING: sbatch failed for {script_path}: {detail}. Retrying once.")
    raise RuntimeError(f"Could not confirm sbatch submission for {script_path}: {detail}")


def submit_job_array(script_path, dependencies_by_task, chdir=None, extra_args=()):
    """Install each element's prerequisites before releasing the array."""
    from identity_submission import active
    dispatch = active.get()
    if dispatch:
        dependencies = {str(task): list(dict.fromkeys(str(job) for job in parents if job))
                        for task, parents in dependencies_by_task.items()}
        array_id = submit_job(script_path, extra_args=("--hold", *extra_args), chdir=chdir,
                              held_dependencies=dependencies)
        dispatch.finish_held_array(array_id)
        return array_id
    array_id = submit_job(script_path, extra_args=("--hold", *extra_args), chdir=chdir)
    try:
        for task, dependencies in dependencies_by_task.items():
            parents = list(dict.fromkeys(str(job) for job in dependencies if job))
            dependency = "afterok:" + ":".join(parents) if parents else ""
            subprocess.run([
                "scontrol", "update", f"JobId={array_id}_{task}",
                f"Dependency={dependency}"], check=True)
        subprocess.run(["scontrol", "release", array_id], check=True)
    except BaseException:
        # A half-configured array must not leave tasks held or runnable without
        # their real prerequisites. Only this newly submitted array is ours.
        try:
            subprocess.run(["scancel", array_id], check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            print(f"ERROR: could not cancel incomplete array {array_id}: {exc}")
        raise
    return array_id


def schedule_identity_atac_phase(lib_nums, args, phase, dependencies_by_library, generated):
    """Let Slurm fill free phase slots from libraries whose inputs are ready."""
    libraries = list(lib_nums)
    if not libraries:
        return {}
    script = orchestrator_jobs.generate_identity_atac_evidence_script(
        None, args, phase, None, array_libraries=libraries)
    stage = "ATAC_IDENTITY_SCORE" if phase == "fit" else "ATAC_IDENTITY_" + phase.upper()
    generated.append((stage, "selected_libraries", script))
    if not args.submit:
        return {lib: None for lib in libraries}
    array_id = submit_job_array(
        script, {lib: dependencies_by_library.get(lib, []) for lib in libraries})
    jobs = {lib: f"{array_id}_{lib}" for lib in libraries}
    print(f"  {stage}: " + ", ".join(f"lib{lib} job {job}" for lib, job in jobs.items()))
    return jobs


# =============================================================================
# GEX_AMBIENT: gene-expression ambient profile and concentration diagnostics
# =============================================================================

def gex_add_internal_worker_argument(parser):
    parser.add_argument(
        "--_gex-ambient-summary-worker", metavar="SPEC_JSON", default=_run_default('_gex_ambient_summary_worker'),
        help=argparse.SUPPRESS)
    parser.add_argument(
        "--_gex-auto-cluster-worker", metavar="SPEC_JSON", default=_run_default('_gex_auto_cluster_worker'),
        help=argparse.SUPPRESS)
    parser.add_argument(
        "--_gex-cluster-intersection-worker", metavar="SPEC_JSON", default=_run_default('_gex_cluster_intersection_worker'),
        help=argparse.SUPPRESS)


def gex_maybe_run_internal_worker(args):
    intersection_spec = getattr(
        args, "_gex_cluster_intersection_worker", None)
    if intersection_spec:
        gex_run_cluster_intersection_worker(intersection_spec)
        return True
    cluster_spec = getattr(args, "_gex_auto_cluster_worker", None)
    if cluster_spec:
        gex_run_auto_cluster_worker(cluster_spec)
        return True
    spec_path = getattr(args, "_gex_ambient_summary_worker", None)
    if not spec_path:
        return False
    gex_run_summary_worker(spec_path)
    return True


def _gex_extract_library_number(value):
    """Compatibility entry; implementation: orchestrator_workers._gex_extract_library_number."""
    return orchestrator_workers._gex_extract_library_number(value)


def _gex_canonical_barcode(value):
    """Compatibility entry; implementation: orchestrator_workers._gex_canonical_barcode."""
    return orchestrator_workers._gex_canonical_barcode(value)


def gex_run_auto_cluster_worker(spec_path):
    """Compatibility entry; implementation: orchestrator_workers.gex_run_auto_cluster_worker."""
    return orchestrator_workers.gex_run_auto_cluster_worker(spec_path)


def generate_gex_auto_cluster_script(lib_num, args, force=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_gex_auto_cluster_script."""
    return orchestrator_jobs.generate_gex_auto_cluster_script(lib_num, args, force)


def gex_run_cluster_intersection_worker(spec_path):
    """Compatibility entry; implementation: orchestrator_workers.gex_run_cluster_intersection_worker."""
    return orchestrator_workers.gex_run_cluster_intersection_worker(spec_path)


def _gex_atomic_tsv(path, fieldnames, rows):
    """Compatibility entry; implementation: orchestrator_workers._gex_atomic_tsv."""
    return orchestrator_workers._gex_atomic_tsv(path, fieldnames, rows)


def _gex_rank(values):
    """Compatibility entry; implementation: orchestrator_workers._gex_rank."""
    return orchestrator_workers._gex_rank(values)


def _gex_correlation(x, y):
    """Compatibility entry; implementation: orchestrator_workers._gex_correlation."""
    return orchestrator_workers._gex_correlation(x, y)


def gex_run_summary_worker(spec_path):
    """Compatibility entry; implementation: orchestrator_workers.gex_run_summary_worker."""
    return orchestrator_workers.gex_run_summary_worker(spec_path)


def generate_gex_ambient_script(lib_num, cond, assignment_source, args, dep_job_ids=None, force=False):
    """Compatibility entry; implementation: orchestrator_jobs.generate_gex_ambient_script."""
    return orchestrator_jobs.generate_gex_ambient_script(lib_num, cond, assignment_source, args, dep_job_ids, force)


def generate_gex_ambient_summary_script(args, runs, dep_job_ids=None):
    """Compatibility entry; implementation: orchestrator_jobs.generate_gex_ambient_summary_script."""
    return orchestrator_jobs.generate_gex_ambient_summary_script(args, runs, dep_job_ids)


# =============================================================================
# AMBIENT_PLOTS: descriptive plots and deployed CellBouncer contam.R
# =============================================================================

def ambient_add_internal_worker_argument(parser):
    """Add hidden worker entry points to the orchestrator parser."""
    parser.add_argument(
        "--_ambient-plots-worker",
        metavar="SPEC_JSON",
        default=_run_default('_ambient_plots_worker'),
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "--_cleanup-results-worker",
        metavar="SPEC_JSON",
        default=_run_default('_cleanup_results_worker'),
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "--_publish-figure-shortcut",
        nargs="+",
        metavar="ARG",
        default=_run_default('_publish_figure_shortcut'),
        help=argparse.SUPPRESS,
    )


def ambient_maybe_run_internal_worker(args):
    """Run the hidden worker and return True when normal main must stop."""
    publish_request = getattr(args, "_publish_figure_shortcut", None)
    if publish_request:
        if len(publish_request) not in (2, 3):
            raise ValueError(
                "--_publish-figure-shortcut requires ANALYSIS TARGET "
                "[ACTIVE_AGGREGATE_ROOT]")
        publish_figure_shortcut(*publish_request)
        return True
    cleanup_spec = getattr(args, "_cleanup_results_worker", None)
    if cleanup_spec:
        cleanup_results_worker(cleanup_spec)
        return True
    spec_path = getattr(args, "_ambient_plots_worker", None)
    if not spec_path:
        return False
    with open(spec_path, "r", encoding="utf-8") as handle:
        worker_kind = str(json.load(handle).get("worker_kind", "ambient_plots"))
    if worker_kind == "ambient_validation":
        ambient_validation_worker(spec_path)
    else:
        ambient_run_python_plot_worker(spec_path)
    return True


def _ambient_unique(items):
    return list(dict.fromkeys(items))


def _ambient_condition_slug(condition):
    slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(condition)).strip("._")
    if not slug:
        raise ValueError(f"condition has no safe filename characters: {condition!r}")
    return slug


def _ambient_shell(value):
    return shlex.quote(str(value))


def _ambient_dependency_line(job_ids):
    ids = [str(x).strip() for x in (job_ids or []) if str(x).strip()]
    return f"#SBATCH --dependency=afterok:{':'.join(ids)}" if ids else ""


def _ambient_write_text(path, text, executable=False):
    """Write an orchestrator-generated file and return its absolute path."""
    path = os.path.abspath(path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.tmp.{os.getpid()}"
    with open(tmp, "w", encoding="utf-8") as handle:
        handle.write(text)
    os.replace(tmp, path)
    if executable:
        os.chmod(
            path,
            stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP
            | stat.S_IROTH | stat.S_IXOTH,
        )
    return path


def _ambient_write_json(path, payload):
    text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    return _ambient_write_text(path, text)


def ambient_condition_prefix_candidates(
    mapping_root,
    library,
    condition,
    assignment_source="demux",
    library_prefix=LIB_PREFIX,
    demux_subdir=DEMUX_SUBDIR,
    contamination_subdir=AMBIENT_CONTAMINATION_SUBDIR,
    identity_ambient_candidate_set=None,
):
    """Return canonical then compatibility condition-result prefixes."""
    library = int(library)
    lib_name = f"lib{library}"
    base = os.path.join(
        os.path.abspath(mapping_root),
        f"{library_prefix}{library}",
        demux_subdir,
        contamination_subdir,
        str(condition),
    )
    if assignment_source == "reconciled":
        base = os.path.join(base, "reconciled")
    elif assignment_source in IDENTITY_AMBIENT_ARMS:
        base = os.path.join(
            base, IDENTITY_AMBIENT_DIRNAME,
            _identity_ambient_candidate_set(identity_ambient_candidate_set),
            assignment_source)
    elif assignment_source != "demux":
        raise ValueError(
            f"unknown contamination assignment source: {assignment_source}")
    return [
        os.path.join(base, f"{lib_name}_demuxed"),
        os.path.join(base, lib_name, f"{lib_name}_demuxed"),
    ]


def ambient_generate_plot_job_bundle(*, orchestrator_path, mapping_root, aggregate_root, plot_root=None, numerical_plot_root=None, libraries, r_libraries=None, conditions=None, assignment_sources=('demux',), script_dir, log_dir, upstream_job_ids=None, partition='compute', library_prefix=LIB_PREFIX, demux_subdir=DEMUX_SUBDIR, contamination_subdir=AMBIENT_CONTAMINATION_SUBDIR, deployed_contam_r=AMBIENT_DEPLOYED_CONTAM_R, r_array_parallelism=None, plot_formats=('pdf', 'png'), reference_condition=None, identity_ambient_candidate_set=None, identity_evidence=False, render_reports=True, describe=False):
    """Compatibility entry; implementation: orchestrator_jobs.ambient_generate_plot_job_bundle."""
    return orchestrator_jobs.ambient_generate_plot_job_bundle(orchestrator_path=orchestrator_path, mapping_root=mapping_root, aggregate_root=aggregate_root, plot_root=plot_root, numerical_plot_root=numerical_plot_root, libraries=libraries, r_libraries=r_libraries, conditions=conditions, assignment_sources=assignment_sources, script_dir=script_dir, log_dir=log_dir, upstream_job_ids=upstream_job_ids, partition=partition, library_prefix=library_prefix, demux_subdir=demux_subdir, contamination_subdir=contamination_subdir, deployed_contam_r=deployed_contam_r, r_array_parallelism=r_array_parallelism, plot_formats=plot_formats, reference_condition=reference_condition, identity_ambient_candidate_set=identity_ambient_candidate_set, identity_evidence=identity_evidence, render_reports=render_reports, describe=describe)


def _ambient_atomic_tsv(path, fieldnames, rows):
    """Compatibility entry; implementation: ambient_figures._ambient_atomic_tsv."""
    return _ambient_figures()._ambient_atomic_tsv(path, fieldnames, rows)


def _ambient_load_profile_details(path):
    """Compatibility entry; implementation: ambient_figures._ambient_load_profile_details."""
    return _ambient_figures()._ambient_load_profile_details(path)


def _ambient_load_two_column_profile(path):
    """Compatibility entry; implementation: ambient_figures._ambient_load_two_column_profile."""
    return _ambient_figures()._ambient_load_two_column_profile(path)


def _ambient_species_code(identity):
    """Compatibility entry; implementation: ambient_figures._ambient_species_code."""
    return _ambient_figures()._ambient_species_code(identity)


def _ambient_profile_to_species(profile):
    """Compatibility entry; implementation: ambient_figures._ambient_profile_to_species."""
    return _ambient_figures()._ambient_profile_to_species(profile)


def _ambient_load_assignments(prefix, demux_fallback=None):
    """Compatibility entry; implementation: ambient_figures._ambient_load_assignments."""
    return _ambient_figures()._ambient_load_assignments(prefix, demux_fallback)


def _ambient_load_assignment_file(path):
    """Compatibility entry; implementation: ambient_figures._ambient_load_assignment_file."""
    return _ambient_figures()._ambient_load_assignment_file(path)


def _ambient_load_assignment_scores(path):
    """Compatibility entry; implementation: ambient_figures._ambient_load_assignment_scores."""
    return _ambient_figures()._ambient_load_assignment_scores(path)


def _ambient_assignment_profile(assignments, equal_identities=False):
    """Compatibility entry; implementation: ambient_figures._ambient_assignment_profile."""
    return _ambient_figures()._ambient_assignment_profile(assignments, equal_identities)


def _ambient_profile_l1(left, right):
    """Compatibility entry; implementation: ambient_figures._ambient_profile_l1."""
    return _ambient_figures()._ambient_profile_l1(left, right)


def _ambient_expand_species_profile(species_profile, model_b):
    """Compatibility entry; implementation: ambient_figures._ambient_expand_species_profile."""
    return _ambient_figures()._ambient_expand_species_profile(species_profile, model_b)


def _ambient_resolve_prefix(spec, library, condition, assignment_source='demux'):
    """Compatibility entry; implementation: ambient_figures._ambient_resolve_prefix."""
    return _ambient_figures()._ambient_resolve_prefix(spec, library, condition, assignment_source)


def _ambient_read_gate_summary(prefix):
    """Compatibility entry; implementation: ambient_figures._ambient_read_gate_summary."""
    return _ambient_figures()._ambient_read_gate_summary(prefix)


def ambient_run_python_plot_worker(spec_path):
    """Compatibility entry; implementation: ambient_figures.ambient_run_python_plot_worker."""
    return _ambient_figures().ambient_run_python_plot_worker(spec_path)


# =============================================================================
# Diagnostics
# =============================================================================

def diagnose(libs, cond_list, condition_selection_label, het_enabled=False):
    """Print per-library status report for all requested conditions.

    Shows which upstream files exist and which conditions are ready/done/blocked.
    """
    print("=" * 72)
    print("PIPELINE DIAGNOSTICS")
    print(f"  Libraries: {len(libs)}")
    print(f"  Conditions: {len(cond_list)} ({condition_selection_label})")
    print(f"  Date: {datetime.now().strftime('%Y-%m-%d %H:%M')}")
    print("=" * 72)
    print()

    # CONDF stage: check condf files
    print("--- Stage 1 CONDF: .condf files ---")
    for key, path in CONDF_PATHS.items():
        if key == "interindiv_het_10M" and not het_enabled:
            print(f"  ↪ {key}: disabled (default; use --with-het-vcf)")
            continue
        status = "✅" if check_file_exists(path) else "❌"
        print(f"  {status} {key}: {path}")
    print()

    # Binary availability
    print("--- Binaries ---")
    for bname in ["demux_parallel", "tet_ambient_profile", "tet_contam_estimate"]:
        bpath = os.path.join(TET_MITO_BIN if bname == "mt_fusion_ratio" else SOFTWARE_BIN, bname)
        status = "✅" if os.path.isfile(bpath) else "❌"
        print(f"  {status} {bname}: {bpath}")
    print()

    # Per-library status
    print("--- Per-library status ---")
    total_ready = 0
    total_done = 0
    total_blocked = 0

    for lib_num in libs:
        prefix = get_demux_prefix(lib_num)
        # Diagnosis is intentionally read-only: it reports the canonical file
        # if present but never regenerates expected-line metadata.
        el = get_expected_lines(lib_num, create=False)
        fb = get_filtered_barcodes(lib_num)

        # Check basic demux outputs
        has_counts = check_file_exists(prefix + ".counts")
        has_assignments = check_file_exists(prefix + ".assignments")
        has_samples = check_file_exists(prefix + ".samples")
        has_condf = check_file_exists(prefix + ".condf")
        has_el = el is not None
        has_fb = check_file_exists(fb)
        has_sp_counts = check_file_exists(prefix + ".species_counts")
        candidate_path = get_individual_ambient_candidates(lib_num, create=False)
        has_candidates = bool(candidate_path and check_file_exists(candidate_path))
        has_ed_ind = check_file_exists(get_empty_drops_indiv(lib_num))
        has_ed_sp = check_file_exists(get_empty_drops_species(lib_num))

        demux_ok = has_counts and has_assignments and has_samples and has_condf

        # Per-condition status
        n_done = 0
        n_ready = 0
        n_blocked = 0
        blocked_reasons = {}

        for cond in cond_list:
            abbrev = cond["abbrev"]

            # Check if output already exists
            if check_output_exists(lib_num, abbrev):
                n_done += 1
                continue

            # Check prerequisites
            ready, missing = check_upstream_ready(
                lib_num, cond, create_derived=False)
            if ready:
                n_ready += 1
            else:
                n_blocked += 1
                for m in missing:
                    # Categorize the blocker
                    if "empty_drops" in m:
                        blocked_reasons.setdefault("empty drops", set()).add(abbrev)
                    elif "ambient candidates" in m:
                        blocked_reasons.setdefault("ambient candidates", set()).add(abbrev)
                    elif "species_counts" in m or "species_condf" in m:
                        blocked_reasons.setdefault("species data", set()).add(abbrev)
                    elif "expected_lines" in m:
                        blocked_reasons.setdefault("expected_lines", set()).add(abbrev)
                    elif "panel_metadata" in m:
                        blocked_reasons.setdefault("panel_metadata", set()).add(abbrev)
                    else:
                        blocked_reasons.setdefault("demux outputs", set()).add(abbrev)

        total_ready += n_ready
        total_done += n_done
        total_blocked += n_blocked

        # Format upstream file status
        files_status = []
        files_status.append("D" if demux_ok else "d")
        files_status.append("E" if has_el else "e")
        files_status.append("F" if has_fb else "f")
        files_status.append("S" if has_sp_counts else "s")
        files_status.append("C" if has_candidates else "c")
        files_status.append("I" if has_ed_ind else "i")
        files_status.append("P" if has_ed_sp else "p")
        file_str = "".join(files_status)

        # Summary line
        parts = []
        if n_done > 0:
            parts.append(f"{n_done} done")
        if n_ready > 0:
            parts.append(f"{n_ready} ready")
        if n_blocked > 0:
            parts.append(f"{n_blocked} blocked")
        status_str = ", ".join(parts) if parts else "0 ready"

        print(f"  Lib {lib_num:>2} [{file_str}]: {status_str}")

        # Show blockers for small runs
        if blocked_reasons and len(libs) <= 10:
            for reason, conds in sorted(blocked_reasons.items()):
                print(f"         blocked by {reason}: {', '.join(sorted(conds))}")

    print()
    print(f"  File status key: D=demux E=expected_lines F=filtered_barcodes "
          f"S=species_counts C=ambient_candidates I=ed_indiv P=ed_species")
    print(f"  (lowercase = missing)")
    print()
    print(f"  Total: {total_done} done, {total_ready} ready, "
          f"{total_blocked} blocked")
    print(f"  across {len(libs)} libraries x {len(cond_list)} conditions "
          f"= {len(libs) * len(cond_list)} total cells")
    print("=" * 72)


# =============================================================================
# Orchestration
# =============================================================================

def parse_library_range(spec):
    """Parse a library specification like '1-40' or '1 2 8 19' into a list."""
    libs = []
    for item in spec:
        if "-" in item:
            parts = item.split("-", 1)
            start = int(parts[0])
            end = int(parts[1])
            libs.extend(range(start, end + 1))
        else:
            libs.append(int(item))
    return sorted(set(libs))


def parse_demux_thread_overrides(spec):
    """Parse repeated LIB:THREADS values into an explicit per-library map."""
    overrides = {}
    for raw in spec or []:
        match = re.fullmatch(r"([0-9]+):([0-9]+)", raw.strip())
        if not match:
            raise ValueError(
                f"invalid DEMUX thread override {raw!r}; expected LIB:THREADS")
        library = int(match.group(1))
        threads = int(match.group(2))
        if library not in LIB_INFO:
            raise ValueError(f"unknown library in DEMUX thread override: {library}")
        if threads < 2:
            raise ValueError(
                f"DEMUX thread override for lib{library} must be at least 2")
        overrides[library] = threads
    return overrides


def _candidate_axis_preflight(lib_nums, args):
    failures = []
    targeted_event = bool(args.identity_candidate_axis_event_id)
    targeted_proposal = bool(args.identity_candidate_axis_proposal)
    if targeted_event != targeted_proposal:
        failures.append(
            "--identity-candidate-axis-event-id and proposal must be supplied together")
    if targeted_event and len(lib_nums) != 1:
        failures.append(
            "targeted candidate-axis mode requires exactly one requested library")
    raw_root = args.identity_candidate_axis_output_root or ""
    if not raw_root or not os.path.isabs(raw_root):
        failures.append(
            "--identity-candidate-axis-output-root must be an explicit absolute path")
    if raw_root and os.path.isabs(raw_root):
        paths = _candidate_axis_paths(args)
        parent = Path(paths["root"]).parent
        while not parent.exists() and parent != parent.parent:
            parent = parent.parent
        if not parent.is_dir() or not os.access(parent, os.W_OK | os.X_OK):
            failures.append(
                f"candidate-axis output parent is not writable/searchable: {parent}")

    required = {
        "validation summary": os.path.join(
            get_identity_subdir(args, "validation"), "validation_summary.tsv"),
        "metadata expected genotypes": os.path.join(
            get_identity_subdir(args, "metadata"), "library_expected_genotypes.tsv"),
        "metadata biological lines": os.path.join(
            get_identity_subdir(args, "metadata"), "global_biological_lines.tsv"),
        "metadata donors": os.path.join(
            get_identity_subdir(args, "metadata"), "global_donors.tsv"),
        "pair builder": _identity_helper("identity_reconciliation.py"),
        "candidate-axis aggregate helper": _identity_helper(
            "identity_candidate_axis_aggregate.py"),
    }
    for label, path in required.items():
        if not check_file_exists(path):
            failures.append(f"candidate-axis {label} missing: {path}")

    event_presence = {}
    for lib_num in lib_nums:
        library = f"lib{lib_num}"
        prefix = get_demux_prefix(lib_num)
        library_required = {
            "decision table": os.path.join(
                get_identity_subdir(args, "decisions"),
                f"{library}.reconciled_cells.tsv.gz"),
            "nuclear samples": prefix + ".samples",
            "nuclear pileup sites": prefix + ".pileup_sites.tsv.gz",
            "nuclear pileup observations": prefix + ".pileup_obs.tsv.gz",
        }
        for label, path in library_required.items():
            if not check_file_exists(path):
                failures.append(f"candidate-axis {library} {label} missing: {path}")
        decision_path = library_required["decision table"]
        if check_file_exists(decision_path):
            try:
                event_presence[lib_num] = _candidate_axis_has_finalized_event(
                    lib_num, args
                )
            except Exception as exc:
                failures.append(
                    f"candidate-axis {library} finalized-event scan failed: {exc}")
                event_presence[lib_num] = False
    validation = required["validation summary"]
    if check_file_exists(validation):
        valid, detail = identity_validation_summary_passes(validation)
        if not valid:
            failures.append(
                "candidate-axis requires an all-PASS reconciliation validation "
                f"summary: {validation} ({detail})")

    scorer = os.path.join(SOFTWARE_BIN, "tetra_score_calls")
    if not os.path.isfile(scorer) or not os.access(scorer, os.X_OK):
        failures.append(f"candidate-axis scorer missing/not executable: {scorer}")

    for lib_num in lib_nums:
        if lib_num not in event_presence:
            continue
        try:
            _candidate_axis_frozen_parameters(
                args, lib_num, event_presence[lib_num]
            )
        except Exception as exc:
            failures.append(
                f"candidate-axis lib{lib_num} frozen scoring parameters invalid: {exc}")
    # The compute wrapper creates and validates its own temporary child below
    # the requested evidence root; login-node /dev/shm is unrelated.
    return len(failures) == 0, failures


def preflight_validate(lib_nums, cond_list, stages, args=None):
    """Check that all files needed by the requested stages exist on disk
    right now. Collects all failures before reporting.

    Note: shared memory segments (VCF daemon) are NOT checked here because
    they are node-local to pika/char and invisible from the head node.
    The sbatch scripts validate them at runtime on the compute node.

    Returns (ok, failures) where failures is a list of strings.
    """
    # Completed-generation continuations have no dependency on upstream VCF preparation,
    # whole-cohort expected-line generation, or an optional figure installation.
    final_stages={"IDENTITY_FINAL_EVIDENCE","IDENTITY_FINAL_EVIDENCE_ONLY","IDENTITY_FINALIZE_ONLY"}
    selected=set(stages)
    if args is not None and len(selected & final_stages)==1 and selected <= (final_stages | {"DROPLET_EVIDENCE"}):
        try:
            if "IDENTITY_FINALIZE_ONLY" in selected:
                require_final_checkpoint(lib_nums,args)
            else:
                from identity_release_receipts import require_validated_decisions
                require_validated_decisions(args.identity_reconciliation_root, lib_nums, args.identity_evidence_mode,
                                            require_mt=args.identity_require_mt)
            if args.identity_evidence_mode=="rna-atac":
                for lib in lib_nums:
                    require_current_atac_stage(lib,args,"finalized" if "IDENTITY_FINALIZE_ONLY" in selected else "decisions")
        except (OSError,ValueError,KeyError,RuntimeError) as exc:
            return False,[str(exc)]
        return True,[]
    if set(stages) == {IDENTITY_READINESS_STAGE}:
        return True, []
    if set(stages) == {IDENTITY_FILL_MISSING_STAGE}:
        rows=identity_reconciliation_readiness(lib_nums,args,write_report=False)
        blocked=[f"{row['library']}: {row['missing_items']}" for row in rows if not int(row["upstream_ready"])]
        incomplete=[int(row["library"].removeprefix("lib")) for row in rows if row["overall_status"]!="READY"]
        if blocked or not incomplete:
            return not blocked,blocked
        return preflight_validate(incomplete,cond_list,{"IDENTITY_RECONCILIATION"},args=args)
    if set(stages) == {CANDIDATE_AXIS_STAGE}:
        return _candidate_axis_preflight(lib_nums, args)
    failures = []
    reuse_scored_inputs = "IDENTITY_RECONCILE_ONLY" in stages and "IDENTITY_RECONCILIATION" not in stages

    mt_manifest_libraries = None
    if (args is not None and
            ({"MT_FUSION", "MT_POPULATION"} & set(stages)) and
            args.mt_site_manifest and check_file_exists(args.mt_site_manifest)):
        try:
            mt_manifest_libraries = get_mt_manifest_library_numbers(args.mt_site_manifest)
        except Exception as e:
            failures.append(f"MT_FUSION site manifest could not be read: {e}")

    # 1. Binaries
    required_bins = []
    if "CONDF" in stages or "DEMUX" in stages:
        required_bins.append("demux_parallel")
        if args is not None and args.manage_vcf_daemons:
            required_bins.append("vcf_loader_daemon")
    if "EMPTY_DROPS" in stages:
        required_bins.append("tet_ambient_profile")
    if "CONTAM" in stages or "GEX_AMBIENT" in stages:
        required_bins.append("tet_contam_estimate")
    if {"AMBIENT_VALIDATE", "AMBIENT_SWAP_TEST"} & set(stages):
        required_bins.extend(["tet_ambient_profile", "tet_contam_estimate"])
    if "CONTAM" in stages and any(c["mode"] == LEGACY2C_MODE for c in cond_list):
        required_bins.append("legacy2c_contam_estimate")
    if "POSTHOC" in stages:
        required_bins.append("tetra_score_calls")
    if "TETRA_REFINE" in stages:
        required_bins.append("tetra_refine")
    if "MT_FUSION" in stages:
        required_bins.append("mt_fusion_ratio")
    if {"IDENTITY_RECONCILIATION", "IDENTITY_FINAL_EVIDENCE", IDENTITY_FILL_MISSING_STAGE} & set(stages):
        required_bins.extend(["tetra_score_calls", "tet_ambient_profile", "tet_contam_estimate"])
        if not reuse_scored_inputs:
            required_bins.append("nuclear_panel_distinguishability")
        if args.identity_require_mt and ("IDENTITY_RECONCILE_ONLY" not in stages or
                                         getattr(args, "_identity_mt_repairs", ())):
            required_bins.append("mt_identity_score")
        if args.identity_evidence_mode == "rna-atac":
            required_bins.extend(["demux_parallel", "atac_ambient_model"])
            if not reuse_scored_inputs:
                required_bins.append("atac_fragment_evidence")
    if "IDENTITY_SCORE" in stages:
        required_bins.append("tetra_score_calls")
    for bname in required_bins:
        bpath = os.path.join(TET_MITO_BIN if bname == "mt_fusion_ratio" else SOFTWARE_BIN, bname)
        if not os.path.isfile(bpath):
            failures.append(f"Binary missing: {bpath}")
        elif not os.access(bpath, os.X_OK):
            failures.append(f"Binary not executable: {bpath}")

    four_arm_selected = (
        args is not None and
        args.contam_assignment_source == IDENTITY_AMBIENT_SELECTOR and
        bool({"CONTAM", "AMBIENT_VALIDATE"} & set(stages))
    )
    if four_arm_selected:
        unsupported = [
            condition["abbrev"] for condition in cond_list
            if condition["mode"] not in (1, 3, "1+SR")
        ]
        if unsupported:
            failures.append(
                "reconciliation-four-arm supports individual-native "
                "tet_contam_estimate conditions only; unsupported: "
                + ", ".join(unsupported))

    if (args is not None and args.manage_vcf_daemons and
            ({"CONDF", "DEMUX"} & set(stages))):
        required_daemon_sources = {
            key: path for key, path in VCF_SOURCE_PATHS.items()
            if key != "interindiv_het_10M" or args.het_enabled
        }
        for key, path in required_daemon_sources.items():
            if not check_file_exists(path):
                failures.append(f"Managed VCF daemon source missing ({key}): {path}")
        if not get_vcf_daemon_nodes():
            failures.append(
                "Managed VCF lifecycle requires non-empty --daemon-nodes")
        if resolve_vcf_daemon_reference_bam(lib_nums) is None:
            failures.append(
                "Managed VCF lifecycle could not find a selected library BAM "
                "for chromosome/TID mapping")

    # 1b. Sidecar Python scripts used by POSTHOC/HYBRID.
    if "POSTHOC" in stages:
        for helper in required_posthoc_scripts():
            if not os.path.isfile(helper):
                failures.append(f"POSTHOC helper script missing: {helper}")
    if "POSTHOC_SUMMARY" in stages:
        for helper_name in ("swap_audit_summarize.py", "swap_audit_aggregate.py"):
            helper = resolve_process_script(helper_name)
            if not os.path.isfile(helper):
                failures.append(f"POSTHOC_SUMMARY helper script missing: {helper}")
    if "UNEXPECTED_COMPONENT_NN" in stages:
        helper = resolve_process_script("analyze_unexpected_component_nn.py")
        if not os.path.isfile(helper):
            failures.append(f"UNEXPECTED_COMPONENT_NN helper script missing: {helper}")
    if "HYBRID" in stages:
        for helper in required_hybrid_scripts():
            if not os.path.isfile(helper):
                failures.append(f"HYBRID helper script missing: {helper}")
    final_evidence_stages = {"IDENTITY_RECONCILIATION", IDENTITY_FILL_MISSING_STAGE,
                             "IDENTITY_FINAL_EVIDENCE", "IDENTITY_FINAL_EVIDENCE_ONLY"}
    if final_evidence_stages.intersection(stages):
        numeric_worker = os.path.join(SOFTWARE_BIN, "four_arm_evidence.py")
        if not os.path.isfile(numeric_worker):
            failures.append(f"Four-arm numerical evidence worker missing: {numeric_worker}")
    if "AMBIENT_SWAP_TEST" in stages:
        if not os.path.isfile(IDENTITY_RECONCILIATION_FIGURES):
            failures.append(
                "AMBIENT_SWAP_TEST figure generator missing: "
                + IDENTITY_RECONCILIATION_FIGURES)
    if ({"IDENTITY_RECONCILIATION", "IDENTITY_FINAL_EVIDENCE",
         "IDENTITY_RECONCILE_ONLY",
         "IDENTITY_SCORE", "IDENTITY_SCORE_AGGREGATE_ONLY"} & set(stages)):
        for helper_name in (
                "identity_reconciliation.py", "identity_reconciliation_common.py",
                "final_identity_assessment.py",
                "validate_identity_reconciliation.py") + (
                ("atac_ambient.py", "atac_refresh.py", "atac_posthoc.py", "swap_audit_prepare.py")
                if args.identity_evidence_mode == "rna-atac" else ()):
            helper = resolve_process_script(helper_name)
            if not os.path.isfile(helper):
                failures.append(
                    f"Identity reconciliation helper script missing: {helper}")
    if {"IDENTITY_FINAL_EVIDENCE_ONLY",
            "IDENTITY_FINALIZE_ONLY"} & set(stages):
        stage_label = (
            "IDENTITY_FINALIZE_ONLY"
            if "IDENTITY_FINALIZE_ONLY" in stages
            else "IDENTITY_FINAL_EVIDENCE_ONLY")
        for helper_name in (
                "identity_reconciliation.py",
                "identity_reconciliation_common.py",
                "validate_identity_reconciliation.py"):
            helper = resolve_process_script(helper_name)
            if not os.path.isfile(helper):
                failures.append(
                    f"{stage_label} helper missing: {helper}")
    if {"IDENTITY_RECONCILIATION", "IDENTITY_FINAL_EVIDENCE"} & set(stages):
        if not check_file_exists(IDENTITY_LIBRARY_CONVERSIONS_XLSX):
            failures.append(
                "IDENTITY_RECONCILIATION global/library metadata workbook missing: "
                + IDENTITY_LIBRARY_CONVERSIONS_XLSX)
        if not reuse_scored_inputs and not check_file_exists(VCF_SOURCE_PATHS["interindiv_20M"]):
            failures.append(
                "IDENTITY_RECONCILIATION NoMito nuclear panel missing: "
                + VCF_SOURCE_PATHS["interindiv_20M"])
        for helper_name in (
                "identity_candidate_axis_aggregate.py",
                "identity_reconciliation.py"):
            helper = resolve_process_script(helper_name)
            if not os.path.isfile(helper):
                failures.append(
                    f"IDENTITY_RECONCILIATION helper missing: {helper}")
        if args.identity_review_input and not check_file_exists(
                args.identity_review_input):
            failures.append(
                "IDENTITY_RECONCILIATION review input missing: "
                + args.identity_review_input)
    if {"IDENTITY_SCORE", "IDENTITY_SCORE_AGGREGATE_ONLY"} & set(stages):
        metadata_root = get_identity_subdir(args, "metadata")
        for path in (
                os.path.join(metadata_root, "library_expected_genotypes.tsv"),
                os.path.join(metadata_root, "global_biological_lines.tsv"),
                os.path.join(metadata_root, "global_donors.tsv")):
            if not check_file_exists(path):
                failures.append(
                    f"identity score existing metadata input missing: {path}")
        validation = os.path.join(
            get_identity_subdir(args, "validation"),
            "validation_summary.tsv")
        validation_ok, validation_detail = identity_validation_summary_passes(
            validation
        )
        if not validation_ok:
            failures.append(
                "identity scoring requires an all-PASS reconciliation "
                f"validation summary: {validation} ({validation_detail})")
    if "IDENTITY_RECONCILE_ONLY" in stages:
        metadata_root = get_identity_subdir(args, "metadata")
        for path in (
            os.path.join(metadata_root, "library_expected_genotypes.tsv"),
            os.path.join(metadata_root, "global_biological_lines.tsv"),
            os.path.join(metadata_root, "global_donors.tsv"),
            os.path.join(metadata_root, "nuclear_panel_distinguishability.tsv"),
        ):
            if not check_file_exists(path):
                failures.append(f"IDENTITY_RECONCILE_ONLY existing metadata/evidence input missing: {path}")
    if {"IDENTITY_FINAL_EVIDENCE", "IDENTITY_FINAL_EVIDENCE_ONLY",
            "IDENTITY_FINALIZE_ONLY"} & set(stages):
        stage_label = (
            "IDENTITY_FINALIZE_ONLY"
            if "IDENTITY_FINALIZE_ONLY" in stages else
            "IDENTITY_FINAL_EVIDENCE_ONLY"
            if "IDENTITY_FINAL_EVIDENCE_ONLY" in stages
            else "IDENTITY_FINAL_EVIDENCE")
        # A combined recovery regenerates these products and validates them
        # before its final-evidence job can run. Old failed/missing products
        # must not prevent submission of their own repair.
        if not {"IDENTITY_RECONCILE_ONLY", "IDENTITY_RECONCILIATION"} & set(stages):
            from occupancy_cassette_support import require_origin_decision_manifest
            try:
                require_origin_decision_manifest(get_identity_reconciliation_manifest_path(args))
                from identity_release_receipts import require_validated_decisions
                require_validated_decisions(args.identity_reconciliation_root, lib_nums, args.identity_evidence_mode, require_mt=getattr(args,"identity_require_mt",False))
            except ValueError as exc:
                failures.append(f"{stage_label}: {exc}")
            validation = os.path.join(
                get_identity_subdir(args, "validation"),
                "validation_summary.tsv")
            validation_ok, validation_detail = identity_validation_summary_passes(
                validation)
            if not validation_ok:
                failures.append(
                    f"{stage_label} requires an all-PASS reconciliation "
                    f"validation summary: {validation} ({validation_detail})")
            for path in (
                    get_identity_event_path(args),
                    get_identity_reconciliation_manifest_path(args),
                    os.path.join(
                        get_identity_subdir(args, "decisions"),
                        "all_libraries.reconciled_cells.tsv.gz")):
                if not check_file_exists(path):
                    failures.append(
                        f"{stage_label} input missing: {path}")
        if (args.identity_review_input and
                not check_file_exists(args.identity_review_input)):
            failures.append(
                f"{stage_label} review input missing: "
                + args.identity_review_input)
        if "IDENTITY_FINALIZE_ONLY" in stages:
            try:
                require_final_checkpoint(lib_nums,args)
            except (FileNotFoundError, OSError, ValueError) as exc:
                failures.append(
                    "IDENTITY_FINALIZE_ONLY evidence input invalid: "
                    + str(exc))

    if "MT_FUSION" in stages:
        for path, label in [
            (args.mt_vcf, "MT_FUSION mitochondrial VCF/BCF"),
            (args.mt_site_manifest, "MT_FUSION site manifest"),
        ]:
            if not path or not check_file_exists(path):
                failures.append(f"{label} missing: {path}")
        if args.mt_site_calibration and not check_file_exists(args.mt_site_calibration):
            failures.append(f"MT_FUSION site calibration missing: {args.mt_site_calibration}")
        if args.mt_rho_reference and not check_file_exists(args.mt_rho_reference):
            failures.append(f"MT_FUSION rho reference missing: {args.mt_rho_reference}")
        if args.mt_mask_bed and not check_file_exists(args.mt_mask_bed):
            failures.append(f"MT_FUSION mt mask BED missing: {args.mt_mask_bed}")
        if (
                args.mt_rho_mode in ("fixed", "low_information_fixed") and
                args.mt_pooled_rho is None and not args.mt_rho_reference):
            failures.append(
                "MT_FUSION fixed/low_information_fixed rho mode requires "
                "--mt-pooled-rho or --mt-rho-reference")
        ambient_choices = sum(bool(x) for x in (
            args.mt_ambient_profile_template, args.mt_empty_barcodes_template,
            args.mt_ambient_none))
        if ambient_choices > 1:
            failures.append(
                "MT_FUSION accepts only one ambient mode: --mt-ambient-profile-template, "
                "--mt-empty-barcodes-template, or --mt-ambient-none")
        if args.mt_assay_mode == "ATAC" and not args.mt_bam_template:
            failures.append("MT_FUSION ATAC mode requires --mt-bam-template so the RNA BAM is not used accidentally")
    if "MT_POPULATION" in stages:
        for helper in required_mt_population_scripts():
            if not os.path.isfile(helper):
                failures.append(f"MT_POPULATION helper script missing: {helper}")
        for lib_num in lib_nums:
            if (mt_manifest_libraries is not None and
                    lib_num not in mt_manifest_libraries):
                continue
            reconciled = _mt_single_cell_product(lib_num, "_cells.tsv.gz")
            reconciliation_generated_upstream = "IDENTITY_RECONCILIATION" in stages
            if (not reconciliation_generated_upstream and
                    not check_file_exists(reconciled)):
                failures.append(
                    f"lib{lib_num}: MT_POPULATION reconciled-cell input missing: {reconciled}")
            if "MT_FUSION" not in stages:
                if (args.mt_rna_ambient_condition and
                        not mt_outputs_complete(lib_num, args)):
                    failures.append(
                        f"lib{lib_num}: MT_POPULATION inputs are incomplete or "
                        "have stale RNA ambient provenance")
                else:
                    for path in (
                            get_mt_ratio_path(lib_num, args),
                            get_mt_profile_path(lib_num, args)):
                        if not check_file_exists(path):
                            failures.append(
                                f"lib{lib_num}: MT_POPULATION input missing: {path}")
    if "CONTAM" in stages and any(
        c.get("runner") == "geometry_gated" for c in cond_list
    ):
        for helper in required_geometry_gate_scripts():
            if not os.path.isfile(helper):
                failures.append(f"Geometry-gate helper script missing: {helper}")
    if "PLOIDY_NN" in stages:
        for helper in required_ploidy_nn_scripts():
            if not os.path.isfile(helper):
                failures.append(f"PLOIDY_NN helper script missing: {helper}")
        for path, label in [
            (args.ploidy_nn_h5ad, "PLOIDY_NN h5ad"),
            (args.ploidy_nn_weights, "PLOIDY_NN weights"),
        ]:
            if not path or not os.path.isfile(path):
                failures.append(f"{label} missing: {path}")
        if args.ploidy_nn_weights:
            scaler = args.ploidy_nn_weights[:-3] + "_scaler.npz" if args.ploidy_nn_weights.endswith(".pt") else args.ploidy_nn_weights + "_scaler.npz"
            if not os.path.isfile(scaler):
                failures.append(f"PLOIDY_NN scaler missing: {scaler}")
        if (all(os.path.isfile(getattr(args, option) or "") for option in ("ploidy_nn_weights", "ploidy_nn_h5ad"))
                and os.path.isfile(scaler)):
            try:
                from ploidy_nn_input import full_depth_outputs_current
                full_depth_outputs_current(args.ploidy_nn_h5ad, args.ploidy_nn_weights, args.ploidy_calls_root,
                                           lib_nums, qc_only=args.ploidy_nn_qc_only)
            except (OSError, ValueError) as exc:
                failures.append(f"PLOIDY_NN: {exc}")
    if "TETRA_REFINE" in stages:
        for helper in required_tetra_refine_scripts():
            if not os.path.isfile(helper):
                failures.append(f"TETRA_REFINE helper script missing: {helper}")

    if "GEX_AMBIENT" in stages:
        if args.gex_cluster_source == "manual" and not args.gex_clusters_template:
            failures.append(
                "manual GEX_AMBIENT clustering requires --gex-clusters-template")
        if (args.gex_cluster_source == "h5ad" and
                not check_file_exists(args.ploidy_nn_h5ad)):
            failures.append(
                "GEX_AMBIENT NN H5AD missing: "
                f"{args.ploidy_nn_h5ad}")
        if args.gex_marker_genes and not check_file_exists(args.gex_marker_genes):
            failures.append(
                f"GEX_AMBIENT marker-gene file missing: {args.gex_marker_genes}")
        if args.gex_min_cluster_cells < 2:
            failures.append("--gex-min-cluster-cells must be at least 2")

    # 2. Panel metadata is producer/orchestrator-side metadata.
    # DEMUX needs it to write native .species_* artifacts; EMPTY_DROPS and
    # native-species CONTAM need it to generate/consume species-native
    # expected_lines and run species-native profile estimation.
    needs_panel = False
    if ("DEMUX" in stages and not args.individual_only_demux) or "EMPTY_DROPS" in stages:
        needs_panel = True
    if "CONTAM" in stages:
        for cond in cond_list:
            if cond["mode"] in (2, 4, 5, "1+SR"):
                needs_panel = True
                break
    if ("POSTHOC" in stages or "POSTHOC_SUMMARY" in stages or
            "IDENTITY_RECONCILIATION" in stages or
            "IDENTITY_FINAL_EVIDENCE" in stages or
            "IDENTITY_RECONCILE_ONLY" in stages):
        needs_panel = True
    if needs_panel and not check_file_exists(PANEL_METADATA):
        failures.append(f"Panel metadata missing: {PANEL_METADATA}")

    needs_expected_lines = bool(
        {"DEMUX", "EMPTY_DROPS", "CONTAM", "TETRA_REFINE",
         "IDENTITY_RECONCILIATION", "IDENTITY_FINAL_EVIDENCE",
         "AMBIENT_SWAP_TEST"} & set(stages))
    if needs_expected_lines and not check_file_exists(LIBRARY_CONVERSIONS_XLSX):
        failures.append(
            f"Library conversions workbook missing: {LIBRARY_CONVERSIONS_XLSX}")

    ambient_swap_discovery = None
    if "AMBIENT_SWAP_TEST" in stages:
        try:
            ambient_swap_discovery = discover_ambient_swap_events(args)
        except Exception as exc:
            failures.append(f"AMBIENT_SWAP_TEST discovery failed: {exc}")

    # 3. Per-library files
    for lib_num in lib_nums:
        # BAM (needed by DEMUX)
        if "DEMUX" in stages:
            bam = get_bam_path(lib_num)
            if bam is None:
                failures.append(f"lib{lib_num}: BAM file missing in {get_lib_dir(lib_num)}")

        # Filtered barcodes (needed by DEMUX and EMPTY_DROPS)
        if "DEMUX" in stages or "EMPTY_DROPS" in stages:
            fb = get_filtered_barcodes(lib_num)
            if not check_file_exists(fb):
                failures.append(f"lib{lib_num}: Filtered barcodes missing: {fb}")

        # Expected lines are needed by DEMUX (-I), EMPTY_DROPS (--ids/-i),
        # and CONTAM (-X). Native species EMPTY_DROPS and CONTAM receive a
        # generated species-resolution expected-lines file.
        if ({"DEMUX", "EMPTY_DROPS", "CONTAM", "AMBIENT_SWAP_TEST",
             "IDENTITY_FINAL_EVIDENCE"}
                & set(stages)):
            try:
                el = get_expected_lines(lib_num)
            except Exception as e:
                el = None
                failures.append(
                    f"lib{lib_num}: Expected lines generation failed: {e}")
            if el is None:
                failures.append(f"lib{lib_num}: Expected lines file missing")
            needs_species_el = "EMPTY_DROPS" in stages or (
                "CONTAM" in stages and any(c["mode"] in (2, 4, 5) for c in cond_list)
            )
            if needs_species_el and el is not None:
                try:
                    get_species_expected_lines(lib_num)
                except Exception as e:
                    failures.append(f"lib{lib_num}: Species expected lines generation failed: {e}")
            needs_individual_candidates = (
                ("CONTAM" in stages or "AMBIENT_SWAP_TEST" in stages)
                and any(c["mode"] in (1, 3, "1+SR", LEGACY2C_MODE) for c in cond_list)
            )
            if needs_individual_candidates and el is not None:
                try:
                    candidate_path = get_individual_ambient_candidates(lib_num)
                    if not check_file_exists(candidate_path):
                        failures.append(
                            f"lib{lib_num}: Individual ambient candidates missing: {candidate_path}")
                except Exception as e:
                    failures.append(
                        f"lib{lib_num}: Individual ambient candidate generation failed: {e}")

        if four_arm_selected:
            try:
                comparison_context = prepare_identity_ambient_comparison(
                    lib_num, candidate_set=args.reconciliation_candidate_set)
                four_arm_analysis_requested = bool(
                    "CONTAM" in stages)
                if (four_arm_analysis_requested and
                        int(comparison_context.get("n_scrutinized", 0)) == 0):
                    failures.append(
                        f"lib{lib_num}: four-arm plan has no scrutinized cells")
                if (four_arm_analysis_requested and
                        int(comparison_context.get("n_background", 0)) == 0):
                    failures.append(
                        f"lib{lib_num}: four-arm plan has no background cells")
            except Exception as exc:
                failures.append(
                    f"lib{lib_num}: four-arm reconciliation plan failed: {exc}")

        if "AMBIENT_VALIDATE" in stages:
            try:
                validation_plan = prepare_ambient_validation_plan(
                    lib_num, args.reconciliation_candidate_set)
            except Exception as exc:
                failures.append(
                    f"lib{lib_num}: AMBIENT_VALIDATE plan failed: {exc}")
                validation_plan = None
            if validation_plan and validation_plan.get("applicable"):
                raw_prefix = os.path.join(
                    get_demux_dir(lib_num), f"lib{lib_num}_raw")
                for path in (
                        raw_prefix + ".counts", raw_prefix + ".condf",
                        get_demux_prefix(lib_num) + ".samples",
                        get_filtered_barcodes(lib_num)):
                    if not check_file_exists(path):
                        failures.append(
                            f"lib{lib_num}: AMBIENT_VALIDATE input missing: {path}")

        if ("AMBIENT_SWAP_TEST" in stages and
                ambient_swap_discovery is not None):
            try:
                swap_plan = prepare_ambient_swap_test_plan(
                    lib_num, args, discovery=ambient_swap_discovery)
            except Exception as exc:
                failures.append(
                    f"lib{lib_num}: AMBIENT_SWAP_TEST plan failed: {exc}")
                swap_plan = None
            if swap_plan and swap_plan.get("applicable"):
                for path in (
                        swap_plan["raw_prefix"] + ".counts",
                        swap_plan["raw_prefix"] + ".condf",
                        swap_plan["demux_prefix"] + ".samples",
                        get_filtered_barcodes(lib_num)):
                    if not check_file_exists(path):
                        failures.append(
                            f"lib{lib_num}: AMBIENT_SWAP_TEST input missing: {path}")

        if "CONTAM" in stages:
            for assignment_source in resolve_contam_assignment_sources(
                    args.contam_assignment_source):
                if assignment_source == "reconciled_replacement":
                    try:
                        applicable, _ = contam_source_applicable(
                            lib_num, assignment_source)
                    except Exception:
                        applicable = False
                    if not applicable:
                        continue
                assignments = get_contam_assignments_path(
                    lib_num, assignment_source)
                generated_upstream = (
                    assignment_source == "demux" and "DEMUX" in stages)
                if not generated_upstream and not check_file_exists(assignments):
                    failures.append(
                        f"lib{lib_num}: CONTAM {assignment_source} assignments missing: "
                        f"{assignments}")

        if "GEX_AMBIENT" in stages:
            for path, label in (
                    (get_filtered_barcodes(lib_num), "barcodes"),
                    (get_filtered_features(lib_num), "features"),
                    (get_filtered_matrix(lib_num), "matrix")):
                if not check_file_exists(path):
                    failures.append(
                        f"lib{lib_num}: GEX_AMBIENT filtered {label} missing: {path}")
            try:
                clusters = get_gex_cluster_path(lib_num, args)
            except Exception as exc:
                failures.append(
                    f"lib{lib_num}: GEX cluster configuration invalid: {exc}")
                clusters = None
            if (args.gex_cluster_source == "manual" and clusters and
                    not check_file_exists(clusters)):
                failures.append(
                    f"lib{lib_num}: GEX_AMBIENT cluster file missing: {clusters}")
            if "CONTAM" not in stages:
                for cond in cond_list:
                    if cond["mode"] != 1:
                        continue
                    for assignment_source in resolve_contam_assignment_sources(
                            args.contam_assignment_source):
                        try:
                            applicable, _ = contam_source_applicable(
                                lib_num, assignment_source)
                        except Exception:
                            applicable = False
                        if not applicable:
                            continue
                        source_prefix = get_contam_prefix(
                            lib_num, cond["abbrev"], assignment_source)
                        for suffix in (".contam_rate", ".contam_prof",
                                       ".assignments", ".samples"):
                            path = source_prefix + suffix
                            if not check_file_exists(path):
                                failures.append(
                                    f"lib{lib_num}: GEX_AMBIENT source missing: {path}")

        if "TETRA_REFINE" in stages:
            prefix = get_demux_prefix(lib_num)
            refine_needed = [prefix + ext for ext in [".assignments", ".diagnostics.gz", ".runner_ups.gz"]]
            if "DEMUX" not in stages:
                for f in refine_needed:
                    if not check_file_exists(f):
                        failures.append(f"lib{lib_num}: TETRA_REFINE input missing: {f}")
            if get_expected_lines(lib_num) is None:
                failures.append(f"lib{lib_num}: TETRA_REFINE expected lines missing")
            if args.require_refine_external_ploidy and "PLOIDY_NN" not in stages:
                pc = get_ploidy_calls_path(lib_num)
                if not check_file_exists(pc):
                    failures.append(f"lib{lib_num}: required external ploidy calls missing: {pc}")
            refine_contam_planned = (
                "CONTAM" in stages and args.refine_contam_condition in {
                    condition["abbrev"] for condition in cond_list})
            if args.require_refine_contam_rate and not refine_contam_planned:
                cr = get_contam_prefix(lib_num, args.refine_contam_condition) + ".contam_rate"
                if not check_file_exists(cr):
                    failures.append(f"lib{lib_num}: required refine contam_rate missing: {cr}")

        if "POSTHOC" in stages:
            if not check_file_exists(get_expected_pool_metadata()):
                failures.append(f"Expected pool metadata missing: {get_expected_pool_metadata()}")
            if get_allowed_identities() and not check_file_exists(get_allowed_identities()):
                failures.append(f"Allowed identities file missing: {get_allowed_identities()}")
            prefix = get_demux_prefix(lib_num)
            posthoc_needed = [prefix + ext for ext in [
                ".counts", ".condf", ".samples", ".assignments", ".diagnostics.gz", ".runner_ups.gz",
                ".species_counts", ".species_condf", ".species_samples"]]
            reuse_rna_summaries = (_needs_rna_pair_audits(stages, args) and not args.force
                                   and _posthoc_summaries_exist(lib_num))
            if "DEMUX" not in stages and not reuse_rna_summaries:
                for f in posthoc_needed:
                    if not check_file_exists(f):
                        failures.append(f"lib{lib_num}: POSTHOC input missing: {f}")

        if "POSTHOC_SUMMARY" in stages:
            if not check_file_exists(get_expected_pool_metadata()):
                failures.append(f"Expected pool metadata missing: {get_expected_pool_metadata()}")
            manifest = os.path.join(get_audit_lib_dir(lib_num), f"lib{lib_num}.capabilities.json")
            if not check_file_exists(manifest):
                failures.append(f"lib{lib_num}: POSTHOC_SUMMARY capabilities manifest missing: {manifest}")

        if "UNEXPECTED_COMPONENT_NN" in stages:
            report = get_swap_report_path(lib_num)
            if not check_file_exists(report):
                failures.append(f"lib{lib_num}: UNEXPECTED_COMPONENT_NN swap report missing: {report}")
            elif has_unexpected_component_signal(lib_num):
                uc_needed = [
                    os.path.join(get_audit_lib_dir(lib_num), f"lib{lib_num}.swap_scores.tsv"),
                    get_call_qc_path(lib_num),
                    get_ploidy_calls_path(lib_num),
                ]
                for f in uc_needed:
                    if not check_file_exists(f):
                        failures.append(f"lib{lib_num}: UNEXPECTED_COMPONENT_NN input missing: {f}")

        if "HYBRID" in stages and "CONTAM" not in stages and "POSTHOC" not in stages:
            hybrid_needed = [
                get_swap_report_path(lib_num), get_call_qc_path(lib_num), get_species_qc_path(lib_num),
                get_contam_prefix(lib_num, args.hybrid_individual_condition) + ".contam_rate",
                get_contam_prefix(lib_num, args.hybrid_species_condition) + ".contam_rate",
                get_contam_prefix(lib_num, args.hybrid_species_condition) + ".species_prof",
            ]
            if args.hybrid_fixed_species_condition:
                hybrid_needed.extend([
                    get_contam_prefix(lib_num, args.hybrid_fixed_species_condition) + ".contam_rate",
                    get_contam_prefix(lib_num, args.hybrid_fixed_species_condition) + ".species_prof",
                ])
            for f in hybrid_needed:
                if not check_file_exists(f):
                    failures.append(f"lib{lib_num}: HYBRID input missing: {f}")

        if ({"IDENTITY_RECONCILIATION", "IDENTITY_FINAL_EVIDENCE",
             "IDENTITY_SCORE"} & set(stages)):
            identity_stage_label = (
                "IDENTITY_RECONCILIATION"
                if "IDENTITY_RECONCILIATION" in stages else
                "IDENTITY_FINAL_EVIDENCE"
                if "IDENTITY_FINAL_EVIDENCE" in stages else
                "IDENTITY_SCORE")
            prefix = get_demux_prefix(lib_num)
            demux_core_generated_upstream = "DEMUX" in stages
            if not demux_core_generated_upstream:
                for ext in (".counts", ".samples", ".assignments"):
                    path = prefix + ext
                    if not check_file_exists(path):
                        failures.append(
                            f"lib{lib_num}: {identity_stage_label} core demux input missing: {path}")
            for ext in (".pileup_sites.tsv.gz", ".pileup_obs.tsv.gz"):
                path = prefix + ext
                produced_by_selected_demux = (
                    "DEMUX" in stages and
                    not args.individual_only_demux)
                if not produced_by_selected_demux and not check_file_exists(path):
                    failures.append(
                        f"lib{lib_num}: {identity_stage_label} nuclear pileup missing: "
                        f"{path} (generate with full DEMUX)")

        reuse_stages = {"IDENTITY_RECONCILE_ONLY", "IDENTITY_FINAL_EVIDENCE",
                       "IDENTITY_FINAL_EVIDENCE_ONLY", "IDENTITY_FINALIZE_ONLY"}
        if (reuse_stages.intersection(stages) and args.identity_evidence_mode == "rna-atac"
                and "IDENTITY_RECONCILIATION" not in stages):
            required_stage = ("scores" if "IDENTITY_RECONCILE_ONLY" in stages else
                              "finalized" if "IDENTITY_FINALIZE_ONLY" in stages else "decisions")
            try:
                if required_stage == "scores" and lib_num in getattr(args, "_identity_mt_rebind", ()):
                    # The MT-specific plan checked the other audited scores. Verify
                    # the raw ATAC inputs and the entire prior candidate generation too.
                    from atac_refresh import identity_audit_current
                    from identity_reconciliation import candidate_atac_audits_current
                    if not identity_audit_current(lib_num, args) or not candidate_atac_audits_current(
                            get_identity_subdir(args, "candidates"), get_identity_atac_refresh_root(args),
                            lib_num, args.identity_audit_root):
                        raise ValueError(f"lib{lib_num}: ATAC audit inputs changed during MT recovery planning")
                else:
                    require_current_atac_stage(lib_num, args, required_stage)
            except ValueError as exc:
                failures.append(str(exc))

        if "IDENTITY_FINAL_EVIDENCE_ONLY" in stages:
            selected_inputs = {
                "candidate decisions": get_identity_candidate_path(
                    lib_num, args),
                "reconciled decisions": get_reconciled_cells_path(lib_num),
            }
            missing_selected = [
                label for label, path in selected_inputs.items()
                if not check_file_exists(path)]
            if not os.path.isfile(get_reconciled_assignments_path(lib_num)):
                missing_selected.append("reconciled assignments")
            if missing_selected:
                failures.append(
                    f"lib{lib_num}: IDENTITY_FINAL_EVIDENCE_ONLY missing "
                    + ", ".join(missing_selected))

        if "IDENTITY_FINALIZE_ONLY" in stages:
            selected_inputs = {
                "demux assignments": get_demux_prefix(lib_num)
                + ".assignments",
                "candidate decisions": get_identity_candidate_path(
                    lib_num, args),
                "reconciled decisions": get_reconciled_cells_path(lib_num),
            }
            missing_selected = [
                label for label, path in selected_inputs.items()
                if not check_file_exists(path)]
            if not os.path.isfile(get_reconciled_assignments_path(lib_num)):
                missing_selected.append("reconciled assignments")
            if missing_selected:
                failures.append(
                    f"lib{lib_num}: IDENTITY_FINALIZE_ONLY missing "
                    + ", ".join(missing_selected))

        if "IDENTITY_RECONCILIATION" in stages:
            prefix = get_demux_prefix(lib_num)
            diagnostics = prefix + ".diagnostics.gz"
            diagnostics_generated_upstream = (
                "DEMUX" in stages and not args.individual_only_demux)
            if (not diagnostics_generated_upstream and
                    not check_file_exists(diagnostics)):
                failures.append(
                    f"lib{lib_num}: IDENTITY_RECONCILIATION demux diagnostics missing: "
                    f"{diagnostics}")
            nn_path = get_ploidy_calls_path(lib_num)
            if "PLOIDY_NN" not in stages and not check_file_exists(nn_path):
                failures.append(
                    f"lib{lib_num}: IDENTITY_RECONCILIATION NN input missing: {nn_path}")
            identity_audit_lib = os.path.join(
                args.identity_audit_root, f"lib{lib_num}")
            identity_audit_paths = (
                os.path.join(identity_audit_lib, f"lib{lib_num}.call_qc.tsv.gz"),
                os.path.join(identity_audit_lib, f"lib{lib_num}.swap_report.tsv"),
            )
            for apath in identity_audit_paths:
                produced_here = "POSTHOC" in stages and (
                    not _needs_rna_pair_audits(stages, args) or _posthoc_supplies_identity_audit(args))
                if not produced_here and not check_file_exists(apath):
                    failures.append(
                        f"lib{lib_num}: IDENTITY_RECONCILIATION audit input missing: {apath}")
            if _needs_rna_pair_audits(stages, args):
                from identity_reconciliation import rna_native_audits_ready
                if not rna_native_audits_ready(args.identity_audit_root, lib_num):
                    repair_inputs = [get_expected_pool_metadata()]
                    if get_allowed_identities():
                        repair_inputs.append(get_allowed_identities())
                    if "DEMUX" not in stages:
                        repair_inputs.extend(prefix + ext for ext in (".samples", ".counts"))
                    for path in repair_inputs:
                        if not check_file_exists(path):
                            failures.append(f"lib{lib_num}: cached RNA audit repair input missing: {path}")
            # RNA mode is deliberately ATAC-blind: no ATAC path is expanded,
            # validated, globbed, or opened here.

        if "IDENTITY_RECONCILE_ONLY" in stages:
            prefix = get_demux_prefix(lib_num)
            required_existing = [
                prefix + ".assignments",
                get_identity_candidate_path(lib_num, args),
                get_identity_nuclear_score_path(lib_num, args),
                os.path.join(get_identity_subdir(args, "nuclear"), f"lib{lib_num}.identity_site_fold_scores.tsv.gz"),
                get_ploidy_calls_path(lib_num),
                os.path.join(args.identity_audit_root, f"lib{lib_num}", f"lib{lib_num}.call_qc.tsv.gz"),
            ]
            if args.identity_require_mt and lib_num not in getattr(args, "_identity_mt_repairs", ()):
                required_existing.append(get_mt_identity_score_path(lib_num, args))
            if args.identity_evidence_mode == "rna-atac":
                required_existing.append(get_atac_identity_score_path(lib_num, args))
            for path in required_existing:
                if not check_file_exists(path):
                    failures.append(
                        f"lib{lib_num}: IDENTITY_RECONCILE_ONLY existing evidence input missing: {path}")

        if "MT_FUSION" in stages:
            if (mt_manifest_libraries is not None and
                    lib_num not in mt_manifest_libraries):
                continue
            bam = get_mt_bam_path(lib_num, args)
            if not bam or not check_file_exists(bam):
                failures.append(f"lib{lib_num}: MT_FUSION BAM missing: {bam}")
            auto_empty_barcodes = (
                args.mt_ambient_qc_max is not None and
                not args.mt_ambient_none and
                not args.mt_ambient_profile_template and
                not args.mt_empty_barcodes_template
            )
            if auto_empty_barcodes:
                filtered_barcodes = get_filtered_barcodes(lib_num)
                if not check_file_exists(filtered_barcodes):
                    failures.append(
                        f"lib{lib_num}: MT_FUSION filtered barcodes missing for automatic "
                        f"MT non-cell barcode derivation: {filtered_barcodes}")
            try:
                library_id = get_mt_library_id(lib_num, args)
            except Exception as e:
                failures.append(f"lib{lib_num}: invalid --mt-library-id-template: {e}")
                library_id = None
            if not library_id:
                failures.append(f"lib{lib_num}: MT_FUSION library_id resolved empty")
            assignments = get_mt_assignments_path(lib_num, args)
            assignment_generated_upstream = (
                (args.mt_assignment_source in ("auto", "reconciled") and
                 "IDENTITY_RECONCILIATION" in stages) or
                (args.mt_assignment_source == "refined" and
                 "TETRA_REFINE" in stages) or
                (args.mt_assignment_source == "demux" and
                 "DEMUX" in stages))
            if (not assignment_generated_upstream and
                    not check_file_exists(assignments)):
                failures.append(
                    f"lib{lib_num}: MT_FUSION assignments missing: {assignments}")
            for template, label in [
                (args.mt_ambient_profile_template, "ambient profile"),
                (args.mt_empty_barcodes_template, "empty barcodes"),
            ]:
                if template:
                    try:
                        path = _expand_mt_template(template, lib_num)
                    except Exception as e:
                        failures.append(f"lib{lib_num}: invalid MT_FUSION {label} template: {e}")
                        continue
                    if not check_file_exists(path):
                        failures.append(f"lib{lib_num}: MT_FUSION {label} missing: {path}")
            rna_ambient_path = get_mt_rna_ambient_path(lib_num, args)
            if rna_ambient_path:
                ambient_source = args.mt_rna_ambient_assignment_source
                ambient_planned = (
                    "CONTAM" in stages and
                    args.mt_rna_ambient_condition in {
                        condition["abbrev"] for condition in cond_list} and
                    ambient_source in resolve_contam_assignment_sources(
                        args.contam_assignment_source))
                if ambient_source in IDENTITY_AMBIENT_ARMS:
                    try:
                        applicable, reason = contam_source_applicable(
                            lib_num, ambient_source)
                        if not applicable:
                            failures.append(
                                f"lib{lib_num}: MT_FUSION RNA ambient arm "
                                f"{ambient_source} is not applicable: {reason}")
                            continue
                    except Exception as exc:
                        failures.append(
                            f"lib{lib_num}: MT_FUSION RNA ambient comparison "
                            f"plan failed: {exc}")
                        continue
                if ambient_planned:
                    # The generated MT job is dependency-bound to this exact
                    # CONTAM job below; no pre-existing rate is required.
                    continue
                try:
                    if ambient_source in IDENTITY_AMBIENT_ARMS:
                        get_mt_rna_ambient_provenance(lib_num, args)
                    elif not check_file_exists(rna_ambient_path):
                        raise FileNotFoundError(rna_ambient_path)
                except (OSError, ValueError) as exc:
                    failures.append(
                        f"lib{lib_num}: MT_FUSION RNA ambient input is missing, "
                        f"incomplete, or stale: {exc}")

    # Shared memory segments (used by CONDF and DEMUX) are node-local to
    # pika/char where the VCF daemon runs. Pre-flight runs on the head node
    # (ash) and cannot see them. The sbatch scripts validate shared memory
    # at runtime on the compute node instead.

    # 5. Shared CONDF source is only needed for DEMUX generation when the
    # selected output directory does not already contain its self-contained
    # demux_input_20M.condf copy. EMPTY_DROPS and CONTAM consume the local
    # per-library .condf links and therefore do not depend on CONDF_DIR.
    if "CONDF" not in stages and "DEMUX" in stages and not args.individual_only_demux:
        for lib_num in lib_nums:
            local_condf = get_local_condf_path(lib_num, "interindiv_20M")
            if not check_file_exists(local_condf):
                shared_condf = CONDF_PATHS["interindiv_20M"]
                if not check_file_exists(shared_condf):
                    failures.append(
                        f"lib{lib_num}: local CONDF missing and shared DEMUX source unavailable: "
                        f"{local_condf} ; {shared_condf}")

    if getattr(args, "full_reconciliation_run", None):
        from orchestrator_full_inputs import validate_full_inputs
        failures.extend(validate_full_inputs(sys.modules[__name__], args, lib_nums))
    return (len(failures) == 0, failures)


def run(args):
    """Main orchestration logic."""
    global AUDIT_ROOT, HYBRID_ROOT, MT_FUSION_ROOT, IDENTITY_RECONCILIATION_ROOT, TETRA_REFINE_ROOT, PLOIDY_CALLS_ROOT
    global EXPECTED_POOL_METADATA, ALLOWED_IDENTITIES, SHARED_VCF, DAEMON_NODELIST
    global MANAGE_VCF_DAEMONS, MANAGED_VCF_RUN_ID, MANAGED_VCF_READY_FILE
    global CONDF_DIR, CONDF_PATHS, PANEL_METADATA, DEMUX_OUTPUT_ROOT
    global IDENTITY_AMBIENT_CANDIDATE_SET
    global SLURM_TIME
    SLURM_TIME = args.time
    supplied_options = {token.split("=", 1)[0] for token in sys.argv[1:]}
    if "--time" in supplied_options and "--atac-refresh-time" not in supplied_options:
        args.atac_refresh_time = args.time
    try:
        configure_runtime_roots(args)
        if getattr(args, "full_reconciliation_run", None):
            output = args.analysis_output_root
            for name in ("demux_output_root", "condf_dir", "atac_refresh_output_root", "audit_root",
                         "identity_audit_root", "identity_reconciliation_root", "identity_score_output_root",
                         "identity_candidate_axis_output_root", "refined_assignments_root",
                         "ploidy_calls_root"):
                value = getattr(args, name)
                if value and not _path_contains(output, value):
                    raise ValueError(f"full-run --{name.replace('_', '-')} must be inside {output}: {value}")
    except ValueError as exc:
        print(f"❌ Invalid mapping/analysis root configuration: {exc}")
        sys.exit(1)
    AUDIT_ROOT = args.audit_root
    HYBRID_ROOT = args.hybrid_root
    MT_FUSION_ROOT = os.path.abspath(args.mt_output_root)
    IDENTITY_RECONCILIATION_ROOT = os.path.abspath(args.identity_reconciliation_root)
    TETRA_REFINE_ROOT = args.refined_assignments_root
    PLOIDY_CALLS_ROOT = args.ploidy_calls_root
    EXPECTED_POOL_METADATA = args.expected_pool_metadata
    if (not getattr(args, "full_reconciliation_run", None)
            and not os.path.isfile(EXPECTED_POOL_METADATA)
            and os.path.isfile(os.path.join(PROCESS_SCRIPTS_DIR, "pool_combinations.tsv"))):
        EXPECTED_POOL_METADATA = os.path.join(PROCESS_SCRIPTS_DIR, "pool_combinations.tsv")
        args.expected_pool_metadata = EXPECTED_POOL_METADATA
    ALLOWED_IDENTITIES = args.allowed_identities
    DEMUX_OUTPUT_ROOT = (
        os.path.abspath(args.demux_output_root)
        if args.demux_output_root else None
    )
    CONDF_DIR = os.path.abspath(args.condf_dir)
    CONDF_PATHS = {
        "interindiv_20M": os.path.join(CONDF_DIR, "demux_input_20M.condf"),
        "interindiv_het_10M": os.path.join(CONDF_DIR, "demux_input_HET_10M.condf"),
        "species_20M": os.path.join(CONDF_DIR, "demux_input_species_20M.condf"),
    }
    PANEL_METADATA = os.path.abspath(args.panel_metadata)
    IDENTITY_AMBIENT_CANDIDATE_SET = args.reconciliation_candidate_set
    SHARED_VCF["interindiv_20M"] = args.shared_main_segment
    SHARED_VCF["species_20M"] = args.shared_species_segment
    SHARED_VCF["interindiv_het_10M"] = args.shared_het_segment
    DAEMON_NODELIST = args.daemon_nodes.strip()
    MANAGE_VCF_DAEMONS = bool(args.manage_vcf_daemons)
    het_enabled = bool(args.with_het_vcf and not args.individual_only_demux)
    args.het_enabled = het_enabled
    if args.refine_contam_condition == "":
        args.refine_contam_condition = None
    if args.ploidy_nn_module == "":
        args.ploidy_nn_module = None
    if args.identity_with_atac:
        args.identity_evidence_mode = "rna-atac"
    if min(args.identity_assessment_cpus, args.identity_assessment_memory_mb) < 1:
        raise ValueError("Identity assessment CPUs and memory must be positive")
    if args.identity_assessment_memory_mb < 512:
        raise ValueError("--identity-assessment-memory-mb must be at least 512")
    assessment_memory = re.fullmatch(r"([1-9][0-9]*)([KMGT]?)", args.identity_assessment_memory.upper())
    if assessment_memory:
        amount, unit = assessment_memory.groups()
        reserved_mb = int(amount) * {"": 1, "K": 1 / 1024, "M": 1, "G": 1024, "T": 1024 ** 2}[unit]
        if args.identity_assessment_memory_mb >= reserved_mb:
            raise ValueError("--identity-assessment-memory-mb must leave working overhead within --identity-assessment-memory")
    if args.identity_pilot:
        from run_parameters import load_parameter_file
        preset = load_parameter_file("legacy_workflow_defaults.json")["presets"]["identity_pilot"]
        if not args.libraries:
            args.libraries = list(preset["libraries"])
        if not args.stage:
            args.stage = preset["stage"]
        if os.path.abspath(args.identity_reconciliation_root) in {
                os.path.abspath(DEFAULT_IDENTITY_RECONCILIATION_ROOT),
                os.path.join(os.path.abspath(AGGREGATE_ROOT), "identity_reconciliation")}:
            args.identity_reconciliation_root = os.path.join(
                args.identity_reconciliation_root, preset["output_suffix"])
            IDENTITY_RECONCILIATION_ROOT = os.path.abspath(args.identity_reconciliation_root)
            args.reconciliation_figure_root = os.path.join(
                args.reconciliation_figure_root, preset["output_suffix"])
        print(preset["message"])
    if not 0.0 <= args.identity_poor_fit_residual <= 1.0:
        print(
            "❌ Identity scoring requires --identity-poor-fit-residual within [0,1].")
        sys.exit(1)

    if args.lib19_full_test:
        from run_parameters import load_parameter_file
        preset = load_parameter_file("legacy_workflow_defaults.json")["presets"]["lib19_full_test"]
        args.with_posthoc = preset["with_posthoc"]
        args.with_hybrid = preset["with_hybrid"]
        if not args.libraries:
            args.libraries = list(preset["libraries"])
        if not args.stage:
            args.stage = preset["stage"]

    # Resolve libraries
    if args.libraries:
        lib_nums = parse_library_range(args.libraries)
    else:
        lib_nums = list(ALL_LIBRARIES)

    requested_identity_work = bool(
        args.with_identity_reconciliation or args.with_identity_score or
        {"IDENTITY_RECONCILIATION", IDENTITY_FILL_MISSING_STAGE} & {
            item.strip().upper() for item in str(args.stage or "").split(",")})
    if requested_identity_work and set(lib_nums) != set(ALL_LIBRARIES):
        canonical_roots = {
            os.path.abspath(DEFAULT_IDENTITY_RECONCILIATION_ROOT),
            os.path.join(os.path.abspath(AGGREGATE_ROOT), "identity_reconciliation")}
        if os.path.abspath(args.identity_reconciliation_root) in canonical_roots:
            scope = "subset_" + "_".join(f"lib{value}" for value in sorted(lib_nums))
            args.identity_reconciliation_root = os.path.join(args.identity_reconciliation_root, scope)
            args.reconciliation_figure_root = os.path.join(args.reconciliation_figure_root, scope)
            IDENTITY_RECONCILIATION_ROOT = os.path.abspath(args.identity_reconciliation_root)
            print(f"Selected-library reconciliation output: {IDENTITY_RECONCILIATION_ROOT}")

    # Validate library numbers
    bad_libs = [l for l in lib_nums if l not in LIB_INFO]
    if bad_libs:
        print(f"❌ Unknown library numbers: {bad_libs}")
        print(f"   Valid range: 1-40")
        sys.exit(1)

    try:
        demux_thread_overrides = parse_demux_thread_overrides(
            args.demux_thread_override)
    except ValueError as exc:
        print(f"❌ {exc}")
        sys.exit(1)
    try:
        resume_failed_demux_libs = set(parse_library_range(
            args.resume_failed_demux_libraries))
    except (TypeError, ValueError) as exc:
        print(f"❌ Invalid --resume-failed-demux-libraries value: {exc}")
        sys.exit(1)
    unselected_resume_libraries = sorted(
        resume_failed_demux_libs - set(lib_nums))
    if unselected_resume_libraries:
        print(
            "❌ Raw DEMUX recovery requested for an unselected library: "
            + ", ".join(
                f"lib{library}" for library in unselected_resume_libraries))
        sys.exit(1)
    unselected_thread_overrides = sorted(set(demux_thread_overrides) - set(lib_nums))
    if unselected_thread_overrides:
        print(
            "❌ DEMUX thread override supplied for an unselected library: "
            + ", ".join(f"lib{library}" for library in unselected_thread_overrides))
        sys.exit(1)

    # Resolve conditions. Explicit --conditions wins. Otherwise use the named
    # roster; the focused production condition is the default and ``all`` is
    # retained as an explicit compatibility set.
    if args.conditions:
        bad_conds = [c for c in args.conditions if c not in COND_BY_ABBREV]
        if bad_conds:
            print(f"❌ Unknown conditions: {', '.join(bad_conds)}")
            print(f"   Available: {', '.join(ALL_CONDITION_ABBREVS)}")
            sys.exit(1)
        cond_list = [COND_BY_ABBREV[c] for c in args.conditions]
        condition_selection_label = "explicit --conditions"
    else:
        cond_list = resolve_condition_set(args.condition_set)
        condition_selection_label = f"--condition-set {args.condition_set}"

    if (args.mt_rna_ambient_condition and
            args.mt_rna_ambient_condition not in COND_BY_ABBREV):
        print(
            "❌ Unknown --mt-rna-ambient-condition: "
            f"{args.mt_rna_ambient_condition}")
        sys.exit(1)
    if (args.mt_rna_ambient_condition and
            args.mt_rna_ambient_assignment_source in IDENTITY_AMBIENT_ARMS and
            COND_BY_ABBREV[args.mt_rna_ambient_condition]["mode"] not in
            (1, 3, "1+SR")):
        print(
            "❌ Four-arm RNA ambient inputs for MT_FUSION require an "
            "individual-native contamination condition.")
        sys.exit(1)
    if (args.mt_rna_ambient_max is not None and
            not 0.0 <= args.mt_rna_ambient_max <= 0.99):
        print("❌ --mt-rna-ambient-max must be between 0 and 0.99")
        sys.exit(1)
    if args.mt_rna_ambient_max is not None and not args.mt_rna_ambient_condition:
        print("❌ --mt-rna-ambient-max requires --mt-rna-ambient-condition")
        sys.exit(1)

    print(
        f"Condition selection: {condition_selection_label}; "
        f"{len(cond_list)} condition(s)"
    )
    if args.condition_set != "all" or args.conditions:
        print("  " + " ".join(c["abbrev"] for c in cond_list))
    print()

    legacy_requested = [c["abbrev"] for c in cond_list if c["mode"] == "1+SR"]
    if legacy_requested:
        print("⚠️  Including parked legacy 1+SR comparator condition(s): "
              + ", ".join(legacy_requested))
        print("   These remain legacy comparison paths, not native species or production joint-evidence modes.")

    # Preserve the reporting selection before identity planning narrows the scientific
    # assignment source to its applied four-arm comparison.
    _track_plot_parents(args)
    args._plot_conditions = [condition["abbrev"] for condition in cond_list]
    args._plot_assignment_source = args.contam_assignment_source
    args._plot_candidate_set = args.reconciliation_candidate_set
    # Resolve stages
    assessment_stages = {"IDENTITY_ASSESSMENT", "IDENTITY_ASSESSMENT_AGGREGATE_ONLY"}
    requested = {part.strip().upper() for part in str(args.stage or "").split(",") if part.strip()}
    plot_names = {"PLOTS", "AMBIENT_PLOTS"}
    args._publish_ambient_tables = bool(
        args.with_ambient_plots or args.full_reconciliation_run or "AMBIENT_PLOTS" in requested)
    if args._publish_ambient_tables and args.ambient_reference_condition and (
            args.ambient_reference_condition not in args._plot_conditions):
        raise ValueError("--ambient-reference-condition must be one of the selected conditions")
    if requested and requested <= plot_names:
        if args.identity_evidence_plan or args.donor_inventory_only or args.diagnose_only:
            raise ValueError("PLOTS renders figures from saved phase outputs")
        return _schedule_plots(args, lib_nums)
    if requested & plot_names:
        requested -= plot_names
        args.stage = ",".join(sorted(requested))
    published_stages = {"IDENTITY_RELEASE_REPLAY", "IDENTITY_PLOIDY_REFRESH"}
    if getattr(args, "ploidy_score_archive", None) and requested != {"IDENTITY_PLOIDY_REFRESH"}:
        raise ValueError("--ploidy-score-archive requires the standalone IDENTITY_PLOIDY_REFRESH stage")
    if getattr(args, "donor_inventory_only", False) and not published_stages & requested:
        raise ValueError("--donor-inventory-only applies to published release replay")
    if published_stages & requested:
        if len(requested) != 1:
            raise ValueError("Select one standalone published-release stage")
        if args.submit and args.identity_evidence_plan:
            raise ValueError("--identity-evidence-plan is read-only; remove --submit for a preview")
        from identity_release_replay import run as replay_published
        return replay_published(sys.modules[__name__], lib_nums, args)
    if getattr(args,"identity_evidence_plan",False):
        requested = {part.strip().upper() for part in str(args.stage or "IDENTITY_FINAL_EVIDENCE").split(",")}
        evidence = requested - {"DROPLET_EVIDENCE"}
        if (args.submit or len(evidence) != 1
                or not evidence <= assessment_stages | {"IDENTITY_FINAL_EVIDENCE", "IDENTITY_FINAL_EVIDENCE_ONLY"}):
            raise ValueError("--identity-evidence-plan requires one final-evidence or assessment stage, optional DROPLET_EVIDENCE, and submission disabled")
        if "DROPLET_EVIDENCE" in requested and args.identity_evidence_mode != "rna-atac":
            raise ValueError("DROPLET_EVIDENCE requires RNA+ATAC reconciliation")
        args._report_droplet_evidence = "DROPLET_EVIDENCE" in requested
        if not evidence & assessment_stages:
            result = _plan_identity_evidence(dict(args=dict(vars(args),submit=True),libraries=lib_nums,
                             reuse_only="IDENTITY_FINAL_EVIDENCE_ONLY" in requested))
            print(json.dumps(result,indent=2,sort_keys=True))
            return 0
    if args.stage:
        stages = {stage.strip() for stage in args.stage.upper().split(",") if stage.strip()}
        aliases = {"IDENTITY_SCORE": "IDENTITY_ASSESSMENT",
                   "IDENTITY_SCORE_AGGREGATE_ONLY": "IDENTITY_ASSESSMENT_AGGREGATE_ONLY"}
        for old, new in aliases.items():
            if old in stages:
                print(f"{old} now selects {new}; historical probability files remain read-only.")
                stages.remove(old)
                stages.add(new)
        if "IDENTITY_OCCUPANCY_AUDIT" in stages:
            if stages != {"IDENTITY_OCCUPANCY_AUDIT"}:
                raise ValueError("IDENTITY_OCCUPANCY_AUDIT runs alone on existing reconciliation decisions")
            orchestrator_jobs.schedule_identity_occupancy_audit(lib_nums, args)
            return 0
        if stages & assessment_stages:
            if len(stages & assessment_stages) != 1 or stages - assessment_stages - {"DROPLET_EVIDENCE"}:
                raise ValueError("Select one assessment stage with optional DROPLET_EVIDENCE")
            args._report_droplet_evidence = "DROPLET_EVIDENCE" in stages
            args._assessment_checkpoint = True
            if args._report_droplet_evidence and args.identity_evidence_mode != "rna-atac":
                raise ValueError("DROPLET_EVIDENCE requires RNA+ATAC reconciliation")
            return orchestrator_jobs.run_finalized_assessment(
                lib_nums, args, aggregate_only="IDENTITY_ASSESSMENT_AGGREGATE_ONLY" in stages)
        if "DROPLET_EVIDENCE_COHORT" in stages:
            if stages != {"DROPLET_EVIDENCE_COHORT"}:
                raise ValueError("DROPLET_EVIDENCE_COHORT runs alone on existing library reports")
            orchestrator_jobs.schedule_droplet_cohort(lib_nums, args)
            return _schedule_plots(args, lib_nums, args._plot_parent_jobs)
        if "DROPLET_EVIDENCE" in stages:
            args._report_droplet_evidence = True
            if stages == {"DROPLET_EVIDENCE"}:
                orchestrator_jobs.schedule_droplet_evidence(lib_nums, args)
                return _schedule_plots(args, lib_nums, args._plot_parent_jobs)
        valid_stages = {"IDENTITY_OCCUPANCY_AUDIT", "DROPLET_EVIDENCE", "ATAC_REFRESH", "CLEANUP_RESULTS", "CONDF", "DEMUX", "ATAC_DEMUX", JOINT_DOUBLET_STAGE, "EMPTY_DROPS", "CONTAM", "GEX_AMBIENT", "AMBIENT_VALIDATE", "AMBIENT_SWAP_TEST", "PLOIDY_NN", "TETRA_REFINE", "POSTHOC", "POSTHOC_SUMMARY", "UNEXPECTED_COMPONENT_NN", "HYBRID", "IDENTITY_SCORE", "IDENTITY_SCORE_AGGREGATE_ONLY", CANDIDATE_AXIS_STAGE, IDENTITY_READINESS_STAGE, IDENTITY_FILL_MISSING_STAGE, "IDENTITY_RECONCILIATION", "IDENTITY_FINAL_EVIDENCE", "IDENTITY_FINAL_EVIDENCE_ONLY", "IDENTITY_FINALIZE_ONLY", "IDENTITY_RECONCILE_ONLY", "MT_FUSION", "MT_POPULATION"}
        bad_stages = stages - valid_stages
        if bad_stages:
            print(f"❌ Unknown stages: {bad_stages}. Valid: {', '.join(sorted(valid_stages))}")
            sys.exit(1)
    else:
        stages = {"CONDF", "DEMUX", "CONTAM"}
        if any(c.get("needs_empty_drops") for c in cond_list):
            stages.add("EMPTY_DROPS")


    if "ATAC_REFRESH" in stages:
        if stages != {"ATAC_REFRESH"}:
            raise ValueError("ATAC_REFRESH includes its complete demux/ambient/reconciliation chain; select it alone")
        from atac_refresh import run_refresh
        return run_refresh(sys.modules[__name__], args, lib_nums)

    if "ATAC_DEMUX" in stages:
        if stages != {"ATAC_DEMUX"}:
            print("❌ ATAC_DEMUX is an isolated standalone stage.")
            sys.exit(1)
        status = run_atac_demux(args, lib_nums)
        return status or _schedule_plots(args, lib_nums, args._plot_parent_jobs)

    if JOINT_DOUBLET_STAGE in stages:
        if stages != {JOINT_DOUBLET_STAGE}:
            print("❌ JOINT_DOUBLET is an isolated standalone stage.")
            sys.exit(1)
        return run_joint_doublet(args, lib_nums)

    if args.skip_demux:
        stages.discard("DEMUX")

    if resume_failed_demux_libs and "DEMUX" not in stages:
        print(
            "❌ --resume-failed-demux-libraries requires DEMUX in --stage")
        sys.exit(1)

    if args.demux_filtered_threads < 2:
        print("❌ --demux-threads must be at least 2")
        sys.exit(1)

    # A dedicated CONDF refresh must not force downstream stages.  It simply
    # ensures Stage 1 is included and rebuilds all central CONDF artifacts.
    # Any DEMUX jobs submitted in the same invocation inherit the normal
    # afterok dependency on the newly submitted CONDF jobs.
    if args.regenerate_condf:
        stages.add("CONDF")

    if args.with_refine:
        stages.add("TETRA_REFINE")
    if args.with_ploidy_nn:
        stages.add("PLOIDY_NN")
        stages.add("TETRA_REFINE")
    if args.with_posthoc:
        stages.add("POSTHOC")
    if args.with_hybrid:
        stages.add("HYBRID")
        stages.add("POSTHOC")
    if args.with_mt_fusion:
        stages.add("MT_FUSION")
    if args.with_mt_population:
        stages.add("MT_FUSION")
        stages.add("MT_POPULATION")
    if args.with_identity_reconciliation:
        stages.add("IDENTITY_RECONCILIATION")
    if args.with_identity_score:
        stages.add("IDENTITY_RECONCILIATION")
    if args.identity_reconcile_only:
        # Standalone shortcut: preserve the historical meaning of
        # --identity-reconcile-only as reconcile + validate only.  When the
        # caller explicitly requested another stage (for example MT_FUSION),
        # compose the lightweight reconciliation refresh with that stage
        # instead of silently replacing the entire requested stage set.
        if args.stage or args.with_mt_fusion or args.with_mt_population:
            stages.add("IDENTITY_RECONCILE_ONLY")
        else:
            stages = {"IDENTITY_RECONCILE_ONLY"}
    if "IDENTITY_RECONCILE_ONLY" in stages:
        stages.discard("IDENTITY_RECONCILIATION")
    if IDENTITY_READINESS_STAGE in stages and stages != {IDENTITY_READINESS_STAGE}:
        print(f"❌ {IDENTITY_READINESS_STAGE} is a standalone audit stage.")
        sys.exit(1)
    if IDENTITY_FILL_MISSING_STAGE in stages and stages != {IDENTITY_FILL_MISSING_STAGE}:
        print(f"❌ {IDENTITY_FILL_MISSING_STAGE} is a standalone repair stage.")
        sys.exit(1)
    if IDENTITY_FILL_MISSING_STAGE in stages and not args.identity_candidate_axis_output_root:
        args.identity_candidate_axis_output_root = os.path.join(
            os.path.abspath(args.identity_reconciliation_root),
            "candidate_axis")
    if "IDENTITY_RECONCILIATION" in stages:
        # The routine reconciliation graph owns its frozen candidate-axis and
        # ambient evidence tail and the all-cell Brier assessment.
        stages.discard("IDENTITY_SCORE")
        stages.discard("IDENTITY_FINAL_EVIDENCE")
    if "DROPLET_EVIDENCE" in stages and (
            args.identity_evidence_mode != "rna-atac" or
            stages.isdisjoint({"IDENTITY_RECONCILIATION", "IDENTITY_FINAL_EVIDENCE"})):
        raise ValueError("DROPLET_EVIDENCE requires existing outputs or an RNA+ATAC reconciliation or final-evidence stage")
    if ("IDENTITY_FINAL_EVIDENCE" in stages and
            stages - {"DROPLET_EVIDENCE"} not in (
                {"IDENTITY_FINAL_EVIDENCE"},
                {"IDENTITY_RECONCILE_ONLY", "IDENTITY_FINAL_EVIDENCE"})):
        print("❌ IDENTITY_FINAL_EVIDENCE runs alone or with IDENTITY_RECONCILE_ONLY. Either can also request DROPLET_EVIDENCE.")
        sys.exit(1)
    if ("IDENTITY_FINAL_EVIDENCE_ONLY" in stages and
            stages != {"IDENTITY_FINAL_EVIDENCE_ONLY"}):
        print("❌ IDENTITY_FINAL_EVIDENCE_ONLY is a standalone resume stage.")
        sys.exit(1)
    if ("IDENTITY_FINALIZE_ONLY" in stages and
            stages != {"IDENTITY_FINALIZE_ONLY"}):
        print("❌ IDENTITY_FINALIZE_ONLY is a standalone resume stage.")
        sys.exit(1)
    if "IDENTITY_SCORE_AGGREGATE_ONLY" in stages and len(stages) != 1:
        print("❌ IDENTITY_SCORE_AGGREGATE_ONLY is a standalone frozen-input stage.")
        print("   Finish reconciliation/scoring first, then run aggregate-only separately.")
        sys.exit(1)
    if CANDIDATE_AXIS_STAGE in stages and stages != {CANDIDATE_AXIS_STAGE}:
        print("❌ IDENTITY_CANDIDATE_AXIS is a standalone frozen-input stage.")
        print("   Run it alone after the requested reconciliations are validated.")
        sys.exit(1)
    if CANDIDATE_AXIS_STAGE in stages:
        targeted_event = bool(args.identity_candidate_axis_event_id)
        targeted_proposal = bool(args.identity_candidate_axis_proposal)
        if targeted_event != targeted_proposal:
            print(
                "❌ Candidate-axis event ID and proposal must be supplied together.")
            sys.exit(1)
        if targeted_event and len(lib_nums) != 1:
            print("❌ Targeted candidate-axis mode requires exactly one library.")
            sys.exit(1)
        if not args.identity_candidate_axis_output_root:
            print("❌ IDENTITY_CANDIDATE_AXIS requires an explicit output root.")
            sys.exit(1)
        if not os.path.isabs(args.identity_candidate_axis_output_root):
            print("❌ --identity-candidate-axis-output-root must be absolute.")
            sys.exit(1)
    if {"IDENTITY_SCORE", "IDENTITY_RECONCILE_ONLY"} <= stages:
        print("❌ IDENTITY_SCORE cannot run with IDENTITY_RECONCILE_ONLY in one command.")
        print("   Refresh and validate reconciliation first, then launch IDENTITY_SCORE.")
        sys.exit(1)
    if "MT_FUSION" in stages and not args.mt_ratios_only:
        stages.add("MT_POPULATION")

    if "CLEANUP_RESULTS" in stages and stages != {"CLEANUP_RESULTS"}:
        print("❌ CLEANUP_RESULTS is a standalone maintenance stage.")
        print("   Run it by itself before submitting the next pipeline run.")
        sys.exit(1)

    if "AMBIENT_VALIDATE" in stages:
        if (args.contam_assignment_source != IDENTITY_AMBIENT_SELECTOR or
                args.reconciliation_candidate_set != "applied"):
            print(
                "AMBIENT_VALIDATE automatically uses applied reconciliation "
                "assignments and rosters.")
        args.contam_assignment_source = IDENTITY_AMBIENT_SELECTOR
        args.reconciliation_candidate_set = "applied"
        IDENTITY_AMBIENT_CANDIDATE_SET = "applied"

    if "AMBIENT_SWAP_TEST" in stages and len(cond_list) > 8:
        print("❌ AMBIENT_SWAP_TEST accepts at most eight conditions per run.")
        print("   Use --conditions or a smaller --condition-set.")
        sys.exit(1)
    if {"AMBIENT_VALIDATE", "AMBIENT_SWAP_TEST"} & stages:
        unsupported = [
            condition["abbrev"] for condition in cond_list
            if condition["mode"] not in (1, 3)]
        if unsupported:
            selected = ", ".join(sorted(
                {"AMBIENT_VALIDATE", "AMBIENT_SWAP_TEST"} & stages))
            print(f"❌ {selected} supports individual modes 1/3 only: "
                  + ", ".join(unsupported))
            sys.exit(1)
    if (args.contam_assignment_source == IDENTITY_AMBIENT_SELECTOR and
            ({"CONTAM", "AMBIENT_VALIDATE", "GEX_AMBIENT"}
             & stages) and
            ({"IDENTITY_RECONCILIATION", "IDENTITY_RECONCILE_ONLY"} & stages)):
        print("❌ reconciliation-four-arm consumes a completed, validated identity reconciliation.")
        print("   Run identity reconciliation first, then launch CONTAM/AMBIENT_PLOTS in a second command.")
        sys.exit(1)
    if ("AMBIENT_SWAP_TEST" in stages and
            ({"IDENTITY_RECONCILIATION", "IDENTITY_RECONCILE_ONLY"} & stages)):
        print("❌ AMBIENT_SWAP_TEST consumes a completed identity reconciliation ledger.")
        print("   Finish identity reconciliation first, then launch the swap test.")
        sys.exit(1)
    if (args.mt_rna_ambient_condition and
            args.mt_rna_ambient_assignment_source in IDENTITY_AMBIENT_ARMS and
            "MT_FUSION" in stages and
            ({"IDENTITY_RECONCILIATION", "IDENTITY_RECONCILE_ONLY"} & stages)):
        print("❌ Four-arm RNA ambient MT_FUSION consumes a completed identity reconciliation plan.")
        print("   Finish identity reconciliation first, then launch CONTAM/MT_FUSION in a second command.")
        sys.exit(1)
    if "GEX_AMBIENT" in stages:
        if (args.gex_cluster_source == "manual" and
                not args.gex_clusters_template):
            print("❌ --gex-cluster-source manual requires --gex-clusters-template.")
            sys.exit(1)
        unsupported = [
            condition["abbrev"] for condition in cond_list
            if condition["mode"] != 1
        ]
        if unsupported:
            print("❌ GEX_AMBIENT currently accepts individual-native mode-1 conditions only.")
            print("   Unsupported selected conditions: " + ", ".join(unsupported))
            print("   For the planned pilot use --condition-set ck-minimal.")
            sys.exit(1)
        if (args.gex_cpus < 1 or args.gex_memory_gb < 1 or args.gex_top_n < 1 or
                args.gex_auto_data_features < 0 or args.gex_auto_min_genes < 1 or
                args.gex_auto_neighbors < 2 or args.gex_auto_pca_components < 2 or
                args.gex_auto_stability_repeats < 2):
            print("❌ GEX resources/top-N must be positive; auto feature count may be 0, and min genes/neighbors/PCA/repeats must be valid")
            sys.exit(1)
        try:
            re.compile(args.gex_skip_genes_regex)
            re.compile(args.gex_auto_exclude_genes_regex)
            resolutions = [
                float(value) for value in args.gex_auto_resolution_grid.split(",")
                if value.strip()]
            if not resolutions or any(value <= 0 for value in resolutions):
                raise ValueError("--gex-auto-resolution-grid requires positive values")
            _gex_safe_name(args.gex_analysis_name)
        except (re.error, ValueError) as exc:
            print(f"❌ Invalid GEX_AMBIENT analysis option: {exc}")
            sys.exit(1)

    # Reconciliation-owned files are products of IDENTITY_RECONCILIATION, not
    # prerequisites for a first MT run. Add that composite stage automatically
    # only when the selected MT path actually needs those products and they are
    # not already present. Generic --force applies to the explicitly selected
    # downstream stage; identity regeneration must be requested explicitly.
    mt_needs_identity = False
    if "MT_POPULATION" in stages:
        mt_needs_identity = any(
            not check_file_exists(_mt_single_cell_product(lib_num, "_cells.tsv.gz"))
            for lib_num in lib_nums)
    if ("MT_FUSION" in stages and
            args.mt_assignment_source in ("auto", "reconciled")):
        mt_needs_identity = mt_needs_identity or any(
            not os.path.isfile(_mt_single_cell_product(lib_num, ".assignments"))
            for lib_num in lib_nums)
    if mt_needs_identity and "IDENTITY_RECONCILE_ONLY" not in stages:
        if (args.mt_rna_ambient_condition and
                args.mt_rna_ambient_assignment_source in IDENTITY_AMBIENT_ARMS):
            print("❌ Four-arm RNA ambient MT_FUSION needs completed identity reconciliation outputs.")
            print("   Run identity reconciliation first, then launch the controlled ambient comparison.")
            sys.exit(1)
        stages.add("IDENTITY_RECONCILIATION")

    # MT may have added reconciliation after the initial requested-stage scope
    # was resolved. Protect the full-cohort canonical root in that path too.
    if "IDENTITY_RECONCILIATION" in stages and set(lib_nums) != set(ALL_LIBRARIES):
        canonical_roots = {
            os.path.abspath(DEFAULT_IDENTITY_RECONCILIATION_ROOT),
            os.path.join(os.path.abspath(AGGREGATE_ROOT), "identity_reconciliation")}
        if os.path.abspath(args.identity_reconciliation_root) in canonical_roots:
            scope = "subset_" + "_".join(f"lib{value}" for value in sorted(lib_nums))
            args.identity_reconciliation_root = os.path.join(args.identity_reconciliation_root, scope)
            args.reconciliation_figure_root = os.path.join(args.reconciliation_figure_root, scope)
            IDENTITY_RECONCILIATION_ROOT = os.path.abspath(args.identity_reconciliation_root)
            print(f"Selected-library reconciliation output: {IDENTITY_RECONCILIATION_ROOT}")

    # These are the only resolved stages in this orchestrator that generate
    # commands consuming the nuclear DEMUX pileup sidecars. Force controls
    # recounting but is deliberately not itself a pileup request.
    demux_pileup_required = bool(
        {"IDENTITY_SCORE", "IDENTITY_RECONCILIATION"} & stages)
    args.demux_pileup_required = demux_pileup_required

    daemon_stages_selected = bool({"CONDF", "DEMUX"} & stages)
    if MANAGE_VCF_DAEMONS and daemon_stages_selected:
        try:
            daemon_nodes = get_vcf_daemon_nodes()
        except ValueError as exc:
            print(f"❌ {exc}")
            sys.exit(1)
        if not daemon_nodes:
            print("❌ Managed VCF daemons require at least one --daemon-nodes host.")
            sys.exit(1)
        configure_managed_vcf_segments()
    else:
        MANAGED_VCF_RUN_ID = None
        MANAGED_VCF_READY_FILE = None

    mt_analysis_libs = list(lib_nums)
    mt_nonapplicable_libs = []
    if ({"MT_FUSION", "MT_POPULATION"} & stages and
            args.mt_site_manifest and check_file_exists(args.mt_site_manifest)):
        try:
            mt_manifest_libraries = get_mt_manifest_library_numbers(args.mt_site_manifest)
        except Exception:
            # Preflight below reports the concrete manifest error. Keep the full
            # library set here so no unrelated exception masks that diagnosis.
            mt_manifest_libraries = None
        if mt_manifest_libraries is not None:
            mt_analysis_libs = [lib for lib in lib_nums if lib in mt_manifest_libraries]
            mt_nonapplicable_libs = [lib for lib in lib_nums if lib not in mt_manifest_libraries]

    # Diagnose-only mode
    if args.diagnose_only:
        diagnose(
            lib_nums, cond_list, condition_selection_label,
            het_enabled=het_enabled)
        return

    if "IDENTITY_RECONCILE_ONLY" in stages and args.identity_require_mt:
        orchestrator_jobs.plan_required_mt_recovery(lib_nums, args)

    # Pre-flight validation (runs by default, skip with --skip-validation)
    if not args.skip_validation:
        ok, failures = preflight_validate(lib_nums, cond_list, stages, args=args)
        if not ok:
            print("=" * 72)
            print("PRE-FLIGHT VALIDATION FAILED")
            print(f"  {len(failures)} problem(s) found:")
            print()
            for f in failures:
                print(f"  ❌ {f}")
            print()
            print("  Fix the issues above, or use --skip-validation to bypass")
            print("  (e.g., when upstream stages will create missing files)")
            print("=" * 72)
            sys.exit(1)
        else:
            print("✅ Pre-flight validation passed")
            print()

    # Create authoritative per-library directories and the small helper-facing
    # symlink index only after validation/diagnosis has finished.
    if stages != {CANDIDATE_AXIS_STAGE}:
        prepare_output_layout(lib_nums, cond_list, stages, args)

    # Arm A is numerically independent of candidate-set selection. Reuse a
    # validated pre-applied calculation through lightweight per-library links,
    # while writing a fresh current-plan contract for plotting/provenance.
    reused_arm_a = []
    if (args.contam_assignment_source == IDENTITY_AMBIENT_SELECTOR and
            args.reconciliation_candidate_set == "applied" and
            ("CONTAM" in stages) and not args.force):
        for lib_num in lib_nums:
            for condition in cond_list:
                source_prefix = materialize_reusable_identity_ambient_arm_a(
                    lib_num, condition["abbrev"])
                if source_prefix:
                    reused_arm_a.append((
                        lib_num, condition["abbrev"], source_prefix))
        if reused_arm_a:
            print("Reused candidate-independent Arm A output(s):")
            for lib_num, condition, source_prefix in reused_arm_a:
                print(
                    f"  lib{lib_num} {condition}: linked from {source_prefix}")
            print()

    # Print plan header
    print("=" * 72)
    print("PIPELINE ORCHESTRATOR")
    print(f"  Release: {ORCHESTRATOR_RELEASE}")
    print(f"  Libraries: {len(lib_nums)} ({min(lib_nums)}-{max(lib_nums)})")
    print(f"  Conditions: {len(cond_list)}")
    if {"CONTAM", "GEX_AMBIENT"} & stages:
        print(
            "  Contamination assignment source(s): " + ", ".join(
                resolve_contam_assignment_sources(
                    args.contam_assignment_source)))
        if args.contam_assignment_source == IDENTITY_AMBIENT_SELECTOR:
            print(
                "  Reconciliation candidate set: "
                + args.reconciliation_candidate_set)
    elif "AMBIENT_VALIDATE" in stages:
        print("  Validation arms: E demux/fixed-profile, F reconciled/fixed-profile")
        print("  Reconciliation candidate set: applied (automatic)")
    elif "AMBIENT_SWAP_TEST" in stages:
        print(
            "  Swap-test arms: G original/fixed-profile, "
            "H proposed/fixed-profile, J original/joint-profile, "
            "K proposed/joint-profile")
        print(f"  Candidate discovery: {get_identity_event_path(args)}")
    stage_order = ["CONDF", "DEMUX", "ATAC_DEMUX", JOINT_DOUBLET_STAGE, "EMPTY_DROPS", "CONTAM", "GEX_AMBIENT", "AMBIENT_VALIDATE", "AMBIENT_SWAP_TEST", "PLOIDY_NN", "TETRA_REFINE", "POSTHOC", "POSTHOC_SUMMARY", "UNEXPECTED_COMPONENT_NN", "HYBRID", "IDENTITY_SCORE", "IDENTITY_SCORE_AGGREGATE_ONLY", CANDIDATE_AXIS_STAGE, IDENTITY_READINESS_STAGE, IDENTITY_FILL_MISSING_STAGE, "IDENTITY_RECONCILIATION", "IDENTITY_RECONCILE_ONLY", "IDENTITY_FINAL_EVIDENCE", "IDENTITY_FINAL_EVIDENCE_ONLY", "IDENTITY_FINALIZE_ONLY", "DROPLET_EVIDENCE", "DROPLET_EVIDENCE_COHORT", "MT_FUSION", "MT_POPULATION"]
    stages_display = [s for s in stage_order if s in stages]
    if stages - {"CLEANUP_RESULTS", IDENTITY_READINESS_STAGE}:
        stages_display.append("PLOTS")
    print(f"  Stages: {', '.join(stages_display)}")
    print(f"  Job time limit: {SLURM_TIME}")
    if IDENTITY_READINESS_STAGE in stages:
        print("  Submit: NOT APPLICABLE (readiness audit)")
    else:
        print(f"  Submit: {'YES' if args.submit else 'DRY RUN'}")
    print(f"  Force all selected stages: {'YES' if args.force else 'no'}")
    print(f"  Regenerate CONDF: {'YES' if args.regenerate_condf else 'no'}")
    print(f"  Individual-only DEMUX: {'enabled' if args.individual_only_demux else 'disabled'}")
    if resume_failed_demux_libs:
        print(
            "  Raw DEMUX recovery libraries: "
            + ", ".join(
                f"lib{library}"
                for library in sorted(resume_failed_demux_libs)))
    print(
        "  HET VCF panel in DEMUX: "
        + ("enabled (explicit opt-in)" if het_enabled else "disabled")
    )
    if "DEMUX" in stages:
        print(
            "  Default DEMUX threads: "
            f"{args.demux_filtered_threads} (fused dense/sparse mode)"
        )
        if demux_thread_overrides:
            print(
                "  Per-library DEMUX thread overrides: "
                + ", ".join(
                    f"lib{library}:{threads}"
                    for library, threads in sorted(demux_thread_overrides.items())))
    print(
        "  DEMUX pileup sidecars: "
        + ("required by selected identity stage" if demux_pileup_required else
           "not requested"))
    print(f"  Mapping input root: {BEEGFS_ROOT}")
    print(
        "  Analysis output root: "
        + (args.analysis_output_root if args.analysis_output_root else
           "production/default layout"))
    print(f"  Aggregate analysis root: {AGGREGATE_ROOT}")
    print(
        "  DEMUX output root: "
        + (DEMUX_OUTPUT_ROOT if DEMUX_OUTPUT_ROOT else
           f"in-place under {BEEGFS_ROOT}/<library>/{DEMUX_SUBDIR}")
    )
    print(f"  CONDF directory: {CONDF_DIR}")
    print(f"  Panel metadata: {PANEL_METADATA}")
    if INTERINDIVIDUAL_PANEL:
        print(f"  RNA and ATAC interindividual SNP union: {INTERINDIVIDUAL_PANEL}")
    print(f"  NoMito individual VCF source: {VCF_SOURCE_PATHS['interindiv_20M']}")
    print(
        "  NoMito HET VCF source: "
        + (VCF_SOURCE_PATHS["interindiv_het_10M"] if het_enabled else
           "disabled"))
    print(f"  NoMito species VCF source: {VCF_SOURCE_PATHS['species_20M']}")
    if daemon_stages_selected:
        if MANAGE_VCF_DAEMONS:
            print(f"  VCF daemon lifecycle: orchestrator-managed run {MANAGED_VCF_RUN_ID}")
            print(f"  Managed main segment: {SHARED_VCF['interindiv_20M']}")
            print(
                "  Managed HET segment: "
                + (SHARED_VCF["interindiv_het_10M"] if het_enabled else
                   "disabled"))
            print(f"  Managed species segment: {SHARED_VCF['species_20M']}")
        else:
            print("  VCF daemon lifecycle: externally managed")
    if ({"IDENTITY_SCORE", "IDENTITY_SCORE_AGGREGATE_ONLY", "IDENTITY_RECONCILIATION",
         IDENTITY_READINESS_STAGE, IDENTITY_FILL_MISSING_STAGE,
         "IDENTITY_FINAL_EVIDENCE", "IDENTITY_FINAL_EVIDENCE_ONLY",
         "IDENTITY_FINALIZE_ONLY",
         "IDENTITY_RECONCILE_ONLY"} & stages):
        print(f"  IDENTITY_RECONCILIATION root: {args.identity_reconciliation_root}")
        print(f"  IDENTITY evidence mode: {args.identity_evidence_mode}")
        print(f"  IDENTITY audit root: {args.identity_audit_root}")
        if "IDENTITY_FINAL_EVIDENCE" in stages:
            from identity_workload import describe_identity_workload
            print(describe_identity_workload(
                lib_nums, reconcile_first="IDENTITY_RECONCILE_ONLY" in stages,
                droplet=getattr(args, "_report_droplet_evidence", False),
                ambient_reports=args.identity_ambient_reports, evidence_mode=args.identity_evidence_mode,
                mt_repairs=len(getattr(args, "_identity_mt_repairs", ()))))
        if "IDENTITY_RECONCILIATION" in stages:
            print(
                "  Final evidence: frozen candidate axis plus controlled and "
                "four-arm ambient comparisons")
        if IDENTITY_READINESS_STAGE in stages:
            print("  Readiness audit: all required per-library inputs, evidence, ambient output, and canonical products")
        if IDENTITY_FILL_MISSING_STAGE in stages:
            print("  Fill-missing: run absent production ambient/evidence, then rebuild the complete selected-library ledger")
            print(
                "  Completion candidate axis: "
                f"{args.identity_candidate_axis_output_root}")
        if {"IDENTITY_RECONCILE_ONLY", "IDENTITY_FINAL_EVIDENCE"} <= stages:
            print(
                "  Identity recovery: reuse completed scores; queue "
                "reconciliation -> validation -> final evidence and finalization")
        elif "IDENTITY_FINAL_EVIDENCE" in stages:
            print(
                "  Final-evidence resume: reuse completed reconciliation and "
                "submit only missing evidence plus canonical finalization")
        if "IDENTITY_FINAL_EVIDENCE_ONLY" in stages:
            print(
                "  Final-evidence-only resume: reuse all completed per-library "
                "evidence; submit selected-library aggregates and finalization")
        if "IDENTITY_FINALIZE_ONLY" in stages:
            print(
                "  Finalize-only resume: reuse completed evidence aggregates; "
                "submit only canonical finalization")
        if "IDENTITY_RECONCILE_ONLY" in stages:
            if args.identity_require_mt:
                repairs = getattr(args, "_identity_mt_repairs", ())
                print(f"  Required MT scoring before reconciliation: {len(repairs)} job(s)" +
                      (f" for libraries {','.join(map(str, repairs))}" if repairs else ""))
            print("  IDENTITY reconcile-only: reuse existing metadata and current modality scores")
    if CANDIDATE_AXIS_STAGE in stages:
        candidate_paths = _candidate_axis_paths(args)
        print(f"  IDENTITY_CANDIDATE_AXIS root: {candidate_paths['root']}")
        if args.identity_candidate_axis_event_id:
            print(
                "  Fixed event: " + args.identity_candidate_axis_event_id +
                " -> " + args.identity_candidate_axis_proposal)
        else:
            print(
                "  Finalized reconciliation events: enumerated automatically")
        print(
            "  Candidate-axis interpretation: geometric fixed-pair position; "
            "not confidence or probability an identity is correct")
        print(
            "  Jobs: PAIRS -> SCORE -> AGGREGATE; aggregate depends on both upstream jobs")
    if "MT_FUSION" in stages:
        print(f"  MT_FUSION VCF: {args.mt_vcf}")
        print(f"  MT_FUSION site manifest: {args.mt_site_manifest}")
        print(
            "  MT_FUSION RNA ambient covariate: " +
            (f"{args.mt_rna_ambient_condition} "
             f"[{args.mt_rna_ambient_assignment_source}]"
             if args.mt_rna_ambient_condition else "disabled"))
        if mt_nonapplicable_libs:
            print(
                "  MT_FUSION not applicable (zero ratio-manifest rows): " +
                ", ".join(f"lib{x}" for x in mt_nonapplicable_libs))
    if "MT_POPULATION" in stages:
        print(f"  MT_POPULATION reconciliation root: {get_identity_reconciliation_root()}")
    if "GEX_AMBIENT" in stages:
        print(f"  GEX_AMBIENT analysis: {_gex_safe_name(args.gex_analysis_name)}")
        print(f"  GEX_AMBIENT summary: {get_gex_ambient_summary_dir(args)}")
        if args.gex_cluster_source == "auto":
            print(
                "  GEX clusters: automatic RNA-only stable Leiden partition "
                f"from all filtered-MEX cells ({args.gex_auto_resolution_grid})")
        elif args.gex_cluster_source == "h5ad":
            print(
                f"  GEX clusters: H5AD obs[{args.gex_h5ad_cluster_column!r}] "
                f"from {args.ploidy_nn_h5ad}")
        else:
            print(f"  GEX clusters: manual template {args.gex_clusters_template}")
        if args.gex_marker_genes:
            print(f"  GEX auto marker union: {args.gex_marker_genes}")
        print("  GEX gene scope: " +
              (f"exclude /{args.gex_skip_genes_regex}/"
               if args.gex_skip_genes_regex else
               "all parsed Gene Expression features"))
    if "AMBIENT_VALIDATE" in stages:
        print(
            "  AMBIENT_VALIDATE output: "
            f"{get_ambient_plot_run_dir(args, cond_list)}/fixed_profile_validation")
        print(
            "  Fixed empty-drop profile: one deterministic sample of "
            f"up to {AMBIENT_VALIDATION_PROFILE_MAX_EMPTY} droplets per "
            f"applicable library (seed {AMBIENT_VALIDATION_PROFILE_SEED})")
    if "AMBIENT_SWAP_TEST" in stages:
        swap_discovery = discover_ambient_swap_events(args)
        print(
            "  AMBIENT_SWAP_TEST output: "
            + get_ambient_swap_test_output_root(
                args, cond_list,
                ambient_swap_discovery_id(swap_discovery)))
        print(
            "  Candidate selection: STRONG/DECISIVE supported unexpected "
            "exact-identity events with an admissible single-cell proposal")
        print(
            "  Fixed empty-drop profile: one deterministic sample of "
            f"up to {AMBIENT_VALIDATION_PROFILE_MAX_EMPTY} droplets per "
            f"applicable library (seed {AMBIENT_VALIDATION_PROFILE_SEED})")
    if "CLEANUP_RESULTS" in stages:
        print(f"  Cleanup root: {AGGREGATE_ROOT}")
        print(
            "  Retention: newest completed result per generated workflow; "
            "newest logical log/script attempt")
        print(
            "  Protected: CONDF, indexes, reconciliation, posthoc, hybrid, "
            "ploidy, tetra-refine, mitochondrial, GEX ambient, migration journals")
    print(f"  Daemon-bound nodes: {DAEMON_NODELIST if DAEMON_NODELIST else 'UNPINNED BY EXPLICIT OVERRIDE'}")
    print(f"  Date: {datetime.now().strftime('%Y-%m-%d %H:%M')}")
    print("=" * 72)
    print()

    # Track generated scripts and job IDs for dependency chaining
    generated = []
    condf_job_ids = []
    demux_job_ids = {}   # lib_num -> job_id
    planned_demux_libraries = set()
    empty_job_ids = {}   # lib_num -> job_id
    contam_job_ids = {}  # (condition_abbrev, assignment_source, lib_num) -> job_id
    contam_generated_keys = set()  # populated for submitted and dry-run jobs
    gex_cluster_job_ids = {}  # lib_num -> automatic/H5AD cluster job id
    gex_ambient_job_ids = {}  # (condition, assignment source, lib) -> job id
    ambient_validation_profile_job_ids = {}
    ambient_validation_fixed_job_ids = []
    ambient_swap_profile_job_ids = {}
    ambient_swap_arm_job_ids = []
    ploidy_nn_job_id = None
    tetra_refine_job_ids = {}  # lib_num -> job_id
    posthoc_job_ids = {} # lib_num -> job_id
    posthoc_summary_job_ids = {}  # lib_num -> job_id
    unexpected_component_nn_job_ids = {}  # lib_num -> job_id
    hybrid_job_ids = {}  # lib_num -> job_id
    mt_fusion_job_ids = {}  # lib_num -> job_id
    mt_fusion_changed = False
    identity_metadata_job_id = None
    identity_candidates_job_ids = {}  # lib_num -> job_id
    identity_atac_evidence_jobs = {}
    identity_candidates_aggregate_job_id = None
    identity_score_job_ids = {}
    identity_score_pair_manifest_job_id = None
    identity_reconcile_job_id = None
    identity_validate_job_id = None
    identity_final_evidence_job_id = None
    vcf_holder_job_ids = []
    vcf_consumer_job_ids = []
    vcf_abort_guard = None
    vcf_cleanup_armed = {"value": False}

    if CANDIDATE_AXIS_STAGE in stages:
        print("--- IDENTITY_CANDIDATE_AXIS: finalized-event fixed-pair scoring ---")
        pair_job_ids = {}
        score_job_ids = {}
        for lib_num in lib_nums:
            if (not args.force and not args.identity_candidate_axis_event_id and
                    _identity_candidate_axis_library_outputs_complete(lib_num, args)):
                print(f"  lib{lib_num}: reusing compatible fixed-pair axis scores")
                continue
            pair_script = generate_identity_candidate_axis_pairs_script(
                lib_num, args
            )
            generated.append((
                f"IDENTITY_CANDIDATE_AXIS_PAIRS_lib{lib_num}",
                f"lib{lib_num}", pair_script,
            ))
            pair_job_id = None
            if args.submit:
                pair_job_id = submit_job(pair_script)
                pair_job_ids[lib_num] = pair_job_id
                print(
                    f"  ✅ IDENTITY_CANDIDATE_AXIS_PAIRS_lib{lib_num}: "
                    f"job {pair_job_id}"
                )
            else:
                print(f"  Generated PAIRS lib{lib_num}: {pair_script}")

            score_script = generate_identity_candidate_axis_score_script(
                lib_num, args, [pair_job_id] if pair_job_id else None
            )
            generated.append((
                f"IDENTITY_CANDIDATE_AXIS_SCORE_lib{lib_num}",
                f"lib{lib_num}", score_script,
            ))
            score_job_id = None
            if args.submit:
                score_job_id = submit_job(score_script)
                score_job_ids[lib_num] = score_job_id
                print(
                    f"  ✅ IDENTITY_CANDIDATE_AXIS_SCORE_lib{lib_num}: "
                    f"job {score_job_id} afterok:{pair_job_id}"
                )
            else:
                print(
                    f"  Generated SCORE lib{lib_num}: {score_script} "
                    f"[afterok: IDENTITY_CANDIDATE_AXIS_PAIRS_lib{lib_num}]"
                )

        aggregate_dependencies = [
            pair_job_ids[lib_num] for lib_num in lib_nums
            if lib_num in pair_job_ids
        ] + [
            score_job_ids[lib_num] for lib_num in lib_nums
            if lib_num in score_job_ids
        ]
        aggregate_script = generate_identity_candidate_axis_aggregate_script(
            lib_nums, args, aggregate_dependencies or None)
        generated.append((
            "IDENTITY_CANDIDATE_AXIS_AGGREGATE", "all_requested", aggregate_script))
        if args.submit:
            aggregate_job_id = submit_job(aggregate_script)
            print(
                "  ✅ IDENTITY_CANDIDATE_AXIS_AGGREGATE: job "
                f"{aggregate_job_id} after all pair and score jobs")
        else:
            print(
                f"  Generated AGGREGATE: {aggregate_script} "
                "[afterok: all requested pair and score jobs]")
        print()
        print(f"Generated {2 * len(lib_nums) + 1} candidate-axis jobs.")
        return _schedule_plots(args, lib_nums, args._plot_parent_jobs)

    if "CLEANUP_RESULTS" in stages:
        print("--- CLEANUP_RESULTS: remove obsolete generated results ---")
        cleanup_bundle = generate_cleanup_results_script(lib_nums)
        generated.append((
            "CLEANUP_RESULTS", "all_stage_results", cleanup_bundle["script"]))
        print(f"  Generated: {cleanup_bundle['script']}")
        print(
            "  Ledger: "
            f"{os.path.join(AGGREGATE_ROOT, 'cleanup_results_summary.tsv')}")
        if args.submit:
            cleanup_job_id = submit_job(cleanup_bundle["script"])
            print(f"  ✅ all-stage result cleanup: job {cleanup_job_id}")
        print()

    condf_force = args.force or args.regenerate_condf
    active_condf_keys = [
        key for key in CONDF_PATHS
        if key != "interindiv_het_10M" or het_enabled]
    condf_work_planned = (
        "CONDF" in stages and any(
            condf_force or not check_file_exists(CONDF_PATHS[key])
            for key in active_condf_keys))
    demux_work_planned = (
        "DEMUX" in stages and any(
            (args.force or lib_num in resume_failed_demux_libs or
             not demux_outputs_complete(
                lib_num, individual_only=args.individual_only_demux,
                require_pileup=demux_pileup_required)) and
            check_file_exists(get_bam_path(lib_num))
            for lib_num in lib_nums))
    vcf_service_needed = bool(
        MANAGE_VCF_DAEMONS and (condf_work_planned or demux_work_planned))

    if vcf_service_needed:
        reference_bam = resolve_vcf_daemon_reference_bam(lib_nums)
        if reference_bam is None:
            raise RuntimeError(
                "managed VCF daemon service has work but no selected reference BAM")
        print("--- Managed VCF daemons: run-scoped holder launch ---")
        state_dir = get_vcf_daemon_state_dir(MANAGED_VCF_RUN_ID)
        os.makedirs(state_dir, exist_ok=True)
        sentinel = os.path.join(state_dir, "TEARDOWN")
        if os.path.exists(sentinel):
            os.unlink(sentinel)
        if args.submit:
            def _signal_vcf_holders_on_submit_abort():
                if vcf_cleanup_armed["value"]:
                    return
                try:
                    os.makedirs(state_dir, exist_ok=True)
                    Path(sentinel).touch()
                    print(
                        "WARNING: orchestration ended before the VCF cleanup "
                        "watcher was armed; teardown sentinel planted for "
                        "submitted holder jobs", file=sys.stderr)
                except OSError as exc:
                    print(
                        f"ERROR: could not plant emergency VCF teardown "
                        f"sentinel {sentinel}: {exc}", file=sys.stderr)
            vcf_abort_guard = _signal_vcf_holders_on_submit_abort
            atexit.register(vcf_abort_guard)
        for node in get_vcf_daemon_nodes():
            holder_script = generate_vcf_daemon_holder_script(
                node, reference_bam, MANAGED_VCF_RUN_ID,
                include_het=het_enabled)
            generated.append(("VCF_DAEMON_HOLDER", node, holder_script))
            print(f"  Generated holder: {node}")
            if args.submit:
                holder_id = submit_job(holder_script)
                vcf_holder_job_ids.append(holder_id)
                print(f"  ✅ {node}: holder job {holder_id}")
        print()

    # ---- Stage 1 CONDF: .condf generation ----
    if "CONDF" in stages:
        print("--- Stage 1 CONDF: .condf generation ---")
        for vcf_key in CONDF_PATHS:
            if vcf_key == "interindiv_het_10M" and not het_enabled:
                print(
                    "  ↪ interindiv_het_10M: disabled "
                    "(default; use --with-het-vcf)")
                continue
            if check_file_exists(CONDF_PATHS[vcf_key]) and not condf_force:
                print(f"  ✅ {vcf_key}: already exists, skipping")
                continue

            script_path, _ = generate_condf_script(vcf_key, force=condf_force)
            generated.append(("CONDF", vcf_key, script_path))
            print(f"  Generated: {script_path}")

            if args.submit:
                jid = submit_job(script_path)
                if jid:
                    condf_job_ids.append(jid)
                    vcf_consumer_job_ids.append(jid)
                    print(f"  ✅ Submitted: job {jid}")
        print()

    # ---- Stage 2 DEMUX: Demux ----
    if "DEMUX" in stages:
        print("--- Stage 2 DEMUX: Demux ---")
        for lib_num in lib_nums:
            # Match the generated job's complete bundle contract so a partial
            # run cannot be skipped on the login node.
            demux_done = demux_outputs_complete(
                lib_num, individual_only=args.individual_only_demux,
                require_pileup=demux_pileup_required)
            resume_failed_raw = lib_num in resume_failed_demux_libs
            if demux_done and not args.force and not resume_failed_raw:
                print(f"  ✅ lib{lib_num}: demux outputs exist, skipping")
                continue

            # Check BAM exists
            bam = get_bam_path(lib_num)
            if not check_file_exists(bam):
                print(f"  ⚠️  lib{lib_num}: BAM missing ({bam}), skipping")
                continue

            dep_ids = condf_job_ids if condf_job_ids else None
            demux_threads = demux_thread_overrides.get(
                lib_num, args.demux_filtered_threads)
            script_path = generate_demux_script(
                lib_num, condf_job_ids=dep_ids, force=args.force,
                het_enabled=het_enabled,
                individual_only=args.individual_only_demux,
                filtered_threads=demux_threads,
                resume_failed_raw=resume_failed_raw,
                require_pileup=demux_pileup_required)
            generated.append(("DEMUX", f"lib{lib_num}", script_path))
            planned_demux_libraries.add(lib_num)
            print(f"  Generated: lib{lib_num}")

            if args.submit:
                jid = submit_job(script_path)
                if jid:
                    demux_job_ids[lib_num] = jid
                    vcf_consumer_job_ids.append(jid)
                    print(f"  ✅ lib{lib_num}: job {jid}")
        print()

    if vcf_service_needed:
        cleanup_script = generate_vcf_daemon_cleanup_script(
            MANAGED_VCF_RUN_ID, vcf_holder_job_ids,
            vcf_consumer_job_ids)
        generated.append(("VCF_DAEMON_CLEANUP", MANAGED_VCF_RUN_ID,
                          cleanup_script))
        print("--- Managed VCF daemons: cleanup watcher ---")
        print(f"  Generated: {cleanup_script}")
        if args.submit:
            cleanup_id = submit_job(cleanup_script)
            print(f"  ✅ Cleanup watcher: job {cleanup_id}")
            vcf_cleanup_armed["value"] = True
            if vcf_abort_guard is not None:
                atexit.unregister(vcf_abort_guard)
        print()

    # ---- Stage 3 EMPTY_DROPS: Empty drops ----
    if "EMPTY_DROPS" in stages:
        print("--- Stage 3 EMPTY_DROPS: Empty drops ---")
        for lib_num in lib_nums:
            # Check if already done
            if (check_file_exists(get_empty_drops_indiv(lib_num)) and
                check_file_exists(get_empty_drops_species(lib_num)) and
                not args.force):
                print(f"  ✅ lib{lib_num}: empty drops outputs exist, skipping")
                continue

            # Determine dependency
            dep_id = demux_job_ids.get(lib_num)

            # If not submitting DEMUX in this run, verify demux outputs exist
            if dep_id is None and "DEMUX" not in stages:
                prefix = get_demux_prefix(lib_num)
                if not check_file_exists(prefix + ".counts"):
                    print(f"  ⚠️  lib{lib_num}: demux outputs missing, skipping")
                    continue

            # EMPTY_DROPS now runs both individual and species expected-lines
            # restrictions. Keep this guard here too so --skip-validation does
            # not produce a generated sbatch with a missing --ids input.
            try:
                el = get_expected_lines(lib_num)
                species_el = get_species_expected_lines(lib_num) if el is not None else None
            except Exception as e:
                print(f"  ⚠️  lib{lib_num}: expected_lines generation failed, skipping ({e})")
                continue
            if el is None or species_el is None:
                print(f"  ⚠️  lib{lib_num}: expected_lines missing, skipping EMPTY_DROPS")
                continue

            script_path = generate_empty_drops_script(
                lib_num, demux_job_id=dep_id, force=args.force)
            generated.append(("EMPTY_DROPS", f"lib{lib_num}", script_path))
            print(f"  Generated: lib{lib_num}")

            if args.submit:
                jid = submit_job(script_path)
                if jid:
                    empty_job_ids[lib_num] = jid
                    print(f"  ✅ lib{lib_num}: job {jid}")
        print()

    # ---- Stage 4 CONTAM: Contamination estimation ----
    if "CONTAM" in stages:
        print("--- Stage 4 CONTAM: Contamination estimation ---")
        q_count = 0
        q_skipped = 0
        q_blocked = 0
        q_not_applicable = 0

        contamination_sources = resolve_contam_assignment_sources(
            args.contam_assignment_source)
        for cond in cond_list:
            abbrev = cond["abbrev"]

            for assignment_source in contamination_sources:
                cond_generated = 0
                for lib_num in lib_nums:
                    try:
                        applicable, reason = contam_source_applicable(
                            lib_num, assignment_source)
                    except Exception as exc:
                        q_blocked += 1
                        print(
                            f"  ⚠️  {abbrev}/{assignment_source}/lib{lib_num}: "
                            f"comparison plan unavailable ({exc})")
                        continue
                    if not applicable:
                        q_not_applicable += 1
                        print(
                            f"  ↪ {abbrev}/{assignment_source}/lib{lib_num}: "
                            f"not applicable ({reason})")
                        continue

                    # Check if output exists
                    if check_output_exists(
                            lib_num, abbrev, assignment_source) and not args.force:
                        q_skipped += 1
                        continue

                    # Determine which dependency to use
                    if cond["needs_empty_drops"]:
                        dep_id = empty_job_ids.get(lib_num)
                        if dep_id is None and "EMPTY_DROPS" not in stages:
                            if cond["needs_empty_drops"] == "individual":
                                if not check_file_exists(get_empty_drops_indiv(lib_num)):
                                    q_blocked += 1
                                    continue
                            elif cond["needs_empty_drops"] in ("species", "species_fixed"):
                                if not check_file_exists(get_empty_drops_species(lib_num)):
                                    q_blocked += 1
                                    continue
                    else:
                        dep_id = demux_job_ids.get(lib_num)
                        if dep_id is None and "DEMUX" not in stages:
                            prefix = get_demux_prefix(lib_num)
                            if not check_file_exists(prefix + ".counts"):
                                q_blocked += 1
                                continue

                    # Check expected_lines at the mode's native resolution and
                    # materialize the explicit individual donor roster when needed.
                    try:
                        arm_inputs = (
                            identity_ambient_arm_inputs(lib_num, assignment_source)
                            if assignment_source in IDENTITY_AMBIENT_ARMS else None)
                        el = (
                            arm_inputs["receiver_lines"] if arm_inputs else
                            get_species_expected_lines(lib_num)
                            if cond["mode"] in (2, 4, 5) else
                            get_expected_lines(lib_num))
                        candidates = (
                            arm_inputs["ambient_candidates"] if arm_inputs else
                            get_individual_ambient_candidates(lib_num)
                            if cond["mode"] in (1, 3, "1+SR", LEGACY2C_MODE)
                            else None)
                    except Exception:
                        el = None
                        candidates = None
                    if el is None or (
                            cond["mode"] in (1, 3, "1+SR", LEGACY2C_MODE)
                            and not (candidates and check_file_exists(candidates))):
                        q_blocked += 1
                        continue

                    script_path = generate_contam_script(
                        lib_num, cond, dep_job_id=dep_id, force=args.force,
                        assignment_source=assignment_source)
                    generated.append((
                        "CONTAM",
                        f"{abbrev}/{assignment_source}/lib{lib_num}",
                        script_path))
                    contam_generated_keys.add(
                        (abbrev, assignment_source, lib_num))
                    cond_generated += 1
                    q_count += 1

                    if args.submit:
                        jid = submit_job(script_path)
                        if jid:
                            contam_job_ids[
                                (abbrev, assignment_source, lib_num)] = jid
                            print(
                                f"  ✅ {abbrev}/{assignment_source}/lib{lib_num}: "
                                f"job {jid}")

                if cond_generated > 0:
                    print(
                        f"  {abbrev}/{assignment_source}: "
                        f"{cond_generated} jobs generated")

        print()
        print(f"  CONTAM totals: {q_count} generated, "
              f"{q_skipped} skipped (output exists), "
              f"{q_blocked} blocked (missing prereqs), "
              f"{q_not_applicable} not applicable")
        print()

    # ---- GEX_AMBIENT: gene-level ambient profile and concentration tables ----
    if "GEX_AMBIENT" in stages:
        print("--- GEX_AMBIENT: ambient gene-expression profiles ---")
        gex_runs = []
        generated_count = 0
        skipped_count = 0
        blocked_count = 0
        not_applicable_count = 0
        gex_blocked_keys = set()
        assignment_sources = resolve_contam_assignment_sources(
            args.contam_assignment_source)
        if args.gex_cluster_source in {"auto", "h5ad"}:
            if args.gex_cluster_source == "auto":
                print(
                    "  auto clusters: raw filtered MEX for every library; "
                    "writing deterministic numbered groups")
            else:
                print(
                    "  h5ad clusters: reusing --ploidy-nn-h5ad and writing "
                    "deterministic numbered groups")
            for lib_num in lib_nums:
                if (gex_auto_cluster_outputs_complete(lib_num, args) and
                        not args.force):
                    print(f"    lib{lib_num}: generated clusters already exist")
                    continue
                cluster_script = generate_gex_auto_cluster_script(
                    lib_num, args, force=args.force)
                generated.append((
                    "GEX_AUTO_CLUSTERS", f"lib{lib_num}", cluster_script))
                print(f"    Generated {args.gex_cluster_source} clusters: lib{lib_num}")
                if args.submit:
                    jid = submit_job(cluster_script)
                    if jid:
                        gex_cluster_job_ids[lib_num] = jid
                        print(f"      ✅ job {jid}")
        for cond in cond_list:
            abbrev = cond["abbrev"]
            for assignment_source in assignment_sources:
                for lib_num in lib_nums:
                    try:
                        applicable, reason = contam_source_applicable(
                            lib_num, assignment_source)
                    except Exception as exc:
                        blocked_count += 1
                        print(
                            f"  ⚠️  {abbrev}/{assignment_source}/lib{lib_num}: "
                            f"comparison plan unavailable ({exc})")
                        continue
                    if not applicable:
                        not_applicable_count += 1
                        print(
                            f"  ↪ {abbrev}/{assignment_source}/lib{lib_num}: "
                            f"not applicable ({reason})")
                        continue
                    out_prefix = get_gex_ambient_prefix(
                        lib_num, abbrev, assignment_source, args)
                    cluster_path = get_gex_cluster_path(lib_num, args)
                    run_key = f"lib{lib_num}__{abbrev}__{assignment_source}"
                    gex_runs.append({
                        "run_key": run_key,
                        "library": lib_num,
                        "condition": abbrev,
                        "assignment_source": assignment_source,
                        "cluster_source": args.gex_cluster_source,
                        "profile": out_prefix + ".gex_profile",
                        "clusters": cluster_path,
                    })

                    if gex_ambient_outputs_complete(
                            lib_num, abbrev, assignment_source, args) and not args.force:
                        skipped_count += 1
                        continue

                    dep_id = contam_job_ids.get(
                        (abbrev, assignment_source, lib_num))
                    dep_ids = [
                        job_id for job_id in (
                            dep_id, gex_cluster_job_ids.get(lib_num))
                        if job_id is not None]
                    source_prefix = get_contam_prefix(
                        lib_num, abbrev, assignment_source)
                    source_ready = all(check_file_exists(
                            source_prefix + suffix) for suffix in (
                                ".contam_rate", ".contam_prof",
                                ".assignments", ".samples"))
                    source_planned = (
                        (abbrev, assignment_source, lib_num)
                        in contam_generated_keys)
                    if dep_id is None and not source_ready and not source_planned:
                        print(
                            f"  ⚠️  {abbrev}/{assignment_source}/lib{lib_num}: "
                            "source contamination bundle is unavailable")
                        blocked_count += 1
                        gex_blocked_keys.add((abbrev, assignment_source, lib_num))
                        continue
                    script_path = generate_gex_ambient_script(
                        lib_num, cond, assignment_source, args,
                        dep_job_ids=dep_ids, force=args.force)
                    generated.append((
                        "GEX_AMBIENT",
                        f"{abbrev}/{assignment_source}/lib{lib_num}",
                        script_path))
                    generated_count += 1
                    print(
                        f"  Generated: {abbrev}/{assignment_source}/lib{lib_num}")
                    if args.submit:
                        jid = submit_job(script_path)
                        if jid:
                            gex_ambient_job_ids[
                                (abbrev, assignment_source, lib_num)] = jid
                            print(f"    ✅ job {jid}")

        if gex_blocked_keys:
            gex_runs = [
                run for run in gex_runs
                if (run["condition"], run["assignment_source"], run["library"])
                not in gex_blocked_keys
            ]

        if gex_runs:
            summary_script, _ = generate_gex_ambient_summary_script(
                args, gex_runs,
                dep_job_ids=list(gex_ambient_job_ids.values()))
            generated.append(("GEX_AMBIENT_SUMMARY", args.gex_analysis_name,
                              summary_script))
            print(f"  Summary: {get_gex_ambient_summary_dir(args)}")
            if args.submit:
                summary_jid = submit_job(summary_script)
                print(f"  ✅ GEX_AMBIENT summary job {summary_jid}")
        else:
            print("  ⚠️  No runnable or completed GEX_AMBIENT profiles to summarize")
        print(
            f"  GEX_AMBIENT totals: {generated_count} generated, "
            f"{skipped_count} complete, {blocked_count} blocked, "
            f"{not_applicable_count} not applicable")
        print()


    # ---- AMBIENT_VALIDATE: production fixed-profile E/F comparison ----
    if "AMBIENT_VALIDATE" in stages:
        print("--- AMBIENT_VALIDATE: fixed-profile original-vs-reconciled assignments ---")
        validation_plans = {}
        for lib_num in lib_nums:
            plan = prepare_ambient_validation_plan(
                lib_num, args.reconciliation_candidate_set)
            validation_plans[lib_num] = plan
            if not plan.get("applicable"):
                print(
                    f"  ↪ lib{lib_num}: not applicable "
                    f"({plan['skip_reason']})")
                continue
            profile_script = generate_ambient_validation_profile_script(
                lib_num, plan, force=args.force)
            generated.append((
                "AMBIENT_VALIDATE_PROFILE", f"lib{lib_num}", profile_script))
            print(
                f"  lib{lib_num}: targets={','.join(plan['targets_list'])}; "
                f"production donors={len(plan['production_roster_list'])}")
            if args.submit:
                jid = submit_job(profile_script)
                ambient_validation_profile_job_ids[lib_num] = jid
                print(f"  ✅ fixed profile lib{lib_num}: job {jid}")

        for lib_num, plan in validation_plans.items():
            if not plan.get("applicable"):
                continue
            for cond in cond_list:
                fixed_script = generate_ambient_validation_fixed_script(
                    lib_num, cond, args, plan,
                    dep_job_id=ambient_validation_profile_job_ids.get(lib_num),
                    force=args.force)
                generated.append((
                    "AMBIENT_VALIDATE_FIXED",
                    f"{cond['abbrev']}/lib{lib_num}", fixed_script))
                if args.submit:
                    jid = submit_job(fixed_script)
                    ambient_validation_fixed_job_ids.append(jid)
                    print(
                        f"  ✅ fixed-profile E/F {cond['abbrev']}/lib{lib_num}: "
                        f"job {jid}")

        aggregate_bundle = generate_ambient_validation_aggregate_script(
            args, cond_list, validation_plans,
            fixed_job_ids=(
                ambient_validation_fixed_job_ids
                if args.submit else None))
        generated.append((
            "AMBIENT_VALIDATE", "selected_libraries",
            aggregate_bundle["script"]))
        print(f"  Output: {aggregate_bundle['output_root']}")
        print(f"  Generated: {aggregate_bundle['script']}")
        if args.submit:
            jid = submit_job(aggregate_bundle["script"])
            print(f"  ✅ validation aggregate: job {jid}")
        print()

    # ---- AMBIENT_SWAP_TEST: auto-discovered fixed G/H and joint J/K comparison ----
    if "AMBIENT_SWAP_TEST" in stages:
        print("--- AMBIENT_SWAP_TEST: auto-discovered original-vs-proposed assignments ---")
        swap_discovery = discover_ambient_swap_events(args)
        print(
            f"  Discovery: {swap_discovery['selected_event_count']} supported "
            f"unexpected events across "
            f"{swap_discovery['selected_library_count']} libraries; "
            f"event_min_cells={swap_discovery['event_min_cells']}")
        print(
            "  Cell gate: diploid-to-heterotypic proposals require "
            "tetraploid proposal metadata. Event mass is rechecked afterward.")
        swap_plans = {}
        for lib_num in lib_nums:
            plan = prepare_ambient_swap_test_plan(
                lib_num, args, discovery=swap_discovery)
            swap_plans[lib_num] = plan
            if not plan.get("applicable"):
                print(
                    f"  ↪ lib{lib_num}: not applicable "
                    f"({plan['skip_reason']})")
                continue
            profile_script = generate_ambient_swap_profile_script(
                lib_num, plan, force=args.force)
            generated.append((
                "AMBIENT_SWAP_PROFILE", f"lib{lib_num}", profile_script))
            print(
                f"  lib{lib_num}: candidates="
                f"{','.join(plan['candidate_identities'])}; "
                f"selected cells={plan['n_selected_cells']}; "
                f"source controls={plan['n_source_controls']}; "
                f"profile donors={len(plan['production_roster_list'])}")
            if args.submit:
                jid = submit_job(profile_script)
                ambient_swap_profile_job_ids[lib_num] = jid
                print(f"  ✅ discovered-candidate profile lib{lib_num}: job {jid}")

        for lib_num, plan in swap_plans.items():
            if not plan.get("applicable"):
                continue
            for cond in cond_list:
                arm_script = generate_ambient_swap_arm_script(
                    lib_num, cond, plan,
                    dep_job_id=ambient_swap_profile_job_ids.get(lib_num),
                    force=args.force)
                generated.append((
                    "AMBIENT_SWAP_ARMS",
                    f"{cond['abbrev']}/lib{lib_num}", arm_script))
                if args.submit:
                    jid = submit_job(arm_script)
                    ambient_swap_arm_job_ids.append(jid)
                    print(
                        f"  ✅ fixed-profile G/H + joint-profile J/K "
                        f"{cond['abbrev']}/lib{lib_num}: job {jid}")

        aggregate_bundle = generate_ambient_swap_aggregate_script(
            args, cond_list, swap_plans, swap_discovery,
            arm_job_ids=(
                ambient_swap_arm_job_ids if args.submit else None))
        args._ambient_swap_report = {key: aggregate_bundle[key] for key in ("script", "output_root", "spec")}
        print(f"  PLOTS will render the swap report in {aggregate_bundle['output_root']}")
        print()

    # ---- Stage 5 PLOIDY_NN: optional NN ploidy inference ----
    if "PLOIDY_NN" in stages:
        print("--- Stage 5 PLOIDY_NN: optional NN ploidy inference ---")
        from ploidy_nn_input import full_depth_outputs_current
        current = full_depth_outputs_current(args.ploidy_nn_h5ad, args.ploidy_nn_weights,
                                             args.ploidy_calls_root, lib_nums, qc_only=args.ploidy_nn_qc_only)
        if current is None:
            current = all(check_file_exists(get_ploidy_calls_path(lib)) for lib in lib_nums)
        if current and not args.force:
            print(f"  ✅ ploidy NN outputs already exist for {len(lib_nums)} libraries, skipping")
        else:
            script_path = generate_ploidy_nn_script(lib_nums, force=args.force, args=args)
            generated.append(("PLOIDY_NN", f"libs{min(lib_nums)}-{max(lib_nums)}", script_path))
            print(f"  Generated: libraries {', '.join('lib' + str(x) for x in lib_nums)}")
            if args.submit:
                jid = submit_job(script_path)
                if jid:
                    ploidy_nn_job_id = jid
                    print(f"  ✅ PLOIDY_NN: job {jid}")
        print()

    # ---- Stage 6 TETRA_REFINE: optional biological assignment refinement ----
    if "TETRA_REFINE" in stages:
        print("--- Stage 6 TETRA_REFINE: optional biological assignment refinement ---")
        for lib_num in lib_nums:
            if tetra_refine_outputs_complete(lib_num) and not args.force:
                print(f"  ✅ lib{lib_num}: tetra_refine outputs exist, skipping")
                continue

            deps = []
            if ploidy_nn_job_id:
                deps.append(ploidy_nn_job_id)
            if demux_job_ids.get(lib_num):
                deps.append(demux_job_ids[lib_num])
            if args.refine_contam_condition:
                jid = contam_job_ids.get(
                    (args.refine_contam_condition, "demux", lib_num))
                if jid:
                    deps.append(jid)

            if "DEMUX" not in stages:
                prefix = get_demux_prefix(lib_num)
                needed = [prefix + x for x in [".assignments", ".diagnostics.gz", ".runner_ups.gz"]]
                if any(not check_file_exists(x) for x in needed):
                    print(f"  ⚠️  lib{lib_num}: TETRA_REFINE prerequisites missing, skipping")
                    continue

            script_path = generate_tetra_refine_script(
                lib_num, dep_job_ids=deps, force=args.force, args=args)
            generated.append(("TETRA_REFINE", f"lib{lib_num}", script_path))
            print(f"  Generated: lib{lib_num}")
            if args.submit:
                jid = submit_job(script_path)
                if jid:
                    tetra_refine_job_ids[lib_num] = jid
                    print(f"  ✅ lib{lib_num}: job {jid}")
        print()

    # ---- Stage 7 POSTHOC: Per-cell scoring + swap audit ----
    dual_audits = _needs_rna_pair_audits(stages, args)
    planned_rna_posthoc = set()
    if "POSTHOC" in stages:
        print("--- Stage 7 POSTHOC: tetra_score_calls + sample-swap audit ---")
        for lib_num in lib_nums:
            if _posthoc_summaries_exist(lib_num) and not args.force:
                print(f"  lib{lib_num}: reusing POSTHOC QC and swap summaries")
                continue

            dep_id = tetra_refine_job_ids.get(lib_num) or demux_job_ids.get(lib_num)
            if dep_id is None and "DEMUX" not in stages:
                prefix = get_demux_prefix(lib_num)
                needed = [prefix + x for x in [
                    ".counts", ".condf", ".samples", ".assignments", ".diagnostics.gz", ".runner_ups.gz",
                    ".species_counts", ".species_condf", ".species_samples"]]
                if any(not check_file_exists(x) for x in needed):
                    print(f"  ⚠️  lib{lib_num}: POSTHOC prerequisites missing, skipping")
                    continue

            require_native = dual_audits and _posthoc_supplies_identity_audit(args)
            script_path = generate_posthoc_script(lib_num, dep_job_id=dep_id, force=args.force, require_native=require_native)
            if require_native:
                planned_rna_posthoc.add(lib_num)
            generated.append(("POSTHOC", f"lib{lib_num}", script_path))
            print(f"  Generated: lib{lib_num}")
            if args.submit:
                jid = submit_job(script_path)
                if jid:
                    posthoc_job_ids[lib_num] = jid
                    print(f"  ✅ lib{lib_num}: job {jid}")
                elif require_native:
                    raise RuntimeError(f"lib{lib_num}: could not submit required RNA POSTHOC job")

        # Shared aggregate files are written exactly once, after every POSTHOC
        # job submitted by this invocation has completed successfully.
        if posthoc_job_ids:
            aggregate_script = generate_posthoc_aggregate_script(
                dep_job_ids=list(posthoc_job_ids.values()) if args.submit else None)
            generated.append(("POSTHOC_AGG", "all_libraries", aggregate_script))
            print("  Generated: final all-library POSTHOC aggregate")
            if args.submit:
                jid = submit_job(aggregate_script)
                print(f"  ✅ POSTHOC aggregate: job {jid}")
        print()

    if dual_audits:
        from identity_reconciliation import rna_native_audits_ready
        for lib_num in lib_nums:
            if lib_num in planned_rna_posthoc or rna_native_audits_ready(args.identity_audit_root, lib_num):
                continue
            # Summary-only historical runs can restore missing menus from the RNA cache.
            deps = [jid for jid in (demux_job_ids.get(lib_num), posthoc_job_ids.get(lib_num)) if jid]
            script_path = orchestrator_jobs.generate_rna_cached_audit_script(lib_num, args.identity_audit_root, deps)
            generated.append(("RNA_AUDIT_REPAIR", f"lib{lib_num}", script_path))
            print(f"  lib{lib_num}: generated cached RNA audit repair for {args.identity_audit_root}")
            if args.submit:
                posthoc_job_ids[lib_num] = submit_job(script_path)
                if not posthoc_job_ids[lib_num]:
                    raise RuntimeError(f"lib{lib_num}: could not submit cached RNA audit repair")

    # ---- Stage 7b POSTHOC_SUMMARY: refresh verdicts from existing audit outputs ----
    if "POSTHOC_SUMMARY" in stages:
        print("--- Stage 7b POSTHOC_SUMMARY: refresh swap-audit summaries only ---")
        for lib_num in lib_nums:
            manifest = os.path.join(get_audit_lib_dir(lib_num), f"lib{lib_num}.capabilities.json")
            if not check_file_exists(manifest):
                print(f"  WARNING lib{lib_num}: capabilities manifest missing, skipping")
                continue

            dep_id = posthoc_job_ids.get(lib_num) if dual_audits else None
            script_path = generate_posthoc_summary_script(lib_num, dep_job_id=dep_id)
            generated.append(("POSTHOC_SUMMARY", f"lib{lib_num}", script_path))
            print(f"  Generated: lib{lib_num}")
            if args.submit:
                jid = submit_job(script_path)
                if jid:
                    posthoc_summary_job_ids[lib_num] = jid
                    print(f"  OK lib{lib_num}: job {jid}")

        if posthoc_summary_job_ids or not args.submit:
            aggregate_script = generate_posthoc_aggregate_script(
                dep_job_ids=list(posthoc_summary_job_ids.values()) if args.submit else None)
            generated.append(("POSTHOC_SUMMARY_AGG", "all_libraries", aggregate_script))
            print("  Generated: final all-library aggregate after refreshed summaries")
            if args.submit:
                jid = submit_job(aggregate_script)
                print(f"  OK POSTHOC_SUMMARY aggregate: job {jid}")
        print()

    # ---- Stage 7c UNEXPECTED_COMPONENT_NN: genotype alerts x NN P(tet) ----
    if "UNEXPECTED_COMPONENT_NN" in stages:
        print("--- Stage 7c UNEXPECTED_COMPONENT_NN: supported unexpected genotype cells x NN ploidy ---")
        uc_job_ids = unexpected_component_nn_job_ids
        for lib_num in lib_nums:
            if not has_unexpected_component_signal(lib_num):
                print(f"  lib{lib_num}: no UNEXPECTED_COMPONENT_SIGNAL, skipping")
                continue
            dep_id = posthoc_summary_job_ids.get(lib_num) or posthoc_job_ids.get(lib_num)
            script_path = generate_unexpected_component_nn_script(lib_num, dep_job_id=dep_id)
            generated.append(("UNEXPECTED_COMPONENT_NN", f"lib{lib_num}", script_path))
            print(f"  Generated: lib{lib_num}")
            if args.submit:
                jid = submit_job(script_path)
                if jid:
                    uc_job_ids[lib_num] = jid
                    print(f"  OK lib{lib_num}: job {jid}")

        if uc_job_ids or not args.submit:
            agg_script = generate_unexpected_component_nn_aggregate_script(
                dep_job_ids=list(uc_job_ids.values()) if args.submit else None,
                libraries=lib_nums)
            generated.append(("UNEXPECTED_COMPONENT_NN_AGG", "all_libraries", agg_script))
            print("  Generated: unexpected-component NN aggregate")
            if args.submit:
                jid = submit_job(agg_script)
                print(f"  OK UNEXPECTED_COMPONENT_NN aggregate: job {jid}")
        print()

    # ---- Stage 8 HYBRID: Post-hoc reconciliation ----
    if "HYBRID" in stages:
        legacy.run_hybrid(lib_nums, args, generated, posthoc_job_ids,
                          contam_job_ids, hybrid_job_ids)

    # ---- Stage 8f IDENTITY_RECONCILIATION_READINESS: all-library audit ----
    if IDENTITY_READINESS_STAGE in stages:
        print("--- IDENTITY_RECONCILIATION_READINESS: audit selected libraries ---")
        identity_reconciliation_readiness(lib_nums, args, write_report=True)
        print()

    # ---- Stage 8g IDENTITY_RECONCILIATION_FILL_MISSING: incremental repair ----
    if IDENTITY_FILL_MISSING_STAGE in stages:
        print("--- IDENTITY_RECONCILIATION_FILL_MISSING: repair incomplete libraries and rebuild selected-library ledger ---")
        readiness_rows = identity_reconciliation_readiness(
            lib_nums, args, write_report=True)
        blocked_rows = [
            row for row in readiness_rows if not int(row["upstream_ready"])]
        if blocked_rows:
            detail = "; ".join(
                f"{row['library']} ({row['missing_items']})"
                for row in blocked_rows)
            raise ValueError(
                "IDENTITY_RECONCILIATION_FILL_MISSING cannot repair missing "
                "demux/ploidy/posthoc prerequisites: " + detail)

        incomplete_rows = [
            row for row in readiness_rows
            if row["overall_status"] != "READY"]
        from identity_release_receipts import require_validated_decisions
        existing_decisions=False
        if all(int(row["production_ambient_complete"]) and int(row["reconciliation_evidence_complete"])
               for row in readiness_rows):
            try:
                require_validated_decisions(args.identity_reconciliation_root,lib_nums,args.identity_evidence_mode,
                                            require_mt=getattr(args,"identity_require_mt",False))
                existing_decisions=True
            except (OSError,ValueError):
                pass
        if existing_decisions:
            # The validated decisions are already available. Build once under the
            # dispatch lock, or describe the same selection on a read-only request.
            data=dict(args=dict(vars(args),submit=True),libraries=lib_nums,
                      fill_missing=True,fill_scope_libraries=lib_nums)
            if args.submit:
                identity_final_evidence_worker(json.dumps(data))
            else:
                print(json.dumps(_plan_identity_evidence(data),indent=2,sort_keys=True))
        else:
            ambient_libs = [
                int(row["library"].removeprefix("lib"))
                for row in readiness_rows
                if not int(row["production_ambient_complete"])]
            evidence_libs = [
                int(row["library"].removeprefix("lib"))
                for row in readiness_rows
                if not int(row["reconciliation_evidence_complete"])]
            print(
                "  Production ambient repair libraries: " +
                (" ".join(f"lib{x}" for x in ambient_libs) or "NONE"))
            print(
                "  Full reconciliation-evidence libraries: " +
                (" ".join(f"lib{x}" for x in evidence_libs) or "NONE"))

            condition = COND_BY_ABBREV[AMBIENT_PLOT_DEFAULT_CONDITION]
            ambient_repair_jobs = []
            ambient_repair_by_library = {}
            for lib_num in ambient_libs:
                prefix = get_contam_prefix(
                    lib_num, condition["abbrev"], "demux")
                stale = any(os.path.lexists(prefix + suffix) for suffix in (
                    ".contam_rate", ".contam_prof", ".allele_ratio",
                    ".contam_diagnostics.tsv", ".profile_fit_diagnostics.tsv",
                    ".condf_coverage.tsv", ".run_contract.json",
                    ".geometry_gate_audit.tsv"))
                contam_script = generate_contam_script(
                    lib_num, condition, force=stale,
                    assignment_source="demux")
                generated.append((
                    "CONTAM_REPAIR",
                    f"{condition['abbrev']}/demux/lib{lib_num}",
                    contam_script))
                if args.submit:
                    jid = submit_job(contam_script)
                    if jid:
                        ambient_repair_jobs.append(jid)
                        ambient_repair_by_library[lib_num] = jid
                        print(
                            f"  lib{lib_num}: production ambient repair job "
                            f"{jid}{' (replace partial output)' if stale else ''}")

            metadata_script = generate_identity_metadata_script(lib_nums, args)
            generated.append((
                "IDENTITY_METADATA", "selected_libraries", metadata_script))
            metadata_job = submit_job(metadata_script) if args.submit else None
            if metadata_job:
                print(f"  IDENTITY_METADATA: job {metadata_job}")

            fill_candidate_jobs = {}
            fill_score_jobs = []
            fill_atac_audit_jobs = {}
            fill_atac_evidence_jobs = {}
            fill_atac_fit_deps = {}
            if args.identity_evidence_mode == "rna-atac":
                fill_atac_demux_jobs = schedule_identity_atac_phase(
                    evidence_libs, args, "demux",
                    {lib: [metadata_job] for lib in evidence_libs}, generated)
                fill_atac_audit_jobs = schedule_identity_atac_phase(
                    evidence_libs, args, "audit",
                    {lib: [fill_atac_demux_jobs.get(lib)] for lib in evidence_libs}, generated)
                fill_atac_evidence_jobs = schedule_identity_atac_phase(
                    evidence_libs, args, "evidence",
                    {lib: [metadata_job, fill_atac_demux_jobs.get(lib)]
                     for lib in evidence_libs}, generated)
            for lib_num in evidence_libs:
                candidate_deps = [metadata_job] if metadata_job else []
                if fill_atac_audit_jobs.get(lib_num):
                    candidate_deps.append(fill_atac_audit_jobs[lib_num])
                candidate_script = generate_identity_candidates_script(
                    lib_num, args,
                    dep_job_ids=candidate_deps)
                generated.append((
                    "IDENTITY_CANDIDATES_FILL", f"lib{lib_num}",
                    candidate_script))
                candidate_job = submit_job(candidate_script) if args.submit else None
                if candidate_job:
                    fill_candidate_jobs[lib_num] = candidate_job
                    print(
                        f"  lib{lib_num}: full candidate regeneration job "
                        f"{candidate_job}")


            fill_rna_jobs = orchestrator_jobs.schedule_identity_rna_fits(
                evidence_libs, args, fill_candidate_jobs, ambient_repair_by_library, generated)
            for lib_num in evidence_libs:
                candidate_job = fill_candidate_jobs.get(lib_num)
                score_deps = [candidate_job] if candidate_job else []
                rna_job = fill_rna_jobs[lib_num]
                if rna_job:
                    fill_score_jobs.append(rna_job)
                nuclear_script = generate_identity_nuclear_script(
                    lib_num, args, dep_job_ids=score_deps + ([rna_job] if rna_job else []))
                mt_script = generate_identity_mt_script(
                    lib_num, args, dep_job_ids=score_deps)
                generated.append((
                    "NUCLEAR_IDENTITY_SCORE_FILL", f"lib{lib_num}",
                    nuclear_script))
                generated.append((
                    "MT_IDENTITY_SCORE_FILL", f"lib{lib_num}", mt_script))
                if args.submit:
                    for script in (nuclear_script, mt_script):
                        jid = submit_job(script)
                        if jid:
                            fill_score_jobs.append(jid)
                    print(
                        f"  lib{lib_num}: full nuclear/MT evidence jobs "
                        + ",".join(fill_score_jobs[-2:]))
                if args.identity_evidence_mode == "rna-atac":
                    fill_atac_fit_deps[lib_num] = score_deps + [
                        fill_atac_evidence_jobs.get(lib_num)]

            if args.identity_evidence_mode == "rna-atac":
                fill_atac_fit_jobs = schedule_identity_atac_phase(
                    evidence_libs, args, "fit", fill_atac_fit_deps, generated)
                fill_score_jobs.extend(job for job in fill_atac_fit_jobs.values() if job)

            candidate_aggregate_script = generate_identity_candidates_aggregate_script(
                lib_nums, args,
                dep_job_ids=list(fill_candidate_jobs.values())
                if args.submit else None)
            generated.append((
                "IDENTITY_CANDIDATES_AGGREGATE", "selected_libraries",
                candidate_aggregate_script))
            candidate_aggregate_job = (
                submit_job(candidate_aggregate_script) if args.submit else None)
            if candidate_aggregate_job:
                print(
                    "  IDENTITY_CANDIDATES_AGGREGATE: job "
                    f"{candidate_aggregate_job}")

            reconcile_deps = list(ambient_repair_jobs) + list(fill_score_jobs)
            if candidate_aggregate_job:
                reconcile_deps.append(candidate_aggregate_job)
            reconcile_script = generate_identity_reconcile_script(
                lib_nums, args,
                dep_job_ids=reconcile_deps if args.submit else None, scores_generated=True)
            generated.append((
                "IDENTITY_RECONCILE", "selected_libraries",
                reconcile_script))
            reconcile_job = submit_job(reconcile_script) if args.submit else None
            if reconcile_job:
                print(f"  IDENTITY_RECONCILE all selected libraries: job {reconcile_job}")

            validate_script = generate_identity_validate_script(
                lib_nums, args,
                dep_job_ids=[reconcile_job] if reconcile_job else None)
            generated.append((
                "IDENTITY_VALIDATE", "selected_libraries", validate_script))
            validate_job = submit_job(validate_script) if args.submit else None
            if validate_job:
                print(f"  IDENTITY_VALIDATE all selected libraries: job {validate_job}")

            final_evidence_script = generate_identity_final_evidence_planner_script(
                lib_nums, args,
                dep_job_ids=[validate_job] if validate_job else None,
                fill_missing=True,
                fill_scope_libraries=[
                    int(row["library"].removeprefix("lib"))
                    for row in incomplete_rows])
            generated.append((
                "IDENTITY_FINAL_EVIDENCE", "selected_libraries",
                final_evidence_script))
            final_evidence_job = (
                submit_job(final_evidence_script) if args.submit else None)
            if final_evidence_job:
                print(
                    "  IDENTITY_FINAL_EVIDENCE all selected libraries: job "
                    f"{final_evidence_job}")
        print()

    # The planner submits its evidence tail dynamically; its own completion is
    # not a dependency on final publication. Carry downstream work to that tail.
    args._identity_followup_mt = bool(
        {"IDENTITY_RECONCILIATION", "IDENTITY_RECONCILE_ONLY"} & stages and
        {"MT_FUSION", "MT_POPULATION"} & stages)
    args._identity_followup_mt_fusion = "MT_FUSION" in stages
    args._identity_followup_mt_population = "MT_POPULATION" in stages
    args._identity_followup_mt_libraries = list(mt_analysis_libs)
    args._identity_followup_mt_ambient_jobs = {
        str(lib_num): get_mt_rna_ambient_job_id(lib_num, args, contam_job_ids)
        for lib_num in mt_analysis_libs if args.mt_rna_ambient_condition}
    if args._identity_followup_mt:
        print("Mitochondrial jobs will be submitted after final identity assessment.")

    # ---- Stage 9 IDENTITY_RECONCILIATION: canonical identity framework ----
    if "IDENTITY_RECONCILIATION" in stages:
        print("--- Stage 9 IDENTITY_RECONCILIATION: preliminary reconciliation -> frozen candidate axis + ambient evidence -> canonical finalization ---")
        # Refresh the small workbook-derived metadata so corrections propagate;
        # the job separately reuses the expensive unchanged panel comparison.
        metadata_script = generate_identity_metadata_script(lib_nums, args)
        generated.append((
            "IDENTITY_METADATA", "selected_libraries", metadata_script))
        if args.submit:
            identity_metadata_job_id = submit_job(metadata_script)
            print(f"  IDENTITY_METADATA: job {identity_metadata_job_id}")

        identity_atac_audit_jobs = {}
        if args.identity_evidence_mode == "rna-atac":
            prepare_deps = {
                lib: [identity_metadata_job_id, demux_job_ids.get(lib)]
                for lib in lib_nums}
            identity_atac_demux_jobs = schedule_identity_atac_phase(
                lib_nums, args, "demux", prepare_deps, generated)
            identity_atac_audit_jobs = schedule_identity_atac_phase(
                lib_nums, args, "audit",
                {lib: [identity_atac_demux_jobs.get(lib)] for lib in lib_nums}, generated)
            identity_atac_evidence_jobs = schedule_identity_atac_phase(
                lib_nums, args, "evidence", prepare_deps, generated)

        # Candidate construction is independent by library once the shared
        # metadata contract exists.  Each candidate job depends only on shared
        # prerequisites plus that library's own POSTHOC job (when POSTHOC is
        # being regenerated in this invocation).  This removes the previous
        # all-library candidate barrier before nuclear/MT scoring.
        for lib_num in lib_nums:
            candidate_deps = []
            if identity_atac_audit_jobs.get(lib_num):
                candidate_deps.append(identity_atac_audit_jobs[lib_num])
            if demux_job_ids.get(lib_num):
                candidate_deps.append(demux_job_ids[lib_num])
            if identity_metadata_job_id:
                candidate_deps.append(identity_metadata_job_id)
            if ploidy_nn_job_id:
                candidate_deps.append(ploidy_nn_job_id)
            if posthoc_job_ids.get(lib_num):
                candidate_deps.append(posthoc_job_ids[lib_num])

            candidate_script = generate_identity_candidates_script(
                lib_num, args, dep_job_ids=candidate_deps)
            generated.append((
                "IDENTITY_CANDIDATES", f"lib{lib_num}", candidate_script))
            if args.submit:
                jid = submit_job(candidate_script)
                identity_candidates_job_ids[lib_num] = jid
                print(f"  lib{lib_num}: identity candidates job {jid}")

        candidate_aggregate_script = generate_identity_candidates_aggregate_script(
            lib_nums, args,
            dep_job_ids=list(identity_candidates_job_ids.values())
            if args.submit else None)
        generated.append((
            "IDENTITY_CANDIDATES_AGGREGATE", "selected_libraries",
            candidate_aggregate_script))
        if args.submit:
            identity_candidates_aggregate_job_id = submit_job(
                candidate_aggregate_script)
            print(
                f"  IDENTITY_CANDIDATES_AGGREGATE: job "
                f"{identity_candidates_aggregate_job_id}")

        primary_jobs = {}
        fallback_scripts = {}
        for lib_num in lib_nums:
            primary_prefix = get_contam_prefix(lib_num, AMBIENT_PLOT_DEFAULT_CONDITION, "demux")
            primary_key = (AMBIENT_PLOT_DEFAULT_CONDITION, "demux", lib_num)
            if primary_key in contam_generated_keys:
                # Dry runs already emitted the primary script, but have no Slurm ID.
                primary_jobs[lib_num] = contam_job_ids.get(primary_key)
            elif args.force or lib_num in planned_demux_libraries or not selected_ambient_outputs_current(primary_prefix):
                fallback_scripts[lib_num] = generate_contam_script(
                    lib_num, COND_BY_ABBREV[AMBIENT_PLOT_DEFAULT_CONDITION],
                    force=True, assignment_source="demux")

        rna_fit_jobs = orchestrator_jobs.schedule_identity_rna_fits(
            lib_nums, args, identity_candidates_job_ids, primary_jobs, generated, fallback_scripts)
        atac_fit_deps_by_library = {}
        for lib_num in lib_nums:
            candidate_job_id = identity_candidates_job_ids.get(lib_num)
            deps = [candidate_job_id] if candidate_job_id else []
            rna_fit_job = rna_fit_jobs[lib_num]
            nuclear_script = generate_identity_nuclear_script(
                lib_num, args, dep_job_ids=deps + ([rna_fit_job] if rna_fit_job else []))
            mt_identity_script = generate_identity_mt_script(
                lib_num, args, dep_job_ids=deps)
            generated.append((
                "NUCLEAR_IDENTITY_SCORE", f"lib{lib_num}", nuclear_script))
            generated.append((
                "MT_IDENTITY_SCORE", f"lib{lib_num}", mt_identity_script))
            lib_score_jobs = [rna_fit_job] if rna_fit_job else []
            if args.submit:
                lib_score_jobs.append(submit_job(nuclear_script))
                lib_score_jobs.append(submit_job(mt_identity_script))
            if args.identity_evidence_mode == "rna-atac":
                atac_fit_deps_by_library[lib_num] = deps + [
                    identity_atac_evidence_jobs.get(lib_num)]
            if args.submit:
                identity_score_job_ids[lib_num] = [
                    j for j in lib_score_jobs if j]

        if args.identity_evidence_mode == "rna-atac":
            atac_fit_jobs = schedule_identity_atac_phase(
                lib_nums, args, "fit", atac_fit_deps_by_library, generated)
            if args.submit:
                for lib_num, job in atac_fit_jobs.items():
                    identity_score_job_ids[lib_num].append(job)
        if args.submit:
            for lib_num in lib_nums:
                print(
                    f"  lib{lib_num}: identity score jobs "
                    + ",".join(identity_score_job_ids[lib_num]))

        all_score_jobs = [
            j for jobs in identity_score_job_ids.values() for j in jobs]
        reconcile_deps = list(all_score_jobs)
        if identity_candidates_aggregate_job_id:
            reconcile_deps.append(identity_candidates_aggregate_job_id)
        reconcile_script = generate_identity_reconcile_script(
            lib_nums, args, dep_job_ids=reconcile_deps, scores_generated=True)
        generated.append((
            "IDENTITY_RECONCILE", "selected_libraries", reconcile_script))
        if args.submit:
            identity_reconcile_job_id = submit_job(reconcile_script)
            print(f"  IDENTITY_RECONCILE: job {identity_reconcile_job_id}")
        validate_script = generate_identity_validate_script(
            lib_nums, args,
            dep_job_ids=[identity_reconcile_job_id]
            if identity_reconcile_job_id else None)
        generated.append((
            "IDENTITY_VALIDATE", "selected_libraries", validate_script))
        if args.submit:
            identity_validate_job_id = submit_job(validate_script)
            print(f"  IDENTITY_VALIDATE: job {identity_validate_job_id}")

        final_evidence_script = generate_identity_final_evidence_planner_script(
            lib_nums, args,
            dep_job_ids=[identity_validate_job_id]
            if identity_validate_job_id else None)
        generated.append((
            "IDENTITY_FINAL_EVIDENCE", "selected_libraries",
            final_evidence_script))
        if args.submit:
            identity_final_evidence_job_id = submit_job(final_evidence_script)
            print(
                "  IDENTITY_FINAL_EVIDENCE (event-aware continuation): job "
                f"{identity_final_evidence_job_id}")
        print()

    # ---- Stage 9a IDENTITY_FINAL_EVIDENCE: resume validated evidence tail ----
    if ("IDENTITY_FINAL_EVIDENCE" in stages and
            "IDENTITY_RECONCILE_ONLY" not in stages):
        print("--- Stage 9a IDENTITY_FINAL_EVIDENCE: reuse validated reconciliation -> complete evidence and canonical finalization ---")
        from identity_release_receipts import require_validated_decisions
        require_validated_decisions(args.identity_reconciliation_root, lib_nums,args.identity_evidence_mode,require_mt=getattr(args,"identity_require_mt",False))
        final_evidence_script = generate_identity_final_evidence_planner_script(
            lib_nums, args)
        generated.append((
            "IDENTITY_FINAL_EVIDENCE", "selected_libraries",
            final_evidence_script))
        if args.submit:
            identity_final_evidence_job_id = submit_job(final_evidence_script)
            orchestrator_jobs.record_identity_recovery(args, identity_final_evidence_job_id,
                [("IDENTITY_FINAL_EVIDENCE", identity_final_evidence_job_id, final_evidence_script)])
            print(
                "  IDENTITY_FINAL_EVIDENCE (event-aware continuation): job "
                f"{identity_final_evidence_job_id}")
        print()

    # ---- Stage 9b IDENTITY_FINAL_EVIDENCE_ONLY: subset-only aggregation ----
    if "IDENTITY_FINAL_EVIDENCE_ONLY" in stages:
        print("--- Stage 9b IDENTITY_FINAL_EVIDENCE_ONLY: reuse completed evidence -> selected-library aggregates and finalization ---")
        from identity_release_receipts import require_validated_decisions
        require_validated_decisions(args.identity_reconciliation_root, lib_nums,args.identity_evidence_mode,require_mt=getattr(args,"identity_require_mt",False))
        final_evidence_script = generate_identity_final_evidence_planner_script(
            lib_nums, args, reuse_only=True)
        generated.append((
            "IDENTITY_FINAL_EVIDENCE_ONLY", "selected_libraries",
            final_evidence_script))
        if args.submit:
            identity_final_evidence_job_id = submit_job(final_evidence_script)
            orchestrator_jobs.record_identity_recovery(args, identity_final_evidence_job_id,
                [("IDENTITY_FINAL_EVIDENCE", identity_final_evidence_job_id, final_evidence_script)])
            print(
                "  IDENTITY_FINAL_EVIDENCE_ONLY (reuse-only continuation): job "
                f"{identity_final_evidence_job_id}")
        print()

    # ---- Stage 9c IDENTITY_FINALIZE_ONLY: completed evidence -> finalizer ----
    if "IDENTITY_FINALIZE_ONLY" in stages:
        print("--- Stage 9c IDENTITY_FINALIZE_ONLY: completed evidence -> canonical finalization only ---")
        require_final_checkpoint(lib_nums,args)
        finalizer_script = generate_identity_finalize_script(
            lib_nums, args, dep_job_ids=None, checkpoint_only=True)
        generated.append((
            "IDENTITY_FINALIZE", "selected_libraries", finalizer_script))
        if args.submit:
            finalizer_job_id = submit_job(finalizer_script)
            print(f"  IDENTITY_FINALIZE: job {finalizer_job_id}")
        else:
            finalizer_job_id = None
        from copy import copy
        assessment_args = copy(args)
        assessment_args._fixed_evidence_scope = True
        schedule_identity_assessment(lib_nums, assessment_args, [finalizer_job_id], generated)
        print()

    # ---- Stage 9d IDENTITY_RECONCILE_ONLY: reuse existing evidence ----
    if "IDENTITY_RECONCILE_ONLY" in stages:
        include_final_evidence = "IDENTITY_FINAL_EVIDENCE" in stages or args._identity_followup_mt
        tail = " -> final evidence and finalization" if include_final_evidence else ""
        print("--- IDENTITY_RECONCILE_ONLY: existing evidence -> decisions -> validation" + tail + " ---")
        recovery_jobs = orchestrator_jobs.schedule_identity_reconciliation_recovery(
            lib_nums, args, generated, include_final_evidence)
        identity_reconcile_job_id = recovery_jobs["IDENTITY_RECONCILE"]
        identity_validate_job_id = recovery_jobs["IDENTITY_VALIDATE"]
        identity_final_evidence_job_id = recovery_jobs.get("IDENTITY_FINAL_EVIDENCE")
        print()

    # ---- Stage 9 MT_FUSION: per-cell mitochondrial ratios ----
    if "MT_FUSION" in stages and not args._identity_followup_mt:
        print("--- Stage 9 MT_FUSION: per-cell mitochondrial ratios ---")
        for lib_num in mt_nonapplicable_libs:
            print(
                f"  lib{lib_num}: no rows in frozen MT ratio site manifest; "
                "skipping MT_FUSION as not applicable")
        for lib_num in mt_analysis_libs:
            mt_reconciliation_refresh = (
                args.mt_assignment_source in ("auto", "reconciled") and
                identity_validate_job_id is not None)
            mt_ambient_job_id = None
            if args.mt_rna_ambient_condition:
                mt_ambient_job_id = get_mt_rna_ambient_job_id(
                    lib_num, args, contam_job_ids)
            mt_ambient_refresh = mt_ambient_job_id is not None
            if (mt_outputs_complete(lib_num, args) and
                    not args.force and not mt_reconciliation_refresh and
                    not mt_ambient_refresh):
                print(f"  ✅ lib{lib_num}: MT_FUSION outputs exist, skipping")
                continue

            deps = []
            if mt_reconciliation_refresh:
                deps.append(identity_validate_job_id)
            if mt_ambient_refresh:
                deps.append(mt_ambient_job_id)
            if not deps:
                for jid in (
                    hybrid_job_ids.get(lib_num),
                    unexpected_component_nn_job_ids.get(lib_num),
                    posthoc_summary_job_ids.get(lib_num),
                    posthoc_job_ids.get(lib_num),
                    tetra_refine_job_ids.get(lib_num),
                    demux_job_ids.get(lib_num),
                ):
                    if jid:
                        deps.append(jid)
                        break

            script_path = generate_mt_fusion_script(
                lib_num, dep_job_ids=deps,
                force=(args.force or mt_reconciliation_refresh or
                       mt_ambient_refresh), args=args, prefer_future_refined=mt_reconciliation_refresh)
            generated.append(("MT_FUSION", f"lib{lib_num}", script_path))
            mt_fusion_changed = True
            print(f"  Generated: lib{lib_num}")
            if args.submit:
                jid = submit_job(script_path)
                if jid:
                    mt_fusion_job_ids[lib_num] = jid
                    print(f"  ✅ lib{lib_num}: job {jid}")
        print()

    # ---- Stage 10 MT_POPULATION: optional metadata-driven population structure ----
    if "MT_POPULATION" in stages and not args._identity_followup_mt:
        print("--- Stage 10 MT_POPULATION: mitochondrial population structure ---")
        if not mt_analysis_libs:
            print("  No selected libraries have rows in the frozen MT ratio site manifest; skipping MT_POPULATION")
        else:
            population_deps = list(mt_fusion_job_ids.values())
            if identity_validate_job_id:
                population_deps.append(identity_validate_job_id)
            args._mt_new_release_planned = identity_validate_job_id is not None
            population_script = generate_mt_population_script(
                mt_analysis_libs,
                dep_job_ids=population_deps if args.submit else None,
                force=(args.force or mt_fusion_changed or
                       identity_validate_job_id is not None),
                args=args)
            generated.append(("MT_POPULATION", "selected_libraries", population_script))
            print(
                "  Generated: mitochondrial population-structure job over "
                f"{len(mt_analysis_libs)} manifest-applicable libraries")
            if args.submit:
                jid = submit_job(population_script)
                print(f"  ✅ MT population: job {jid}")
        print()

    if "DROPLET_EVIDENCE" in stages:
        print("The final evidence continuation schedules a separate droplet evidence report after each library's assessment.")
        if not args.submit:
            orchestrator_jobs.schedule_droplet_evidence(lib_nums, args, generated=generated)

    # Reconciliation and its assessment can submit new descendants. Their final
    # worker owns PLOTS, including when a requested scientific stage reuses all inputs.
    delegated_plots = ({"IDENTITY_RECONCILIATION", "IDENTITY_FINAL_EVIDENCE", "IDENTITY_FINAL_EVIDENCE_ONLY",
                        "IDENTITY_FINALIZE_ONLY", IDENTITY_FILL_MISSING_STAGE} & stages
                       or args._identity_followup_mt)
    if not delegated_plots and stages - {"CLEANUP_RESULTS", IDENTITY_READINESS_STAGE}:
        _schedule_plots(args, lib_nums, args._plot_parent_jobs)
        generated.append(("PLOTS", "selected_libraries", None))
    # ---- Summary ----
    print("=" * 72)
    print("SUMMARY")
    stage_counts = {}
    for stage, label, _ in generated:
        stage_counts[stage] = stage_counts.get(stage, 0) + 1

    for stage in ["CLEANUP_RESULTS", "VCF_DAEMON_HOLDER", "CONDF", "DEMUX", "VCF_DAEMON_CLEANUP", "EMPTY_DROPS", "CONTAM", "CONTAM_REPAIR", "GEX_AUTO_CLUSTERS", "GEX_AMBIENT", "GEX_AMBIENT_SUMMARY", "AMBIENT_VALIDATE_PROFILE", "AMBIENT_VALIDATE_FIXED", "AMBIENT_VALIDATE", "AMBIENT_SWAP_PROFILE", "AMBIENT_SWAP_ARMS", "AMBIENT_SWAP_TEST", "PLOIDY_NN", "TETRA_REFINE", "POSTHOC", "POSTHOC_AGG", "RNA_AUDIT_REPAIR", "POSTHOC_SUMMARY", "POSTHOC_SUMMARY_AGG", "UNEXPECTED_COMPONENT_NN", "UNEXPECTED_COMPONENT_NN_AGG", "HYBRID", "IDENTITY_METADATA", "ATAC_IDENTITY_DEMUX", "ATAC_IDENTITY_AUDIT", "ATAC_IDENTITY_EVIDENCE", "IDENTITY_CANDIDATES", "IDENTITY_CANDIDATES_FILL", "IDENTITY_CANDIDATES_AGGREGATE", "IDENTITY_AMBIENT_PRIMARY", "RNA_IDENTITY_AMBIENT", "NUCLEAR_IDENTITY_SCORE", "NUCLEAR_IDENTITY_SCORE_FILL", "MT_IDENTITY_SCORE", "MT_IDENTITY_SCORE_FILL", "ATAC_IDENTITY_SCORE", "IDENTITY_RECONCILE", "IDENTITY_VALIDATE", "IDENTITY_FINAL_EVIDENCE", "IDENTITY_FINAL_EVIDENCE_ONLY", "IDENTITY_FINALIZE", "IDENTITY_ASSESSMENT", "IDENTITY_ASSESSMENT_AGGREGATE", "DROPLET_EVIDENCE", "DROPLET_EVIDENCE_COHORT", "MT_FUSION", "MT_POPULATION", "PLOTS"]:
        if stage in stage_counts:
            script_label = (
                "script" if stage_counts[stage] == 1 else "scripts")
            print(
                f"  {stage}: {stage_counts[stage]} {script_label} generated")

    total_label = "script" if len(generated) == 1 else "scripts"
    print(f"  Total: {len(generated)} {total_label}")

    if IDENTITY_READINESS_STAGE in stages:
        print("  Readiness audit complete; no jobs are submitted by this stage.")
    elif args.submit:
        # Count generated/submitted scripts by stage. Dependency-held jobs are
        # still valid submissions. This is a bookkeeping summary only; sbatch
        # job IDs printed above remain the source of truth.
        n_submitted = sum(1 for _, _, _ in generated)
        job_label = "batch submission" if n_submitted == 1 else "batch submissions"
        print(f"  Submitted: {n_submitted} {job_label}")
        print(f"  Monitor with: squeue -u $USER")
    else:
        print(f"  Dry run complete. Re-run with --submit to launch jobs.")

    print(f"  Scripts in: {get_script_dir()}/")
    print(f"  Logs in: {get_log_dir()}/")
    print("=" * 72)


# =============================================================================
# CLI
# =============================================================================

def parse_atac_demux_mask(value):
    """Parse a decimal or base-prefixed BAM flag mask."""
    text = str(value).strip()
    if not re.fullmatch(
            r"(?:0[xX][0-9a-fA-F]+|0[oO][0-7]+|0[bB][01]+|[0-9]+)",
            text):
        raise argparse.ArgumentTypeError(
            "must be a decimal or base-prefixed integer in [0,0xFFFF]")
    parsed = int(text, 0)
    if not 0 <= parsed <= 0xFFFF:
        raise argparse.ArgumentTypeError("must be in [0,0xFFFF]")
    return parsed


# =============================================================================
# Bounded nuclear allele-specific ATAC pilot
# =============================================================================

ASATAC_STAGES = frozenset({"ASATAC", "ASATAC_EXTRACT", "ASATAC_REDUCE",
                           "ASATAC_FIT", "ASATAC_CORRESPONDENCE", "ASATAC_COHORT"})
ASATAC_OUTPUT_ROOT = os.path.join(PROJECT_ROOT, "ATAC", "ASATAC")
ASATAC_DARNU_WORKER = _project_default('ASATAC_DARNU_WORKER')


_ASATAC_BACKEND = None


def _load_asatac_backend(directory=None):
    """Load the optional external workflow only when an ASATAC route is used."""
    import importlib.util
    global _ASATAC_BACKEND
    if directory is None and _ASATAC_BACKEND is not None:
        return _ASATAC_BACKEND
    selected = directory if directory is not None else os.environ.get('ASATAC_BIN')
    if selected is not None and not str(selected).strip():
        raise ValueError('ASATAC_BIN/--asatac-bin must name a nonempty directory')
    candidates = ([Path(selected).expanduser().resolve()] if selected is not None else [
        Path('/nvme/software/packages/asatac/dev/bin'),
        Path(__file__).resolve().parents[2] / 'asatac' / 'scripts',
    ])
    path = next((directory / 'orchestrate_asatac.py' for directory in candidates
                 if (directory / 'orchestrate_asatac.py').is_file()), None)
    if path is None:
        raise ValueError('ASATAC is installed separately. Set --asatac-bin or ASATAC_BIN '
                         'to its scripts/bin directory; searched: ' + ', '.join(map(str, candidates)))
    if _ASATAC_BACKEND is not None and Path(_ASATAC_BACKEND.__file__).resolve() == path.resolve():
        return _ASATAC_BACKEND
    name = '_cellbouncer_external_asatac'
    spec = importlib.util.spec_from_file_location(name, path)
    backend = importlib.util.module_from_spec(spec)
    previous = sys.modules.get(name)
    sys.modules[name] = backend
    try:
        spec.loader.exec_module(backend)
        if getattr(backend, 'ASATAC_BACKEND_API', None) != 1:
            raise ValueError(f'Unsupported ASATAC backend interface: {path}')
        backend.bind_context(sys.modules[__name__])
    except BaseException:
        if previous is None:
            sys.modules.pop(name, None)
        else:
            sys.modules[name] = previous
        raise
    _ASATAC_BACKEND = backend
    return backend


def _asatac_file(value, label):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_file(value, label)


def _asatac_table(path, columns):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_table(path, columns)


def _asatac_h5ad(path):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_h5ad(path)


def _asatac_reduced(path):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_reduced(path)


def _asatac_extracted(path):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_extracted(path)


def _asatac_inferred(root):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_inferred(root)


def _asatac_resources(config, stage):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_resources(config, stage)


def _asatac_script(root, config, stage, commands, imports='', dependencies=(), array=None, native=None, hal=False, hal_stats=False, script_name=None, dependency_kind='afterok'):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_script(root, config, stage, commands, imports, dependencies, array, native, hal, hal_stats, script_name, dependency_kind)


def _asatac_submit(script, root, submit):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_submit(script, root, submit)


def _asatac_diagnostic_job(root, config, stage, label, reporter, job_id, outputs):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend()._asatac_diagnostic_job(root, config, stage, label, reporter, job_id, outputs)


def asatac_submit_fit(spec_path):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend().asatac_submit_fit(spec_path)


def run_asatac(args, stages):
    """Compatibility entry for the separately installed ASATAC workflow."""
    return _load_asatac_backend(getattr(args, "asatac_bin", None)).run_asatac(args, stages)


def _full_reconciliation_options(parser):
    """Apply explicit production choices through the ordinary argument parser."""
    directory = _FULL_RECONCILIATION_DIR
    def parse():
        args = parser.parse_args()
        if args.interindividual_panel and not INTERINDIVIDUAL_PANEL:
            parser.error("spell --interindividual-panel in full and select its run profile")
        if INTERINDIVIDUAL_PANEL:
            for key in ("interindividual_panel", "atac_panel", "atac_demux_main_vcf"):
                value = getattr(args, key)
                if not value or str(Path(value).resolve()) != INTERINDIVIDUAL_PANEL:
                    parser.error(f"--{key.replace('_', '-')} disagrees with the frozen RNA and ATAC SNP union")
        return args

    if directory is None:
        args = parse()
        if args.full_reconciliation_run is not None:
            parser.error('spell --full-reconciliation-run in full to select its profile')
        return args
    output = directory / 'analysis'
    project = Path(PROJECT_ROOT)
    atac = project / 'ATAC' / 'mapping_output'
    # The parser still processes explicit CLI arguments after these defaults.
    # Co-dependent defaults use the selected RNA mapping root for both assays.
    parser.set_defaults(
        submit=False, full_reconciliation_run=str(directory), libraries=['1-40'],
        stage=','.join(_FULL_RECONCILIATION_STAGES), condition_set='focused', conditions=None,
        analysis_output_root=str(output), figure_root=str(output / 'figures'),
        identity_reconciliation_root=str(output / 'aggregate_library_analysis' / 'identity_reconciliation'),
        atac_refresh_output_root=str(output / 'atac_refresh'), atac_demux_atac_root=str(atac),
        identity_atac_root=str(atac),
        identity_atac_bam_template=str(atac / (ATAC_LIB_PREFIX + '{lib}') / 'atac.bam'),
        atac_demux_rna_barcode_root=None,
        ploidy_nn_weights=str(project / 'ProjectWorkFolder/ploidy_classifier/ploidy_nn_weights.pt'),
        expected_pool_metadata=str(project / 'Misc_Metadata/pool_combinations.tsv'),
        identity_evidence_mode='rna-atac', identity_require_mt=True,
        manage_vcf_daemons=True, time='7-00:00:00', atac_refresh_time='7-00:00:00',
    )
    args = parse()
    args.full_reconciliation_run = str(directory)
    args.run_parameters = RUN_PARAMETERS_PATH
    args.atac_demux_rna_barcode_root = args.atac_demux_rna_barcode_root or args.mapping_input_root
    try:
        conflicting = ('skip_demux', 'identity_reconcile_only', 'diagnose_only',
                       'with_hybrid', 'with_mt_fusion', 'with_mt_population')
        for name in conflicting:
            if getattr(args, name):
                raise ValueError(f'--{name.replace("_", "-")} changes the selected full reconciliation graph')
        selected_stages = {s.strip().upper() for s in args.stage.split(',')}
        if "AMBIENT_PLOTS" in selected_stages:
            selected_stages.discard("AMBIENT_PLOTS")
            selected_stages.add("PLOTS")
        if (parse_library_range(args.libraries) != list(range(1, 41))
                or selected_stages != set(_FULL_RECONCILIATION_STAGES)
                or args.condition_set != 'focused' or args.conditions
                or args.identity_pilot or args.lib19_full_test
                or args.identity_evidence_mode != 'rna-atac' or not args.manage_vcf_daemons
                or not args.identity_require_mt):
            raise ValueError('the full reconciliation run requires its complete 40-library focused RNA+ATAC graph, MT and managed VCF daemons')
        if Path(args.analysis_output_root).resolve() != output:
            raise ValueError(f'--analysis-output-root for this run must be {output}')
        for mapping in (PRODUCTION_MAPPING_ROOT, atac):
            if _path_contains(mapping, directory) or _path_contains(directory, mapping):
                raise ValueError(f'the run directory must be separate from mapped inputs: {mapping}')
        if (_path_contains(args.mapping_input_root, directory)
                or _path_contains(output, args.mapping_input_root)
                or _path_contains(args.mapping_input_root, output)):
            raise ValueError('the private profile and analysis outputs must be outside the selected mapping inputs')
        _publish_full_run_profile(RUN_PARAMETERS_PATH, _RUN_PARAMETERS)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    return args


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Orchestrate the production tetraploid CellBouncer workflow.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  orchestrate_tetraploid_swap.py --libraries 13
  orchestrate_tetraploid_swap.py --diagnose-only
  orchestrate_tetraploid_swap.py --libraries 1-40 --stage CONTAM --submit
  orchestrate_tetraploid_swap.py --libraries 1-40 --stage PLOTS --submit
  orchestrate_tetraploid_swap.py --libraries 19 --stage CONTAM,AMBIENT_PLOTS --contam-assignment-source reconciliation-four-arm --submit
  orchestrate_tetraploid_swap.py --libraries 1-40 --stage AMBIENT_VALIDATE --submit
  orchestrate_tetraploid_swap.py --libraries 1-40 --stage AMBIENT_SWAP_TEST --submit
  orchestrate_tetraploid_swap.py --libraries 19 --stage GEX_AMBIENT --condition-set ck-minimal
  orchestrate_tetraploid_swap.py --stage CLEANUP_RESULTS --submit
  orchestrate_tetraploid_swap.py --condition-set ck-minimal --stage CONTAM,AMBIENT_PLOTS --submit
  orchestrate_tetraploid_swap.py --condition-set all --stage CONTAM --submit
  orchestrate_tetraploid_swap.py --stage DEMUX --libraries 1 2 --submit
  orchestrate_tetraploid_swap.py --stage ATAC_DEMUX --libraries 7 19 --atac-demux-main-vcf /absolute/panel.bcf --submit
  orchestrate_tetraploid_swap.py --stage ASATAC --asatac-config /absolute/pilot.json --submit
  orchestrate_tetraploid_swap.py --stage ASATAC_CORRESPONDENCE --asatac-config /absolute/pilot.json --submit
  orchestrate_tetraploid_swap.py --stage JOINT_DOUBLET --libraries 1-40 --submit
  orchestrate_tetraploid_swap.py --stage JOINT_DOUBLET --libraries 1-40 --joint-doublet-action STATUS --joint-doublet-rna-score-job-id 95999 --joint-doublet-atac-score-job-id 96000
  orchestrate_tetraploid_swap.py --stage JOINT_DOUBLET --libraries 1-40 --joint-doublet-action PARTIAL_GATHER --joint-doublet-rna-score-job-id 95999 --joint-doublet-atac-score-job-id 96000 --submit
  orchestrate_tetraploid_swap.py --stage JOINT_DOUBLET --libraries 1-40 --joint-doublet-action ANALYZE --joint-doublet-partial-output-root /absolute/completed_gather --submit
  orchestrate_tetraploid_swap.py --libraries 1-40 --mapping-input-root /absolute/new/mapping_output --analysis-output-root /absolute/new/analysis --stage CONDF,DEMUX,EMPTY_DROPS,CONTAM,TETRA_REFINE,POSTHOC,IDENTITY_RECONCILIATION --submit
  orchestrate_tetraploid_swap.py --stage MT_FUSION --libraries 19 --submit
  orchestrate_tetraploid_swap.py --stage IDENTITY_SCORE --libraries 1-40 --submit
  orchestrate_tetraploid_swap.py --stage IDENTITY_SCORE_AGGREGATE_ONLY --libraries 19 --identity-score-output-root /path/to/new_v6_1_summary --submit
  orchestrate_tetraploid_swap.py --stage IDENTITY_CANDIDATE_AXIS --libraries 1 8 19 --identity-candidate-axis-output-root /absolute/candidate_axis_round2 --submit
  orchestrate_tetraploid_swap.py --stage IDENTITY_CANDIDATE_AXIS --libraries 19 --identity-candidate-axis-event-id EVENT --identity-candidate-axis-proposal C40210+H27322 --identity-candidate-axis-output-root /absolute/candidate_axis_targeted --submit
  orchestrate_tetraploid_swap.py --stage IDENTITY_RECONCILIATION_READINESS --libraries 1-40 --identity-reconciliation-root /absolute/identity_run
  orchestrate_tetraploid_swap.py --stage IDENTITY_RECONCILIATION_FILL_MISSING --libraries 1-40 --identity-reconciliation-root /absolute/identity_run --submit
  orchestrate_tetraploid_swap.py --stage IDENTITY_FINAL_EVIDENCE --libraries 7 11 12 19 36 --identity-reconciliation-root /absolute/identity_run --submit
  orchestrate_tetraploid_swap.py --stage IDENTITY_RECONCILE_ONLY,IDENTITY_FINAL_EVIDENCE --libraries 7 12 19 --identity-reconciliation-root /absolute/identity_run --submit
  orchestrate_tetraploid_swap.py --stage IDENTITY_FINAL_EVIDENCE_ONLY --libraries 1-37 39 --identity-reconciliation-root /absolute/identity_run --submit
  orchestrate_tetraploid_swap.py --stage IDENTITY_FINALIZE_ONLY --libraries 1-37 39 --identity-reconciliation-root /absolute/identity_run --submit
  orchestrate_tetraploid_swap.py --stage MT_FUSION --libraries 19 --mt-rna-ambient-condition IND_CK_RF_SX0_GATED_RFREE_PFIT --submit

Stages (run in order):
  CLEANUP_RESULTS = standalone cleanup retaining newest completed generated results
  CONDF       = .condf generation (3 jobs total, library-independent)
  DEMUX       = demux (1 job per library; managed VCF holders coexist by reservation)
  ASATAC = bounded fragment extraction, shared peak reduction, native DArnu prepare/fit/report
  ASATAC_EXTRACT, ASATAC_REDUCE, ASATAC_FIT = independently selectable pilot recovery stages
  ASATAC_COHORT = validate completed per-library counts and prepare a joint model input
  ASATAC_CORRESPONDENCE = optional independent AncV1 block correspondence annotation
  ATAC_DEMUX  = selected-library ATAC-primary workers using a configured BCF directly
  JOINT_DOUBLET = full joint scoring plus orchestrator-managed STATUS, TRIM, paired PARTIAL_GATHER, and post-gather ANALYZE actions
  EMPTY_DROPS = empty drops ambient profile (1 job per library)
  CONTAM      = contamination estimation (1 job per condition x library)
  GEX_AMBIENT = infer ambient gene profiles with RNA-Leiden, H5AD-column, or manual clusters
  PLOTS = regenerate figures from saved outputs for the selected libraries, then archive fresh images
  AMBIENT_PLOTS = historical plotting request, also publish the descriptive ambient tables
  AMBIENT_VALIDATE = fixed-profile original-vs-reconciled assignment validation
  AMBIENT_SWAP_TEST = auto-discovered fixed and joint-profile swap test; figures by identity_reconciliation_figures.py
  PLOIDY_NN   = optional NN ploidy inference for homotypic/tetraploid evidence
  TETRA_REFINE= optional biological assignment refinement using expected lines and NN calls
  POSTHOC     = tetra_score_calls + swap audit from demux/refined outputs
  POSTHOC_SUMMARY = refresh swap-audit verdicts from existing POSTHOC outputs only
  UNEXPECTED_COMPONENT_NN = join supported unexpected-component cells to existing NN P(tet) calls
  HYBRID      = post-hoc reconciliation over independent native outputs
  IDENTITY_OCCUPANCY_AUDIT = report the occupancy and culture-origin evidence recorded by reconciliation; run alone on existing decisions
  DROPLET_EVIDENCE = per-library donor mixture reports and cohort summary. Run alone on completed evidence or with the RNA+ATAC final-evidence continuation.
  DROPLET_EVIDENCE_COHORT = collect existing droplet reports after selected-library recovery
  IDENTITY_ASSESSMENT = resume every-cell Brier assessment from the published final identity checkpoint; optionally include DROPLET_EVIDENCE
  IDENTITY_ASSESSMENT_AGGREGATE_ONLY = reuse every-cell assay scores and refresh final tables
  IDENTITY_SCORE / IDENTITY_SCORE_AGGREGATE_ONLY = compatibility aliases for the assessment stages
  IDENTITY_CANDIDATE_AXIS = standalone finalized-event fixed-pair geometric diagnostic
  IDENTITY_RECONCILIATION_READINESS = audit the all-library prerequisite/evidence/final-output contract
  IDENTITY_RECONCILIATION_FILL_MISSING = repair missing ambient/evidence and rebuild the complete selected-library ledger
  IDENTITY_RECONCILIATION = preliminary reconciliation, frozen axis/ambient evidence, and canonical finalization
  IDENTITY_FINAL_EVIDENCE = resume the evidence/finalization tail; combine with IDENTITY_RECONCILE_ONLY to queue a fresh reconciliation and validation first
  IDENTITY_FINAL_EVIDENCE_ONLY = reuse completed evidence; rerun selected-library aggregates and finalization only
  IDENTITY_PLOIDY_REFRESH = use verified desktop scores or score the full-depth H5AD, then refresh the release (0–2 jobs)
  IDENTITY_RELEASE_REPLAY = preview or replay the complete published release with the current donor policy, then validate (0 or 1 job)
  IDENTITY_FINALIZE_ONLY = replay the canonical checkpoint and schedule its assessment tail
  IDENTITY_RECONCILE_ONLY = reuse existing identity evidence; rerun decisions + validation, then continue automatically when IDENTITY_FINAL_EVIDENCE is selected
  MT_FUSION   = per-cell mitochondrial ratio profiling; followed by MT_POPULATION unless --mt-ratios-only
  MT_POPULATION = population structure over MT profiles joined to reconciled-cell metadata

Conditions:
  Mode 1 (interindiv):   IND_BASE IND_LOO IND_AD IND_AD_LOO
                         IND_RF IND_RF_LOO IND_RA IND_RA_LOO
  Mode 1+SR legacy:      IND_AD_LOO_SR IND_RA_LOO_SR
  Legacy 2C comparators: LEGACY2C_CLASSIC LEGACY2C_TET_AWARE
  Mode 2 (species):      SP_BASE SP_LOO SP_AD SP_AD_LOO SP_RF SP_RF_LOO
  Mode 5 (species fixed): SP_FIXED_EMPTY
  Mode 3 (ind+WS):       IND_WS IND_WS_LOO IND_WS_AD_LOO IND_WS_RA_LOO
  CK factorial (16):     IND_CK IND_LOO_CK IND_AD_CK IND_AD_LOO_CK
                         IND_RF_CK IND_RF_LOO_CK IND_RA_CK IND_RA_LOO_CK
                         IND_WS_CK IND_WS_LOO_CK IND_WS_AD_CK IND_WS_AD_LOO_CK
                         IND_WS_RF_CK IND_WS_RF_LOO_CK IND_WS_RA_CK IND_WS_RA_LOO_CK
  CK gated validation:   IND_CK_RF_SX025_GATED_RFREE_PFIT
  Mode 4 (sp+WS):        SP_WS SP_WS_LOO SP_WS_AD_LOO
  Final CK additions:    IND_CK_RF_SX0_RFREE_PFIT
                         IND_CK_RF_SX0_GATED_RFREE_PFIT
                         IND_CK_RF_SX025_RFREE_PFIT
                         IND_CK_RF_SX050_RFREE_PFIT
                         IND_CK_RF_SX075_RFREE_PFIT
                         IND_CK_RF_SX1_RFREE_PFIT

Named condition sets:
  focused                 IND_CK_RF_SX0_GATED_RFREE_PFIT (default)
  all                     every historical and final condition
  real-library-comparison final CK roster plus essential historical controls
  ck-finalists            seven frozen CK finalists/components
  ck-rate                 SX0, SX0_GATED, SX025, SX025_GATED, SX1
  ck-profile              SX0, SX050, SX075, SX1
  ck-minimal              SX0, SX0_GATED, SX025_GATED
""")

    parser.add_argument("--libraries", nargs="+", default=_run_default('libraries'),
                        help="Library numbers or ranges (e.g., 1 2 8 or 1-40)")
    parser.add_argument("--time", default=SLURM_TIME,
                        help="SLURM time limit for generated jobs (default: 7-00:00:00)")
    parser.add_argument('--identity-pilot', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument("--replay-from-saved-receipt", metavar="SHA256",
                        help="Pin a published receipt and permit only its saved-evidence replay and final plots.")
    parser.add_argument("--donor-inventory-only", action="store_true",
                        help="Check actual nominations and saved comparisons on a compute node; stop before measuring or publishing.")
    parser.add_argument("--identity-assessment-cpus", type=int, default=_run_default('identity_assessment_cpus'))
    parser.add_argument("--identity-assessment-memory", default=_run_default('identity_assessment_memory'))
    parser.add_argument("--identity-assessment-memory-mb", type=int, default=_run_default('identity_assessment_memory_mb'),
                        help="Native all-cell working-memory budget in MiB")
    parser.add_argument("--identity-assessment-max-concurrent", type=int, default=_run_default('identity_assessment_max_concurrent'),
                        help="Deprecated and ignored. Slurm schedules ready assessment libraries.")
    parser.add_argument("--conditions", nargs="+", default=_run_default('conditions'),
                        help=("Explicit condition abbreviations to run. Overrides "
                              "--condition-set."))
    parser.add_argument(
        "--contam-assignment-source",
        choices=["demux", "reconciled", "both", IDENTITY_AMBIENT_SELECTOR],
        default=_run_default('contam_assignment_source'),
        help=("Assignments used by CONTAM, GEX_AMBIENT, and AMBIENT_PLOTS. AMBIENT_VALIDATE "
              "automatically uses the applied E/F comparison. demux preserves "
              "the historical output location; reconciled writes below each "
              "condition's reconciled/ folder; both enables the legacy paired "
              "comparison; reconciliation-four-arm runs the controlled A-D "
              "identity/ambient-roster experiment with frozen assignments."))
    parser.add_argument(
        "--reconciliation-candidate-set",
        choices=["applied", "exploratory"], default=_run_default('reconciliation_candidate_set'),
        help=("Candidate identities propagated into reconciliation-four-arm "
              "ambient rosters. applied is the production-safe default and "
              "admits only applied reconciliations/validated final receivers. "
              "exploratory additionally admits strong but unapplied alternative "
              "candidates and must not be interpreted as presence evidence. "
              "Default: applied."))
    parser.add_argument("--condition-set", choices=sorted(CONDITION_SETS),
                        default=DEFAULT_CONDITION_SET,
                        help=("Named condition roster. Default: focused. The full "
                              "historical registry remains available with all."))
    parser.add_argument("--stage", default=_run_default('stage'),
                        help=("Run comma-separated stages; use PLOTS alone to regenerate figures from saved outputs. "
                              "Use AMBIENT_VALIDATE for the "
                              "standard applied-assignment control; use "
                              "AMBIENT_SWAP_TEST for an automatically discovered proposed-"
                              "assignment test; use GEX_AMBIENT for genome-wide "
                              "ambient-expression profiles; use CLEANUP_RESULTS alone to retain "
                              "only the newest generated results across all stages"))
    parser.add_argument("--asatac-bin", default=os.environ.get("ASATAC_BIN"),
                        help="Directory containing the separately installed ASATAC workflow")
    parser.add_argument("--asatac-config", default=_run_default('asatac_config'), help="Selected ASATAC pilot input/config JSON; see run_asatac contract")
    parser.add_argument("--asatac-output-root", default=_run_default('asatac_output_root'), help="Override ASATAC output namespace")
    parser.add_argument("--_asatac-submit-fit", default=_run_default('_asatac_submit_fit'), help=argparse.SUPPRESS)
    parser.add_argument("--submit", action="store_true",
                        help="Actually submit jobs to SLURM (default is dry run)")
    parser.add_argument("--skip-demux", action="store_true",
                        help="Skip DEMUX stage; validate demux outputs at sbatch runtime")
    parser.add_argument("--force", action="store_true",
                        help="Ignore existing outputs, rerun every selected stage")
    parser.add_argument("--regenerate-condf", action="store_true",
                        help="Rebuild all central CONDF files and include the CONDF stage without forcing downstream stages")
    het_group = parser.add_mutually_exclusive_group()
    het_group.add_argument(
        "--with-het-vcf", action="store_true",
        help=("Explicitly enable HET diagnostics end-to-end: generate the HET "
              "CONDF, load its managed-daemon segment, and pass the HET panel "
              "to DEMUX. Disabled by default."))
    het_group.add_argument(
        "--skip-het-vcf", action="store_true",
        help=("Explicit-off compatibility spelling. HET diagnostics are already "
              "disabled by default."))
    parser.add_argument(
        "--resume-failed-demux-libraries", nargs="+", default=_run_default('resume_failed_demux_libraries'),
        metavar="LIBRARY",
        help=("Run one raw-only recovery recount for these libraries when the "
              "required filtered bundle is complete, preserving that bundle and retaining normal "
              "output-exists skipping for every other selected stage. Accepts "
              "the same values as --libraries, for example 1-12 19 27."))
    parser.add_argument(
        "--demux-threads", "--demux-filtered-threads",
        dest="demux_filtered_threads", type=int, default=_run_default('demux_filtered_threads'),
        help=("Worker threads for the fused filtered/raw dual-panel BAM traversal. "
              "Default: 80. Filtered count matrices are dense and shared; raw-only "
              "barcodes are sparse and lock-sharded "
              "and pileup evidence is streamed in bounded chunks, so worker "
              "count no longer multiplies the dominant memory structures. The "
              "older --demux-filtered-threads spelling remains an alias."))
    parser.add_argument(
        "--demux-thread-override", action="append", default=_run_default('demux_thread_override'),
        metavar="LIB:THREADS",
        help=("Override DEMUX workers for one selected library without slowing "
              "the rest, for example --demux-thread-override 19:64. Repeat for "
              "additional libraries."))
    parser.add_argument(
        "--individual-only-demux", action="store_true",
        help=("Run only the filtered-barcode interindividual DEMUX pass. "
              "Disables HET, species-panel work, the raw-barcode pass, pileup "
              "sidecars unless a selected identity stage requires them, and "
              "DEMUX CONDF symlinks while retaining the normal "
              "expected-lines restriction, selection audit, resources, daemon "
              "node placement, force/reuse behavior, and output-root layout."))
    refresh_group = parser.add_argument_group("final-generation ATAC_REFRESH")
    refresh_group.add_argument("--atac-refresh-output-root", default=_run_default('atac_refresh_output_root'),
                               help="Default: <atac-demux-output-root>/full_length_refresh_v2")
    refresh_group.add_argument("--atac-refresh-publish", action="store_true",
                               help="After successful all-40 validation, replace old orchestrator-owned ATAC and reconciliation products")
    refresh_group.add_argument("--atac-refresh-max-concurrent", type=int, default=_run_default('atac_refresh_max_concurrent'),
                               help="Deprecated and ignored. Slurm schedules ready ATAC libraries.")
    refresh_group.add_argument("--atac-refresh-demux-threads", type=int, default=_run_default('atac_refresh_demux_threads'))
    refresh_group.add_argument("--atac-refresh-count-shards", type=int, default=_run_default('atac_refresh_count_shards'),
                               help="Disjoint contig groups checkpointing the existing primary demux counter")
    refresh_group.add_argument("--atac-refresh-demux-memory", default=_run_default('atac_refresh_demux_memory'))
    refresh_group.add_argument("--atac-refresh-extract-threads", type=int, default=_run_default('atac_refresh_extract_threads'))
    refresh_group.add_argument("--atac-refresh-extract-memory", default=_run_default('atac_refresh_extract_memory'))
    refresh_group.add_argument("--atac-refresh-fit-cpus", type=int, default=_run_default('atac_refresh_fit_cpus'))
    refresh_group.add_argument("--atac-refresh-fit-memory", default=_run_default('atac_refresh_fit_memory'))
    refresh_group.add_argument("--atac-refresh-final-memory", default=_run_default('atac_refresh_final_memory'))
    refresh_group.add_argument("--atac-ambient-min-noncell-fragments", type=int, default=_run_default('atac_ambient_min_noncell_fragments'))
    refresh_group.add_argument("--atac-ambient-max-noncell-fragments", type=int, default=_run_default('atac_ambient_max_noncell_fragments'))
    refresh_group.add_argument("--atac-ambient-max-noncell-barcodes", type=int, default=_run_default('atac_ambient_max_noncell_barcodes'))
    refresh_group.add_argument("--atac-ambient-min-profile-fragments", type=int, default=_run_default('atac_ambient_min_profile_fragments'))
    refresh_group.add_argument("--atac-ambient-min-profile-barcodes", type=int, default=_run_default('atac_ambient_min_profile_barcodes'))
    refresh_group.add_argument("--atac-ambient-min-cell-fragments", type=int, default=_run_default('atac_ambient_min_cell_fragments'))
    refresh_group.add_argument("--atac-ambient-support-delta", type=float, default=_run_default('atac_ambient_support_delta'))
    refresh_group.add_argument("--atac-ambient-model", choices=("three-component", "two-component"),
                               default=_RUN_PARAMETERS['defaults'].get('atac_ambient_model', 'three-component'),
                               help="Fit c and r (three-component default) or fix r=0.5 for distinct pairs (two-component).")
    refresh_group.add_argument("--atac-ambient-source-file", default=_run_default('atac_ambient_source_file'),
                               help="Optional additional atomic source roster/template; default reuses the RNA ambient roster when available")
    refresh_group.add_argument("--atac-refresh-background-sample-modulus", type=int, default=_run_default('atac_refresh_background_sample_modulus'))
    refresh_group.add_argument("--atac-refresh-chunk-groups", type=int, default=_run_default('atac_refresh_chunk_groups'))
    refresh_group.add_argument("--atac-refresh-time", default=_run_default('atac_refresh_time'))
    refresh_group.add_argument("--atac-refresh-partition", default=SLURM_PARTITION)
    refresh_group.add_argument("--atac-refresh-nodelist", default=_run_default('atac_refresh_nodelist'))
    atac_group = parser.add_argument_group("integrated ATAC_DEMUX")
    atac_group.add_argument(
        "--atac-demux-output-root", default=DEFAULT_ATAC_DEMUX_OUTPUT_ROOT,
        help=("Absolute ATAC demux output root. With --analysis-output-root, "
              "the default is rebased below its aggregate_library_analysis."))
    atac_group.add_argument(
        "--atac-demux-atac-root", default=None,
        help="Explicit full mapping or published split root. By default use each verified project split when available, otherwise its original BAM.")
    atac_group.add_argument(
        "--atac-demux-rna-barcode-root", default=_run_default('atac_demux_rna_barcode_root'),
        help=("Optional root containing final called-cell whitelists under "
              "Tet_2025_Multiome-RNA_<N>/filtered/barcodes.tsv.gz. "
              "Default: --mapping-input-root."))
    atac_group.add_argument(
        "--atac-demux-main-vcf", default=_run_default('atac_demux_main_vcf'),
        help="Absolute main genotype BCF for direct-BCF ATAC demux (required)")
    atac_group.add_argument(
        "--atac-demux-min-mapq", type=int, default=_run_default('atac_demux_min_mapq'),
        help="Minimum ATAC BAM mapping quality")
    atac_group.add_argument(
        "--atac-demux-exclude-flags", type=parse_atac_demux_mask,
        default=_run_default('atac_demux_exclude_flags'),
        help="Base-0 BAM flag exclusion mask")
    atac_group.add_argument(
        "--atac-demux-variant-qual", type=int, default=_run_default('atac_demux_variant_qual'))
    atac_group.add_argument(
        "--atac-demux-doublet-rate", type=float, default=_run_default('atac_demux_doublet_rate'))
    atac_group.add_argument(
        "--atac-demux-error-ref", type=float, default=_run_default('atac_demux_error_ref'))
    atac_group.add_argument(
        "--atac-demux-error-alt", type=float, default=_run_default('atac_demux_error_alt'))
    atac_group.add_argument(
        "--atac-demux-error-sigma", type=float, default=_run_default('atac_demux_error_sigma'))
    atac_group.add_argument(
        "--atac-demux-runner-ups", type=int, default=_run_default('atac_demux_runner_ups'))
    atac_group.add_argument(
        "--atac-demux-close-threshold", type=float, default=_run_default('atac_demux_close_threshold'))
    atac_group.add_argument(
        "--atac-demux-threads", type=int, default=_run_default('atac_demux_threads'))
    atac_group.add_argument(
        "--atac-demux-cpus", type=int, default=_run_default('atac_demux_cpus'))
    atac_group.add_argument(
        "--atac-demux-memory", default=_run_default('atac_demux_memory'))
    atac_group.add_argument(
        "--atac-demux-time", default=_run_default('atac_demux_time'))
    atac_group.add_argument(
        "--atac-demux-partition", default=SLURM_PARTITION)
    doublet.add_arguments(parser)
    parser.add_argument(
        "--mapping-input-root", default=PRODUCTION_MAPPING_ROOT,
        help=("Absolute mapping-output root containing "
              "Tet_2025_Multiome-RNA_<N>/gex.bam and the corresponding MEX "
              "directories. A non-production value requires "
              "--analysis-output-root."))
    parser.add_argument(
        "--analysis-output-root", default=PRODUCTION_ANALYSIS_ROOT,
        help=("Absolute isolated root for the complete generated analysis "
              "namespace. Generated RNA identity rosters live under "
              "<root>/Tet_2025_Multiome-RNA_<N>/. DEMUX products are written under "
              "<root>/Tet_2025_Multiome-RNA_<N>/demux_nomito and all shared "
              "CONDF, logs, scripts, audits, refinement, reconciliation, "
              "and daemon state under "
              "<root>/aggregate_library_analysis. Existing panel, metadata, "
              "model, and non-produced ploidy-call inputs remain read-only."))
    parser.add_argument(
        "--figure-root", default=FIGURE_ROOT,
        help=("Physical root for this dataset's centralized figures. The "
              "production default is 3P/figures/all40; isolated analysis "
              "roots derive their own figures directory unless overridden."))
    parser.add_argument(
        "--demux-output-root",
        dest="demux_output_root", default=_run_default('demux_output_root'),
        help=("Optional legacy alternate root for DEMUX outputs only. Inputs "
              "come from --mapping-input-root; outputs are written under "
              "<root>/Tet_2025_Multiome-RNA_<N>/demux_nomito/. "
              "When --analysis-output-root is present, both roots must match."))
    parser.add_argument("--condf-dir", default=CONDF_DIR,
                        help=("Optional shared CONDF generation/staging directory used by CONDF/DEMUX. "
                              "Current production EMPTY_DROPS/CONTAM read the self-contained "
                              "CONDF copies in each demux_nomito directory."))
    parser.add_argument("--panel-metadata", default=PANEL_METADATA,
                        help=("Panel metadata TSV matched to the selected main/species panels; "
                              "forwarded to both filtered and raw species counting and downstream stages."))
    parser.add_argument("--shared-main-segment", default=SHARED_VCF["interindiv_20M"],
                        help="Shared-memory segment for the interindividual panel")
    parser.add_argument("--shared-species-segment", default=SHARED_VCF["species_20M"],
                        help="Shared-memory segment for the species panel")
    parser.add_argument("--shared-het-segment", default=SHARED_VCF["interindiv_het_10M"],
                        help="Shared-memory segment for the HET panel; used only with --with-het-vcf")
    parser.add_argument("--daemon-nodes", default=DAEMON_NODELIST,
                        help=("Comma-separated SLURM node list for CONDF and DEMUX, "
                              "which consume node-local shared-memory panels. "
                              "Pass an empty string only when the requested segments "
                              "are provisioned on every eligible node."))
    parser.set_defaults(manage_vcf_daemons=MANAGE_VCF_DAEMONS)
    parser.add_argument(
        "--manage-vcf-daemons", dest="manage_vcf_daemons",
        action="store_true",
        help=("Automatically launch one run-scoped VCF shared-memory daemon on "
              "each --daemon-nodes host and tear it down after all CONDF/DEMUX "
              "consumers settle (default)."))
    parser.add_argument(
        "--no-manage-vcf-daemons", dest="manage_vcf_daemons",
        action="store_false",
        help=("Use externally provisioned --shared-*-segment names and retain "
              "the historical manual daemon lifecycle."))
    parser.add_argument("--diagnose-only", action="store_true",
                        help="Print per-library status report, then exit")
    parser.add_argument("--skip-validation", action="store_true",
                        help="Skip pre-flight validation (for when upstream stages "
                             "will create missing files via dependency chains)")
    parser.add_argument("--with-ploidy-nn", action="store_true",
                        help="Also run optional PLOIDY_NN and TETRA_REFINE stages")
    parser.add_argument("--with-refine", action="store_true",
                        help="Also run optional TETRA_REFINE stage")
    parser.add_argument("--with-posthoc", action="store_true",
                        help="Also run tetra_score_calls and the swap-audit POSTHOC stage")
    parser.add_argument("--with-ambient-plots", action="store_true",
                        help="Also run selected-condition aggregate contamination plotting")
    parser.add_argument("--ambient-plot-root", default=AMBIENT_PLOT_ROOT,
                        help="Aggregate root for AMBIENT_PLOTS outputs")
    parser.add_argument("--ambient-plot-label", default=_run_default('ambient_plot_label'),
                        help="Optional output label; default is deterministic from selected conditions")
    parser.add_argument("--ambient-reference-condition", default=_run_default('ambient_reference_condition'),
                        help="Selected reference condition for descriptive paired deltas")
    parser.add_argument(
        "--gex-cluster-source", choices=["auto", "h5ad", "manual"],
        default=_run_default('gex_cluster_source'),
        help=("Cluster source for GEX_AMBIENT. auto (default) creates stable "
              "RNA-only numbered Leiden groups; h5ad reuses an obs column; "
              "manual consumes --gex-clusters-template."))
    parser.add_argument(
        "--gex-clusters-template", default=_run_default('gex_clusters_template'),
        help=("Manual-mode headerless barcode<tab>cluster file template supporting "
              "{lib}, {lib_num}, or {library}. Labels may be biological names or "
              "arbitrary group numbers."))
    parser.add_argument(
        "--gex-h5ad-cluster-column", default=_run_default('gex_h5ad_cluster_column'),
        help="H5AD obs column reused by --gex-cluster-source h5ad")
    parser.add_argument(
        "--gex-marker-genes", default=_run_default('gex_marker_genes'),
        help=("Optional one-gene-per-line file forced into the automatic RNA "
              "feature union; it is not a cell-type assignment file."))
    parser.add_argument(
        "--gex-auto-data-features", type=int, default=_run_default('gex_auto_data_features'),
        help=("Top raw-UMI Poisson-deviance genes used by automatic clustering "
              "before adding optional marker genes; 0 uses all detected genes."))
    parser.add_argument(
        "--gex-auto-min-genes", type=int, default=_run_default('gex_auto_min_genes'),
        help=("Permissive detected-gene floor for cells that define the Leiden "
              "graph. Cells below it are retained by nearest-cluster transfer."))
    parser.add_argument(
        "--gex-auto-neighbors", type=int, default=_run_default('gex_auto_neighbors'),
        help="Neighbors in the automatic RNA graph (default follows the final notebook workflow)")
    parser.add_argument(
        "--gex-auto-pca-components", type=int, default=_run_default('gex_auto_pca_components'),
        help="Raw-MEX log-normalized truncated-SVD dimensions for automatic clustering")
    parser.add_argument(
        "--gex-auto-resolution-grid", default=_run_default('gex_auto_resolution_grid'),
        help=("Comma-separated Leiden resolutions tested for stability and "
              "separation; no target cluster count is imposed."))
    parser.add_argument(
        "--gex-auto-stability-repeats", type=int, default=_run_default('gex_auto_stability_repeats'),
        help="Leiden repeats per resolution used to measure ARI stability")
    parser.add_argument(
        "--gex-auto-exclude-genes-regex", default=_run_default('gex_auto_exclude_genes_regex'),
        help=("Genes excluded only from automatic clustering. They remain in "
              "the ambient_rna_gex fit and genome-wide output."))
    parser.add_argument("--gex-auto-random-seed", type=int, default=_run_default('gex_auto_random_seed'),
                        help="Deterministic SVD/Leiden/transfer seed")
    parser.add_argument(
        "--gex-analysis-name", default=_run_default('gex_analysis_name'),
        help=("Versioned GEX_AMBIENT namespace. Change this when clusters, feature "
              "selection, or other analysis-defining inputs change."))
    parser.add_argument("--gex-ambient-root", default=GEX_AMBIENT_ROOT,
                        help="Aggregate root for GEX_AMBIENT comparison tables")
    parser.add_argument("--gex-feature-type", default=_run_default('gex_feature_type'),
                        help="Feature type passed to tet_contam_estimate --feature_type")
    parser.add_argument(
        "--gex-skip-genes-regex", default=_run_default('gex_skip_genes_regex'),
        help=("Regex passed to --skip_genes_regex. Default is empty so the "
              "genome-wide diagnostic does not silently discard MT genes."))
    parser.add_argument(
        "--gex-round-counts", action="store_true",
        help=("Stochastically round the corrected MEX to integers. Default keeps "
              "deterministic fractional counts via --noround for diagnostics."))
    parser.add_argument("--gex-min-cluster-cells", type=int, default=_run_default('gex_min_cluster_cells'),
                        help=("Minimum cells required in every nuisance cluster "
                              "after intersecting MEX and valid contam_rate barcodes"))
    parser.add_argument("--gex-cpus", type=int, default=_run_default('gex_cpus'))
    parser.add_argument("--gex-memory-gb", type=int, default=_run_default('gex_memory_gb'))
    parser.add_argument("--gex-top-n", type=int, default=_run_default('gex_top_n'),
                        help="Number of ranked ambient genes retained per run in the summary")

    parser.add_argument("--with-hybrid", action="store_true",
                        help="Also run HYBRID post-hoc individual/species reconciliation; implies --with-posthoc")
    parser.add_argument("--with-mt-fusion", action="store_true",
                        help="Append the complete final mitochondrial analysis: MT_FUSION then automatic MT_POPULATION")
    parser.add_argument("--with-mt-population", action="store_true",
                        help="Compatibility alias for the complete MT_FUSION + MT_POPULATION analysis")
    parser.add_argument("--mt-ratios-only", action="store_true",
                        help="Run MT_FUSION per-cell ratios/profiles without the final population analysis")
    parser.add_argument("--mt-output-root", default=MT_FUSION_ROOT,
                        help="Root for per-library mitochondrial ratio/profile outputs and population results")
    parser.add_argument("--mt-vcf", default=MT_PANEL_FILES["vcf"],
                        help=("Dedicated mitochondrial panel BCF/VCF. Default: production NoMito "
                              "tet.vars.mt_fusion_ratio.bcf; override only for a deliberate panel revision."))
    parser.add_argument("--mt-site-manifest", default=MT_PANEL_FILES["site_manifest"],
                        help=("Library-aware mitochondrial site manifest. Default: matching production "
                              "NoMito tet.vars.mt_fusion_ratio.site_manifest.tsv."))
    parser.add_argument(
        "--identity-reconciliation-root", default=IDENTITY_RECONCILIATION_ROOT,
        help=("Root for identity metadata, candidates, evidence, decisions, reports, "
              "and validation. MT_FUSION/MT_POPULATION consume eligible final identities here."))
    parser.add_argument(
        "--reconciliation-figure-root",
        default=RECONCILIATION_FIGURE_ROOT,
        help=("Physical directory for final reconciliation figures; kept "
              "separate from reconciliation tables and assignments."))
    parser.add_argument("--mt-library-id-template", default=_run_default('mt_library_id_template'),
                        help="Manifest library_id template; supports {lib}, {lib_num}, and {library}")
    parser.add_argument("--mt-bam-template", default=_run_default('mt_bam_template'),
                        help="Optional BAM path template; supports {lib}, {lib_num}, and {library}; default uses get_bam_path()")
    parser.add_argument(
        "--mt-assignment-source", choices=["reconciled", "demux", "refined", "auto"],
        default=_run_default('mt_assignment_source'),
        help=("Assignment source for mt_fusion_ratio. Default: reconciled single-cell assignments; "
              "auto is retained as an alias for reconciled and does not silently fall back."))
    parser.add_argument(
        "--mt-rna-ambient-condition", default=_run_default('mt_rna_ambient_condition'),
        help=("Optional contamination condition whose per-cell RNA contam_rate "
              "is annotated in MT_FUSION and analyzed by MT_POPULATION."))
    parser.add_argument(
        "--mt-rna-ambient-assignment-source",
        choices=["demux", "reconciled", *IDENTITY_AMBIENT_ARM_ORDER],
        default=_run_default('mt_rna_ambient_assignment_source'),
        help=("Assignment/roster variant of --mt-rna-ambient-condition. "
              "The four explicit arm keys let MT_FUSION consume the matched "
              "controlled per-barcode RNA covariate; reconciled_augmented is "
              "arm C. This does not change MT cell identities, which remain "
              "controlled independently by --mt-assignment-source."))
    parser.add_argument(
        "--mt-rna-ambient-max", type=float, default=_run_default('mt_rna_ambient_max'),
        help=("Optional RNA contamination cutoff. MT_FUSION records the flag; "
              "MT_POPULATION excludes missing or above-cutoff cells. Omit to "
              "annotate and report associations without filtering."))
    parser.add_argument("--mt-assay-mode", choices=["RNA", "ATAC", "GENERIC"], default=_run_default('mt_assay_mode'))
    parser.add_argument("--mt-likelihood", choices=["beta_binomial", "binomial"], default=_run_default('mt_likelihood'))
    parser.add_argument("--mt-ambient-profile-template", default=_run_default('mt_ambient_profile_template'),
                        help="Optional per-library mt ambient-profile template; explicit source overrides automatic MT non-cell barcode generation")
    parser.add_argument("--mt-empty-barcodes-template", default=_run_default('mt_empty_barcodes_template'),
                        help="Optional per-library non-cell barcode template for mt ambient estimation; explicit source overrides automatic generation")
    parser.add_argument(
        "--mt-ambient-qc-max",
        type=float,
        default=_run_default('mt_ambient_qc_max'),
        help=("Maximum independently estimated MT ambient fraction allowed for parental-ratio inference; "
              "with no explicit ambient source, derive same-library chrM non-cell barcodes automatically")
    )
    parser.add_argument("--mt-ambient-none", action="store_true",
                        help=("Explicit no-ambient mode. This is already the default when neither an "
                              "mt ambient profile nor an empty-barcode file is supplied."))
    parser.add_argument("--mt-site-calibration", default=_run_default('mt_site_calibration'),
                        help="Optional learned site-calibration TSV passed to mt_fusion_ratio")
    parser.add_argument("--mt-site-calibration-stratum-template", default=_run_default('mt_site_calibration_stratum_template'),
                        help="Optional site-calibration stratum template; supports {lib}, {lib_num}, and {library}")
    parser.add_argument("--mt-rho-mode", choices=["free", "fixed", "low_information_fixed", "shrink"], default=_run_default('mt_rho_mode'))
    parser.add_argument("--mt-pooled-rho", type=float, default=_run_default('mt_pooled_rho'))
    parser.add_argument("--mt-rho-reference", default=_run_default('mt_rho_reference'))
    parser.add_argument("--mt-rho-low-information-molecules", type=int, default=_run_default('mt_rho_low_information_molecules'))
    parser.add_argument("--mt-rho-prior-strength", type=float, default=_run_default('mt_rho_prior_strength'))
    parser.add_argument(
        "--mt-site-influence-mode", choices=["full", "none"], default=_run_default('mt_site_influence_mode'),
        help=("Per-site leave-one-out influence diagnostics for MT_FUSION. Default: none "
              "for production speed; site-count rows and schema are still written. Use full "
              "when LOO diagnostic values are specifically required."))
    parser.add_argument("--mt-mask-bed", default=_run_default('mt_mask_bed'))
    parser.add_argument("--mt-atac-include-singletons", action="store_true")
    parser.add_argument("--mt-single-parent-epsilon", type=float, default=_run_default('mt_single_parent_epsilon'))
    parser.add_argument("--mt-profile-grid-step", type=float, default=_run_default('mt_profile_grid_step'))
    parser.add_argument("--mt-group-by", default=_run_default('mt_group_by'))
    parser.add_argument("--mt-population-prefix", default=_run_default('mt_population_prefix'),
                        help="Optional output prefix for final population files; default is <mt-output-root>/population/mt_population")
    parser.add_argument("--mt-meaningful-sd", type=float, default=_run_default('mt_meaningful_sd'))
    parser.add_argument("--mt-min-cells", type=int, default=_run_default('mt_min_cells'))
    parser.add_argument("--mt-delta-bic", type=float, default=_run_default('mt_delta_bic'))
    parser.add_argument("--mt-min-component-fraction", type=float, default=_run_default('mt_min_component_fraction'))
    parser.add_argument("--mt-min-component-cells", type=int, default=_run_default('mt_min_component_cells'))
    parser.add_argument("--mt-min-component-separation", type=float, default=_run_default('mt_min_component_separation'))
    parser.add_argument("--mt-membership-threshold", type=float, default=_run_default('mt_membership_threshold'))
    parser.add_argument("--mt-min-confident-fraction", type=float, default=_run_default('mt_min_confident_fraction'))
    parser.add_argument("--with-identity-reconciliation", action="store_true",
                        help=("Append symmetric IDENTITY_RECONCILIATION with current assay evidence "
                              "and every-cell Brier assessment"))
    parser.add_argument(
        "--with-identity-score", action="store_true",
        help="Compatibility flag for reconciliation followed by every-cell Brier assessment")
    parser.add_argument("--identity-reconcile-only", action="store_true",
                        help=("Run only identity reconciliation + validation using existing metadata, "
                              "candidates, nuclear/MT[/ATAC] scores, NN calls, audit QC, and doublet "
                              "context; does not rerun candidate generation or BAM scoring. Combine "
                              "with --stage IDENTITY_FINAL_EVIDENCE to queue the complete recovery tail."))
    parser.add_argument("--identity-evidence-plan", action="store_true",
                        help="Print the read-only task graph for IDENTITY_PLOIDY_REFRESH, IDENTITY_RELEASE_REPLAY or a final-evidence or assessment stage, optionally including DROPLET_EVIDENCE with the latter stages.")
    parser.add_argument("--identity-audit-root", default=IDENTITY_AUDIT_ROOT,
                        help="Authoritative NoMito swap-audit root consumed by identity reconciliation")
    parser.add_argument("--mt-panel", default=MT_PANEL_FILES["vcf"],
                        help="Mitochondrial identity panel BCF")
    parser.add_argument("--mt-haplotype-groups", default=MT_PANEL_FILES["haplotype_groups"],
                        help="MT haplotype-group sidecar")
    parser.add_argument("--mt-haplotype-pairwise", default=MT_PANEL_FILES["haplotype_pairwise"],
                        help="MT pairwise-resolution sidecar")
    parser.add_argument("--identity-evidence-mode", choices=["rna", "rna-atac"], default=_run_default('identity_evidence_mode'),
                        help="Default rna-atac uses both nomination channels; rna never opens ATAC inputs")
    parser.add_argument("--identity-validation-workers", type=int, default=8,
                        help="Maximum concurrent captures for structural validation (default 8)")
    parser.add_argument("--identity-reconcile-workers", type=int, default=16,
                        help="Maximum parallel capture workers for reconciliation (default 16)")
    parser.add_argument("--identity-with-atac", action="store_true",
                        help="Alias for --identity-evidence-mode rna-atac")
    parser.add_argument("--atac-panel", default=_run_default('atac_panel'),
                        help="Explicit ATAC genotype panel for rna-atac scoring")
    parser.add_argument("--atac-het-panel", default=_run_default('atac_het_panel'),
                        help="Optional ATAC het-balance panel")
    parser.add_argument("--atac-barcode-map", default=_run_default('atac_barcode_map'),
                        help="Optional ATAC->RNA barcode map path/template")
    parser.add_argument("--rna-barcode-whitelist", default=_run_default('rna_barcode_whitelist'),
                        help="RNA whitelist path/template used to construct an ATAC map")
    parser.add_argument("--atac-barcode-whitelist", default=_run_default('atac_barcode_whitelist'),
                        help="ATAC whitelist path/template used to construct an ATAC map")
    parser.add_argument("--identity-atac-root", default=None,
                        help="Explicit full mapping or published split root. By default use the verified project split for each capture when available.")
    parser.add_argument("--identity-atac-bam-template", default=_run_default('identity_atac_bam_template'),
                        help="Optional explicit ATAC BAM template supporting {lib}")
    reports = parser.add_mutually_exclusive_group()
    reports.add_argument("--identity-ambient-reports", dest="identity_ambient_reports", action="store_true", default=False,
                         help="Publish the optional per-arm contam.R reports and cohort ambient report in the terminal PLOTS job")
    reports.add_argument("--no-identity-ambient-reports", dest="identity_ambient_reports", action="store_false",
                         help="Compute the required four-arm numerical identity evidence without additional ambient reports")
    parser.add_argument("--identity-require-mt", action="store_true",
                        help="Make missing/failed mt identity evidence fatal")
    parser.add_argument(
        "--identity-mt-memory", default=_run_default('identity_mt_memory'),
        help=("SLURM memory allocation for each MT identity-score job "
              "(default 128G)"))
    parser.add_argument("--identity-auto-apply", dest="identity_auto_apply", action="store_true", default=_run_default('identity_auto_apply'),
                        help="Apply DECISIVE policy-supported identity changes (default)")
    parser.add_argument("--identity-no-auto-apply", "--identity-review-only", dest="identity_auto_apply", action="store_false",
                        help="Review-only override: write reconciliation decisions without applying changes")
    parser.add_argument("--identity-candidate-top-k", type=int, default=_run_default('identity_candidate_top_k'))
    parser.add_argument("--identity-max-candidates", type=int, default=_run_default('identity_max_candidates'))
    parser.add_argument("--identity-site-folds", type=int, default=_run_default('identity_site_folds'))
    parser.add_argument(
        "--identity-probability-resamples", type=int, default=_run_default('identity_probability_resamples'),
        help="Ignored legacy compatibility option; probability scoring is retired (default: unset)")
    parser.add_argument(
        "--identity-probability-seed", type=int, default=_run_default('identity_probability_seed'),
        help="Ignored legacy compatibility option; probability scoring is retired (default: unset)")
    parser.add_argument(
        "--identity-poor-fit-residual", type=float, default=_run_default('identity_poor_fit_residual'),
        help=("Absolute allele-fraction residual above which neither compared "
              "candidate is treated as fitting (default 0.30)"))
    parser.add_argument(
        "--identity-score-output-root", default=_run_default('identity_score_output_root'),
        help="Ignored legacy compatibility option; Brier outputs use the reconciliation root")
    parser.add_argument(
        "--identity-score-ambient-root", default=AMBIENT_PLOT_ROOT,
        help="Ignored legacy compatibility option; probability annotation is retired")
    parser.add_argument(
        "--identity-score-ambient-condition", default=_run_default('identity_score_ambient_condition'),
        help="Ignored legacy compatibility option; probability annotation is retired")
    parser.add_argument(
        "--identity-candidate-axis-event-id", default=_run_default('identity_candidate_axis_event_id'),
        help=("Optional exact frozen supported event ID; omit with proposal for "
              "routine automatic enumeration, or supply both for one-library diagnostics"))
    parser.add_argument(
        "--identity-candidate-axis-proposal", default=_run_default('identity_candidate_axis_proposal'),
        help=("Optional exact fixed candidate-B identity paired with the event-ID "
              "diagnostic override; never expands to a roster-wide search"))
    parser.add_argument(
        "--identity-candidate-axis-output-root", default=_run_default('identity_candidate_axis_output_root'),
        help=("Absolute isolated output root containing score_pairs, scorer, "
              "aggregate, and logs; required for standalone candidate-axis "
              "runs and optional as a compatible frozen root for routine reconciliation"))
    parser.add_argument(
        "--identity-candidate-axis-v6-3-root", default=_run_default('identity_candidate_axis_v6_3_root'),
        help="Deprecated compatibility option; retired probability summaries are not read")
    parser.add_argument(
        "--identity-copy-controls",
        help="Reuse verified saved per-library comparisons for diploid copy-state assessment")
    parser.add_argument(
        "--identity-review-input", default=_run_default('identity_review_input'),
        help=("Optional final review TSV with library, barcode_or_event_id, "
              "review_disposition, and rationale"))
    parser.add_argument('--lib19-full-test', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument("--audit-root", default=AUDIT_ROOT,
                        help="Root for POSTHOC swap-audit/QC outputs")
    parser.add_argument("--hybrid-root", default=HYBRID_ROOT,
                        help="Root for HYBRID post-hoc reconciliation outputs")
    parser.add_argument("--refined-assignments-root", default=TETRA_REFINE_ROOT,
                        help="Optional tetra_refine output root shaped as <root>/lib<N>/lib<N>.refined_assignments")
    parser.add_argument("--ploidy-calls-root", default=PLOIDY_CALLS_ROOT,
                        help="Root containing lib<N>.ploidy_calls_nn.tsv and all_libs.ploidy_calls_nn.tsv")
    parser.add_argument("--ploidy-nn-h5ad", default=PLOIDY_NN_H5AD,
                        help="h5ad input for optional PLOIDY_NN stage")
    parser.add_argument("--ploidy-score-archive",
                        help="Import verified Stage04 scores and QC metadata for IDENTITY_PLOIDY_REFRESH")
    parser.add_argument("--ploidy-nn-weights", default=PLOIDY_NN_WEIGHTS,
                        help="ploidy NN weights .pt file; sibling _scaler.npz must exist")
    parser.add_argument("--ploidy-nn-module", default=PLOIDY_NN_MODULE,
                        help="Environment module to load for PLOIDY_NN; empty string disables module loading")
    parser.add_argument("--ploidy-nn-qc-only", action="store_true",
                        help="Pass --qc_only to run_ploidy_nn_inference.py")
    parser.add_argument("--refine-contam-condition", default=REFINE_CONTAM_CONDITION,
                        help="Contamination condition whose contam_rate is passed to tetra_refine; empty string disables")
    parser.add_argument("--refine-external-ploidy-min-prob", type=float, default=REFINE_EXTERNAL_PLOIDY_MIN_PROB,
                        help="Minimum external ploidy confidence required for tetra_refine to relabel A -> A+A")
    parser.add_argument("--require-refine-external-ploidy", action="store_true",
                        help="Make TETRA_REFINE fail if lib<N>.ploidy_calls_nn.tsv is absent")
    parser.add_argument("--require-refine-contam-rate", action="store_true",
                        help="Make TETRA_REFINE fail if the selected contam_rate is absent")
    parser.add_argument("--refine-scoring-only", action="store_true",
                        help="Pass --scoring_only to run_tetra_refine_for_library.py")
    parser.add_argument("--expected-pool-metadata", default=EXPECTED_POOL_METADATA,
                        help="Expected pool metadata TSV, e.g. pool_combinations.tsv")
    parser.add_argument("--allowed-identities", default=_run_default('allowed_identities'),
                        help="Optional explicit constrained identity universe for swap audit")
    parser.add_argument("--hybrid-individual-condition", default=_run_default('hybrid_individual_condition'),
                        help="Individual-native condition used by HYBRID reconciliation")
    parser.add_argument("--hybrid-species-condition", default=_run_default('hybrid_species_condition'),
                        help="Species-native condition used by HYBRID reconciliation")
    parser.add_argument("--hybrid-fixed-species-condition", default=_run_default('hybrid_fixed_species_condition'),
                        help="Fixed-empty species comparator used by HYBRID reconciliation")

    orchestrator_jobs.add_legacy_benchmark_arguments(parser)
    gex_add_internal_worker_argument(parser)
    ambient_add_internal_worker_argument(parser)
    parser.add_argument(
        "--_identity-final-evidence-worker", default=_run_default('_identity_final_evidence_worker'),
        help=argparse.SUPPRESS)
    parser.add_argument("--_identity-donor-inventory", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--_identity-tail-worker",default=None,help=argparse.SUPPRESS)
    parser.add_argument("--_identity-atac-evidence-worker", default=None, help=argparse.SUPPRESS)

    parser.add_argument("--interindividual-panel", metavar="BCF", default=INTERINDIVIDUAL_PANEL,
                        help="Verified union BCF from the RNA and ATAC interindividual panels for the full run")
    parser.add_argument("--_render-plots", help=argparse.SUPPRESS)
    parser.add_argument("--full-reconciliation-run", metavar="DIR",
                        help=("Plan all 40 libraries through canonical reconciliation and all-cell "
                              "assessment in DIR/analysis using a run-local profile. Add --submit to launch."))
    _configure_run_defaults(parser)
    return _full_reconciliation_options(parser)


def main():
    args = parse_args()
    benchmark_stages = {x.strip().upper() for x in str(args.stage or "").split(",") if x.strip()}
    if args.replay_from_saved_receipt is not None:
        if (benchmark_stages != {"IDENTITY_RELEASE_REPLAY"} or args.donor_inventory_only
                or not re.fullmatch(r"[0-9a-f]{64}", args.replay_from_saved_receipt)):
            sys.exit("--replay-from-saved-receipt requires a SHA-256 digest and the standalone IDENTITY_RELEASE_REPLAY stage")
    if "ATAC_SCORE_BENCHMARK" in benchmark_stages:
        print("ERROR: ATAC_SCORE_BENCHMARK has been retired; use the archived experiment for historical benchmarking.", file=sys.stderr)
        return 1
    if args._asatac_submit_fit:
        _load_asatac_backend(getattr(args, "asatac_bin", None))
        asatac_submit_fit(args._asatac_submit_fit)
        return 0
    asatac_stages = {x.strip().upper() for x in str(args.stage or "").split(",") if x.strip()}
    if asatac_stages & ASATAC_STAGES:
        try:
            return run_asatac(args, asatac_stages)
        except (ValueError, KeyError, OSError) as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1
    # This is a scientific-control-plane invariant, not a data-dependent
    # validation.  Reject it before the generic workflow validates or probes
    # any configured project root (O06).
    requested_stages = {
        item.strip().upper()
        for item in str(args.stage or "").split(",") if item.strip()
    }
    if "JOINT_DOUBLET" in requested_stages:
        from run_parameters import load_parameter_file
        calibration = load_parameter_file("joint_doublet_experiment.json")["CALIBRATION_LIBRARY"]
        if args.joint_doublet_calibration_library != calibration:
            print(f"ERROR: this joint-doublet pilot requires calibration library {calibration}",
                  file=sys.stderr)
            return 1
    if gex_maybe_run_internal_worker(args):
        return
    if ambient_maybe_run_internal_worker(args):
        return
    if args._render_plots is not None:
        from pipeline_figures import render
        payload = json.loads(args._render_plots)
        options = argparse.Namespace(**payload["args"])
        _identity_worker_configure(options, for_plots=True)
        render(sys.modules[__name__], options, payload["libraries"], options._plot_conditions)
        return 0
    if args._identity_donor_inventory is not None:
        from identity_targeted_requests import inventory_worker
        return inventory_worker(sys.modules[__name__], args._identity_donor_inventory)
    if args._identity_tail_worker is not None:
        identity_tail_worker(args._identity_tail_worker)
        return
    if args._identity_final_evidence_worker is not None:
        identity_final_evidence_worker(
            args._identity_final_evidence_worker)
        return
    if args._identity_atac_evidence_worker is not None:
        payload = json.loads(args._identity_atac_evidence_worker)
        worker_args = argparse.Namespace(**payload['args'])
        _identity_worker_configure(worker_args)
        from atac_refresh import run_evidence_task
        library = payload['library']
        if library is None:
            library = os.environ['SLURM_ARRAY_TASK_ID']
        run_evidence_task(sys.modules[__name__], worker_args,
                         int(library), payload['phase'])
        return 0
    if getattr(args, "full_reconciliation_run", None):
        return _run_full_workflow(args)
    return run(args)


# Backend implementations retain the original functions above as thin public
# wrappers. Bind only after configuration and helper definitions are complete.
import identity_plan_inputs as plan_inputs
import ambient_fit_receipt
import orchestrator_jobs
import orchestrator_workers
import importlib.util as _importlib_util

AMBIENT_FIGURES_SCRIPT = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "plot", "ambient_figures.py")

@lru_cache(maxsize=1)
def _ambient_figures():
    """Load reporting code when an ambient report first needs it."""
    module = sys.modules.get("ambient_figures")
    if module is None:
        spec = _importlib_util.spec_from_file_location("ambient_figures", AMBIENT_FIGURES_SCRIPT)
        module = _importlib_util.module_from_spec(spec)
        sys.modules["ambient_figures"] = module
        try:
            spec.loader.exec_module(module)
        except BaseException:
            del sys.modules["ambient_figures"]
            raise
    module.bind_context(_core_context)
    return module


_core_context = sys.modules[__name__]
orchestrator_jobs.bind_context(_core_context)
orchestrator_workers.bind_context(_core_context)


if __name__ == "__main__":
    sys.exit(main())
