#!/usr/bin/env python3
"""Preserved non-CK ambient comparators and superseded identity scoring.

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
    sys.modules["legacy_orchestrator"] = sys.modules[__name__]

LEGACY2C_MODE = "legacy2c"

LEGACY2C_MIN_SIGNAL_GAP = 0.10


LEGACY_CONDITIONS = [
    # --- Mode 1: Interindividual, no warm start (8 conditions) ---
    {"abbrev": "IND_BASE",    "mode": 1, "flags": "",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "IND_LOO",     "mode": 1, "flags": "--loo",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "IND_AD",      "mode": 1, "flags": "--adaptive_prior",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "IND_AD_LOO",  "mode": 1, "flags": "--adaptive_prior --loo",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "IND_RF",      "mode": 1, "flags": "--r_feedback",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "IND_RF_LOO",  "mode": 1, "flags": "--r_feedback --loo",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "IND_RA",      "mode": 1, "flags": "--r_feedback --adaptive_prior",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "IND_RA_LOO",  "mode": 1, "flags": "--r_feedback --adaptive_prior --loo",
     "needs_empty_drops": False, "needs_species_counts": False},

    # --- Mode 1 + species regularization (2 conditions) ---
    {"abbrev": "IND_AD_LOO_SR",  "mode": "1+SR",
     "flags": "--adaptive_prior --loo --species_counts {sc}",
     "needs_empty_drops": False, "needs_species_counts": True},
    {"abbrev": "IND_RA_LOO_SR",  "mode": "1+SR",
     "flags": "--r_feedback --adaptive_prior --loo --species_counts {sc}",
     "needs_empty_drops": False, "needs_species_counts": True},

    # --- Legacy compiled two-component compatibility comparators (2 conditions) ---
    {"abbrev": "LEGACY2C_CLASSIC", "mode": LEGACY2C_MODE,
     "legacy2c_variant": "classic", "flags": "",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "LEGACY2C_TET_AWARE", "mode": LEGACY2C_MODE,
     "legacy2c_variant": "tet_aware", "flags": "",
     "needs_empty_drops": False, "needs_species_counts": False},

    # --- Mode 2: Interspecies, no warm start (6 conditions) ---
    {"abbrev": "SP_BASE",     "mode": 2, "flags": "",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "SP_LOO",      "mode": 2, "flags": "--loo",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "SP_AD",       "mode": 2, "flags": "--adaptive_prior",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "SP_AD_LOO",   "mode": 2, "flags": "--adaptive_prior --loo",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "SP_RF",       "mode": 2, "flags": "--r_feedback",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "SP_RF_LOO",   "mode": 2, "flags": "--r_feedback --loo",
     "needs_empty_drops": False, "needs_species_counts": False},
    {"abbrev": "SP_FIXED_EMPTY", "mode": 5, "flags": "",
     "needs_empty_drops": "species_fixed", "needs_species_counts": False},

    # --- Mode 3: Interindividual + warm start (4 conditions) ---
    {"abbrev": "IND_WS",          "mode": 3, "flags": "",
     "needs_empty_drops": "individual", "needs_species_counts": False},
    {"abbrev": "IND_WS_LOO",      "mode": 3, "flags": "--loo",
     "needs_empty_drops": "individual", "needs_species_counts": False},
    {"abbrev": "IND_WS_AD_LOO",   "mode": 3, "flags": "--adaptive_prior --loo",
     "needs_empty_drops": "individual", "needs_species_counts": False},
    {"abbrev": "IND_WS_RA_LOO",   "mode": 3, "flags": "--r_feedback --adaptive_prior --loo",
     "needs_empty_drops": "individual", "needs_species_counts": False},

    # --- Mode 4: Interspecies + warm start (3 conditions) ---
    {"abbrev": "SP_WS",          "mode": 4, "flags": "",
     "needs_empty_drops": "species", "needs_species_counts": False},
    {"abbrev": "SP_WS_LOO",      "mode": 4, "flags": "--loo",
     "needs_empty_drops": "species", "needs_species_counts": False},
    {"abbrev": "SP_WS_AD_LOO",   "mode": 4, "flags": "--adaptive_prior --loo",
     "needs_empty_drops": "species", "needs_species_counts": False},
]




def collapse_expected_lines_to_species(individual_expected, species_expected):
    """Create a species-native expected-lines file from individual expected lines.

    IMPORTANT: this is a compatibility generator for the current native species
    estimator, which accepts one- or two-component species identities.  It must
    never write the pseudo-species label Hy into the native species expected-lines
    file.  Hy / Chinobo identities are folded into native B/C evidence.

    Current compatibility behavior:
      Hy / Chinobo-mCherry        -> B+C
      Hy+O / Chinobo-mCherry+O    -> B+O and C+O
      Hy+B                        -> B and B+C
      Hy+C                        -> C and B+C
      Hy+H                        -> B+H and C+H

    The function also emits native component singlets as ambient-source entries
    so the cell-based species ambient profile is allowed to estimate every native
    species component present in expected identities.  This is a temporary bridge
    until the C++ species-native estimator supports weighted multi-species
    endogenous composition vectors, e.g. Hy+O = {B:0.25, C:0.25, O:0.5}.
    """
    indiv_to_species, species_names = core.load_individual_to_species_map()

    native_species = {"B", "C", "H", "O"}
    hybrid_species_labels = {"Hy", "HY", "Hybrid", "hybrid", "Chinobo", "chinobo"}

    def is_chinobo_label(x):
        xl = str(x).lower()
        return "chinobo" in xl or xl in {"hy", "hybrid"}

    def token_species_options(tok):
        """Return native species options for one diploid token.

        Normal diploid identities return one native species.  The Chinobo/Hy
        hybrid returns two native options, B and C, because it carries one bonobo
        and one chimp haploid genome.
        """
        tok = tok.strip()
        if not tok:
            return set()
        if tok in native_species:
            return {tok}
        if tok in hybrid_species_labels or is_chinobo_label(tok):
            return {"B", "C"}
        if tok in species_names:
            # If panel_metadata itself uses Hy as the species, fold it here.
            if tok in hybrid_species_labels or is_chinobo_label(tok):
                return {"B", "C"}
            if tok in native_species:
                return {tok}
            raise ValueError(
                f"Species token '{tok}' is not a native species label B/C/H/O; "
                f"native interspecies mode cannot use pseudo-species labels")
        if tok in indiv_to_species:
            sp = indiv_to_species[tok]
            if sp in native_species:
                return {sp}
            if sp in hybrid_species_labels or is_chinobo_label(sp) or is_chinobo_label(tok):
                return {"B", "C"}
            raise ValueError(
                f"Cannot map individual '{tok}' with species '{sp}' to native B/C/H/O "
                f"using {core.PANEL_METADATA}; source file: {individual_expected}")
        raise ValueError(
            f"Cannot map expected-lines token '{tok}' to a native species composition using "
            f"{core.PANEL_METADATA}; source file: {individual_expected}")

    def pair_label(a, b):
        if a == b:
            return a
        x, y = sorted((a, b))
        return f"{x}+{y}"

    out_entries = set()
    ambient_source_species = set()

    with open(individual_expected, "r") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            toks = [x.strip() for x in line.split("+") if x.strip()]
            if not toks:
                continue
            option_sets = [token_species_options(tok) for tok in toks]
            for opts in option_sets:
                ambient_source_species.update(opts)

            if len(option_sets) == 1:
                opts = sorted(option_sets[0])
                if len(opts) == 1:
                    out_entries.add(opts[0])
                else:
                    # Hy / Chinobo-mCherry alone: represent as B+C for the
                    # current two-component species estimator.
                    out_entries.add(pair_label(opts[0], opts[1]))
            elif len(option_sets) == 2:
                # Current estimator compatibility: if either side is Hy/B+C,
                # project to the valid pairwise native combinations.  The final
                # biological model must replace this with weighted vectors.
                for a in sorted(option_sets[0]):
                    for b in sorted(option_sets[1]):
                        out_entries.add(pair_label(a, b))
            else:
                # Do not silently invent a B+C+O-style line here because the
                # current C++ species contamination estimator is not known to
                # support arbitrary weighted multi-species endogenous identities.
                # Project all component combinations pairwise as a conservative
                # compatibility fallback.
                flat = sorted(set().union(*option_sets))
                for i, a in enumerate(flat):
                    out_entries.add(a)
                    for b in flat[i + 1:]:
                        out_entries.add(pair_label(a, b))

    # Critical for ambient estimation: include every native species component as
    # an explicit source species.  Without this, B+C expected identities can be
    # legal while B is still absent from the ambient-source universe.
    out_entries.update(ambient_source_species)

    # Refuse to write pseudo-species labels to native expected-lines.
    bad = sorted(x for x in out_entries if "Hy" in x or "Chinobo" in x)
    if bad:
        raise ValueError(f"Refusing to write non-native species labels to {species_expected}: {bad}")

    os.makedirs(os.path.dirname(species_expected), exist_ok=True)
    with open(species_expected, "w") as out:
        out.write("# species-native expected lines generated by orchestrate_tetraploid.py\n")
        out.write(f"# source: {individual_expected}\n")
        out.write("# Hy / Chinobo identities folded to native B/C species components.\n")
        out.write("# Expected-lines remain pairwise/source-compatible for candidate restriction;\n")
        out.write("# tet_contam_estimate uses .assignments + -P panel metadata for weighted hybrid cell composition.\n")
        for entry in sorted(out_entries):
            out.write(entry + "\n")
    return species_expected


def get_species_expected_lines(lib_num, create=True):
    """Return species-native expected lines path, creating it from individual expected lines if needed."""
    indiv_expected = core.get_expected_lines(lib_num)
    if indiv_expected is None:
        return None
    species_expected = os.path.join(core.get_demux_dir(lib_num), f"lib{lib_num}_expected_species_lines.txt")
    if create:
        try:
            collapse_expected_lines_to_species(indiv_expected, species_expected)
        except Exception as e:
            raise RuntimeError(f"failed to create species expected-lines for lib{lib_num}: {e}") from e
    elif not os.path.isfile(species_expected):
        return None
    return species_expected


def get_empty_drops_species(lib_num):
    """Return path to species-level empty drops ambient profile.

    Output lives at the raw prefix since tet_ambient_profile runs on raw
    (unfiltered) barcode counts.
    """
    out_dir = core.get_demux_dir(lib_num)
    raw_prefix = os.path.join(out_dir, f"lib{lib_num}_raw")
    return raw_prefix + ".species_prof_empty"


def species_profile_alias_block(out_prefix):
    """Shell block that standardizes species-native contam output naming.

    tet_contam_estimate writes the native mixture profile to .contam_prof.
    Downstream orchestration wants the unambiguous species alias .species_prof.
    Create the alias after successful species-native runs without requiring a
    C++ rewrite.
    """
    return (
        f'if [[ -f "{out_prefix}.contam_prof" && ! -e "{out_prefix}.species_prof" ]]; then\n'
        f'    ln -sf "{out_prefix}.contam_prof" "{out_prefix}.species_prof"\n'
        f'    echo "Created species profile alias: {out_prefix}.species_prof -> {out_prefix}.contam_prof"\n'
        f'fi'
    )


def required_hybrid_scripts():
    return [core.resolve_process_script("hybrid_posthoc_reconcile.py")]


def generate_hybrid_script(lib_num, dep_job_ids=None, force=False,
                           individual_condition="IND_RF",
                           species_condition="SP_RF",
                           fixed_species_condition="SP_FIXED_EMPTY"):
    """Generate sbatch script for explicit post-hoc hybrid reconciliation.

    This is not the legacy species_regularize path and not a C++ joint likelihood.
    It combines outputs from independently-run native individual and species paths.
    """
    job_name = f"hybrid_lib{lib_num}"
    log_dir = os.path.join(core.get_log_dir(), "HYBRID")
    script_dir = core.get_script_dir()
    out_dir = core.get_hybrid_lib_dir(lib_num)
    out_file = core.get_hybrid_summary_path(lib_num)

    dep_line = ""
    if dep_job_ids:
        dep_ids = ":".join(str(j) for j in dep_job_ids if j is not None)
        if dep_ids:
            dep_line = f"#SBATCH --dependency=afterok:{dep_ids}"

    val_files = [
        core.get_swap_report_path(lib_num),
        core.get_call_qc_path(lib_num),
        core.get_species_qc_path(lib_num),
        core.get_contam_prefix(lib_num, individual_condition) + ".contam_rate",
        core.get_contam_prefix(lib_num, species_condition) + ".contam_rate",
        core.get_contam_prefix(lib_num, species_condition) + ".species_prof",
    ]
    if fixed_species_condition:
        fixed_prefix = core.get_contam_prefix(lib_num, fixed_species_condition)
        val_files.extend([fixed_prefix + ".contam_rate", fixed_prefix + ".species_prof"])
    val_lines = []
    for vf in val_files:
        val_lines.append(
            f'if [[ ! -f "{vf}" ]]; then\n'
            f'    echo "❌ ERROR: Required HYBRID input missing: {vf}"\n'
            f'    exit 1\n'
            f'fi')
    validation_block = "\n".join(val_lines)

    skip_block = ""
    if not force:
        skip_block = (
            f'if [[ -f "{out_file}" ]]; then\n'
            f'    echo "✅ HYBRID output already exists for lib{lib_num}: {out_file}"\n'
            f'    echo "Skipping (use --force to rerun)"\n'
            f'    exit 0\n'
            f'fi\n'
        )

    hybrid_reconcile = core.resolve_process_script("hybrid_posthoc_reconcile.py")

    # Repair explicit .species_prof aliases if native species jobs completed under
    # a binary that wrote only .contam_prof.
    repair_aliases = []
    for cond_name in [species_condition, fixed_species_condition]:
        if cond_name:
            repair_aliases.append(species_profile_alias_block(core.get_contam_prefix(lib_num, cond_name)))
    repair_species_aliases_block = "\n".join(repair_aliases)

    cmd = (
        f'python3 "{hybrid_reconcile}" '
        f'--lib lib{lib_num} '
        f'--audit_root "{core.get_audit_root()}" '
        f'--quant_root "{core.CONDITION_INDEX_ROOT}" '
        f'--individual_condition "{individual_condition}" '
        f'--species_condition "{species_condition}" '
        f'--fixed_species_condition "{fixed_species_condition}" '
        f'--out "{out_file}"'
    )

    script = f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output={log_dir}/{job_name}_%j.out
#SBATCH --error={log_dir}/{job_name}_%j.err
#SBATCH --time={core.SLURM_TIME}
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --partition={core.SLURM_PARTITION}
#SBATCH --nodes=1
{dep_line}

set -euo pipefail
export CELLBOUNCER_RUN_PARAMETERS={shlex.quote(core.RUN_PARAMETERS_PATH)}
{core.module_block()}
export PATH="{core.SOFTWARE_BIN}:$PATH"
mkdir -p "{log_dir}" "{out_dir}"

echo "================================================================"
echo "STAGE 8 HYBRID: post-hoc reconciliation"
echo "  Library: lib{lib_num}"
echo "  Individual condition: {individual_condition}"
echo "  Species condition: {species_condition}"
echo "  Fixed species comparator: {fixed_species_condition}"
echo "  Output: {out_file}"
echo "  Started: $(date)"
echo "  Node: $(hostname)"
echo "================================================================"

# Validate helper script resolved by orchestrator at job-generation time
if [[ ! -f "{hybrid_reconcile}" ]]; then
    echo "❌ ERROR: Required helper script missing: {hybrid_reconcile}"
    exit 1
fi

# Repair native species profile aliases before validation
{repair_species_aliases_block}

{validation_block}

{skip_block}

echo "Running: {cmd}"
{cmd}

if [[ ! -f "{out_file}" ]]; then
    echo "❌ ERROR: Expected HYBRID output missing: {out_file}"
    exit 1
fi

echo "✅ HYBRID output: {out_file}"
echo "Finished HYBRID lib{lib_num}: $(date)"
"""
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(script_dir, exist_ok=True)
    script_path = os.path.join(script_dir, f"{job_name}.sbatch")
    with open(script_path, "w") as f:
        f.write(script)
    os.chmod(script_path, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP |
             stat.S_IROTH | stat.S_IXOTH)
    return script_path


def generate_identity_score_pair_manifest_script(
        lib_nums, args, dep_job_ids=None):
    helper = core._identity_helper("identity_reconciliation.py")
    pairs = core.get_identity_subdir(args, "score_pairs")
    decisions = core.get_identity_subdir(args, "decisions")
    metadata = core.get_identity_subdir(args, "metadata")
    validation = os.path.join(
        core.get_identity_subdir(args, "validation"), "validation_summary.tsv")
    libraries = " ".join(str(value) for value in lib_nums)
    combined = os.path.join(
        pairs, "all_libraries.reconciliation_score_pair_summary.tsv")
    body = f'''mkdir -p "{pairs}"
echo "IDENTITY_SCORE_PAIRS: original allowed demux winner versus reconciliation-nominated swap only"
python3 "{helper}" score-pairs --libraries {libraries} --decisions-root "{decisions}" --metadata-root "{metadata}" --validation-summary "{validation}" --output-root "{pairs}"
test -s "{combined}"
'''
    return core._write_identity_sbatch(
        "identity_score_pairs", body, dep_job_ids,
        cpus=1, mem="4G")


def generate_identity_probability_score_script(
        lib_num, args, dep_job_ids=None):
    outdir = core.get_identity_subdir(args, "nuclear")
    prefix = core.get_demux_prefix(lib_num)
    pair_manifest = core.get_identity_score_pair_path(lib_num, args)
    pair_summary = core.get_identity_score_pair_summary_path(lib_num, args)
    hypothesis_scores = core.get_identity_targeted_hypothesis_score_path(
        lib_num, args)
    fold_scores = core.get_identity_targeted_fold_score_path(lib_num, args)
    probability = core.get_identity_probability_path(lib_num, args)
    provenance = core.get_identity_probability_provenance_path(lib_num, args)
    scorer = os.path.join(core.SOFTWARE_BIN, "tetra_score_calls")
    command = (
        f'"{scorer}" '
        f'--counts "{prefix}.counts" --samples "{prefix}.samples" '
        f'--assignments "{prefix}.assignments" '
        f'--candidate_manifest "{pair_manifest}" '
        f'--output "{hypothesis_scores}" --site-fold-output "{fold_scores}" '
        f'--pileup-sites "{prefix}.pileup_sites.tsv.gz" '
        f'--pileup-observations "{prefix}.pileup_obs.tsv.gz" '
        f'--pileup-molecules "{prefix}.pileup_molecules.tsv.gz" '
        f'--probability-output "{probability}" '
        f'--probability-resamples {args.identity_probability_resamples} '
        f'--probability-seed {args.identity_probability_seed + lib_num} '
        f'--poor-fit-residual {args.identity_poor_fit_residual} '
        f'--site-folds {args.identity_site_folds}')
    body = f'''mkdir -p "{outdir}"
test -s "{pair_manifest}"
test -s "{pair_summary}"
pair_count=$(awk -F '\\t' '
  NR == 1 {{ for (i = 1; i <= NF; ++i) if ($i == "n_score_pairs") column = i; next }}
  NR == 2 {{ if (!column) exit 2; print $column; found = 1 }}
  END {{ if (!found) exit 3 }}
' "{pair_summary}")
if [[ "$pair_count" == "0" ]]; then
  echo "IDENTITY_PROBABILITY_SCORE lib{lib_num}: no reconciliation-nominated swaps; not scored"
  rm -f "{hypothesis_scores}" "{fold_scores}" "{probability}" "{provenance}"
  exit 0
fi
echo "IDENTITY_PROBABILITY_SCORE lib{lib_num}: $pair_count exact original-versus-nominated-swap pairs"
if [[ -s "{prefix}.pileup_molecules.tsv.gz" ]]; then
  echo "Scorer may orient QC to molecule evidence; v6.1 retains those rows as diagnostic and unevaluable"
else
  echo "Molecule sidecar absent; v6.1 frozen site-only QC alignment is available"
fi
{command}
test -s "{hypothesis_scores}"
test -s "{probability}"
hash_or_na() {{
  if [[ -s "$1" ]]; then sha256sum "$1" | awk '{{print $1}}'; else printf 'NA'; fi
}}
provenance_tmp="{provenance}.tmp.$$"
{{
  printf '%s\t' \
    'library' 'pair_manifest' 'pair_manifest_sha256' 'pair_summary' \
    'pair_summary_sha256' 'probability_output' 'probability_output_sha256' \
    'counts_path' 'counts_sha256' 'samples_path' 'samples_sha256' \
    'assignments_path' 'assignments_sha256' 'pileup_sites_path' \
    'pileup_sites_sha256' 'pileup_observations_path' \
    'pileup_observations_sha256' 'pileup_molecules_path' \
    'pileup_molecules_sha256' 'scorer_binary' 'scorer_binary_sha256' \
    'probability_resamples' 'probability_seed' 'poor_fit_residual' 'site_folds'
  printf '%s\n' 'schema_version'
  printf '%s\t' \
    'lib{lib_num}' '{pair_manifest}' "$(hash_or_na '{pair_manifest}')" \
    '{pair_summary}' "$(hash_or_na '{pair_summary}')" \
    '{probability}' "$(hash_or_na '{probability}')" \
    '{prefix}.counts' "$(hash_or_na '{prefix}.counts')" \
    '{prefix}.samples' "$(hash_or_na '{prefix}.samples')" \
    '{prefix}.assignments' "$(hash_or_na '{prefix}.assignments')" \
    '{prefix}.pileup_sites.tsv.gz' "$(hash_or_na '{prefix}.pileup_sites.tsv.gz')" \
    '{prefix}.pileup_obs.tsv.gz' "$(hash_or_na '{prefix}.pileup_obs.tsv.gz')" \
    '{prefix}.pileup_molecules.tsv.gz' "$(hash_or_na '{prefix}.pileup_molecules.tsv.gz')" \
    '{scorer}' "$(hash_or_na '{scorer}')" '{args.identity_probability_resamples}' \
    '{args.identity_probability_seed + lib_num}' '{args.identity_poor_fit_residual}' \
    '{args.identity_site_folds}'
  printf '%s\n' 'identity_pair_probability_provenance_v1'
}} > "$provenance_tmp"
mv -f "$provenance_tmp" "{provenance}"
test -s "{provenance}"
'''
    return core._write_identity_sbatch(
        f"identity_probability_lib{lib_num}", body, dep_job_ids,
        cpus=4, mem="32G", time="1-00:00:00")


def generate_identity_probability_aggregate_script(
        lib_nums, args, dep_job_ids=None, include_ambient=True,
        reuse_frozen=False):
    helper = core._identity_helper("identity_probability_aggregate.py")
    output_root = core.get_identity_score_output_root(args)
    libraries = " ".join(str(value) for value in lib_nums)
    ambient_arg = ""
    if include_ambient and args.identity_score_ambient_root:
        ambient_arg = (
            f'--ambient-root "{os.path.abspath(args.identity_score_ambient_root)}" ')
    if args.identity_score_ambient_condition:
        ambient_arg += (
            f'--ambient-condition "{args.identity_score_ambient_condition}" ')
    reuse_arg = "--reuse-frozen-probabilities " if reuse_frozen else ""
    scorer = os.path.join(core.SOFTWARE_BIN, "tetra_score_calls")
    body = f'''mkdir -p "{output_root}"
echo "IDENTITY_PROBABILITY_AGGREGATE v6.1: frozen site-aligned QC -> separated event scopes"
python3 "{helper}" --identity-root "{os.path.abspath(args.identity_reconciliation_root)}" --libraries {libraries} --output-root "{output_root}" {ambient_arg}{reuse_arg}--scorer-binary "{scorer}"
test -s "{os.path.join(output_root, 'cell_swap_identity_scores.tsv.gz')}"
test -s "{os.path.join(output_root, 'library_swap_event_summary.tsv')}"
test -s "{os.path.join(output_root, 'library_swap_event_scope_summary.tsv')}"
test -s "{os.path.join(output_root, 'cross_library_swap_summary.tsv')}"
test -s "{os.path.join(output_root, 'identity_score_provenance.tsv')}"
test -s "{os.path.join(output_root, 'plot_data', 'plotting_handoff.md')}"
'''
    return core._write_identity_sbatch(
        "identity_probability_aggregate", body, dep_job_ids,
        cpus=8, mem="128G", time="4:00:00")


def run_hybrid(lib_nums, args, generated, posthoc_job_ids, contam_job_ids, hybrid_job_ids):
    print("--- Stage 8 HYBRID: post-hoc individual/species reconciliation ---")
    for lib_num in lib_nums:
        if core.check_file_exists(core.get_hybrid_summary_path(lib_num)) and not args.force:
            print(f"  ✅ lib{lib_num}: HYBRID output exists, skipping")
            continue

        deps = []
        if posthoc_job_ids.get(lib_num):
            deps.append(posthoc_job_ids[lib_num])
        for cond_name in (args.hybrid_individual_condition, args.hybrid_species_condition, args.hybrid_fixed_species_condition):
            if cond_name:
                jid = contam_job_ids.get((cond_name, "demux", lib_num))
                if jid:
                    deps.append(jid)

        # Validate every prerequisite independently. One available producer
        # must not mask an unrelated missing condition or POSTHOC product.
        missing_hybrid = []
        if not posthoc_job_ids.get(lib_num):
            for path in (core.get_swap_report_path(lib_num), core.get_call_qc_path(lib_num),
                         core.get_species_qc_path(lib_num)):
                if not core.check_file_exists(path):
                    missing_hybrid.append(path)
        for cond_name, needs_profile in (
                (args.hybrid_individual_condition, False),
                (args.hybrid_species_condition, True),
                (args.hybrid_fixed_species_condition, True)):
            if not cond_name or contam_job_ids.get(
                    (cond_name, "demux", lib_num)):
                continue
            prefix = core.get_contam_prefix(lib_num, cond_name)
            if not core.check_file_exists(prefix + ".contam_rate"):
                missing_hybrid.append(prefix + ".contam_rate")
            if (needs_profile and
                    not (core.check_file_exists(prefix + ".species_prof") or
                         core.check_file_exists(prefix + ".contam_prof"))):
                missing_hybrid.append(prefix + ".species_prof")
        if missing_hybrid:
            print(f"  ⚠️  lib{lib_num}: HYBRID prerequisites missing, skipping")
            for path in missing_hybrid:
                print(f"       {path}")
            continue

        script_path = generate_hybrid_script(
            lib_num, dep_job_ids=deps, force=args.force,
            individual_condition=args.hybrid_individual_condition,
            species_condition=args.hybrid_species_condition,
            fixed_species_condition=args.hybrid_fixed_species_condition)
        generated.append(("HYBRID", f"lib{lib_num}", script_path))
        print(f"  Generated: lib{lib_num}")
        if args.submit:
            jid = core.submit_job(script_path)
            if jid:
                hybrid_job_ids[lib_num] = jid
                print(f"  ✅ lib{lib_num}: job {jid}")
    print()


def run_identity_score(stages, lib_nums, args, generated):
    identity_score_pair_manifest_job_id = None
    identity_probability_job_ids = {}
    if "IDENTITY_SCORE_AGGREGATE_ONLY" in stages:
        print("--- Stage 8a IDENTITY_SCORE_AGGREGATE_ONLY: frozen pairs/probabilities -> QC-scoped aggregate ---")
        aggregate_script = generate_identity_probability_aggregate_script(
            lib_nums, args, reuse_frozen=True)
        generated.append((
            "IDENTITY_PROBABILITY_AGGREGATE", "selected_libraries",
            aggregate_script))
        if args.submit:
            identity_probability_aggregate_job_id = core.submit_job(
                aggregate_script)
            print(
                "  IDENTITY_PROBABILITY_AGGREGATE: job "
                f"{identity_probability_aggregate_job_id}")
        print()

    # ---- Stage 8b IDENTITY_SCORE: post-reconciliation targeted probabilities ----
    if "IDENTITY_SCORE" in stages:
        print("--- Stage 8b IDENTITY_SCORE: reconciled proposals -> exact original/swap pairs -> probabilities -> aggregate ---")
        pair_script = generate_identity_score_pair_manifest_script(
            lib_nums, args)
        generated.append((
            "IDENTITY_SCORE_PAIRS", "selected_libraries", pair_script))
        if args.submit:
            identity_score_pair_manifest_job_id = core.submit_job(pair_script)
            print(
                "  IDENTITY_SCORE_PAIRS: job "
                f"{identity_score_pair_manifest_job_id}")
        for lib_num in lib_nums:
            pair_dependency = (
                [identity_score_pair_manifest_job_id]
                if identity_score_pair_manifest_job_id else None)
            score_script = generate_identity_probability_score_script(
                lib_num, args,
                dep_job_ids=pair_dependency)
            generated.append((
                "IDENTITY_PROBABILITY_SCORE", f"lib{lib_num}",
                score_script))
            if args.submit:
                job_id = core.submit_job(score_script)
                if job_id:
                    identity_probability_job_ids[lib_num] = job_id
                print(f"  lib{lib_num}: targeted probability job {job_id}")

        aggregate_deps = list(identity_probability_job_ids.values())
        if identity_score_pair_manifest_job_id:
            aggregate_deps.append(identity_score_pair_manifest_job_id)
        aggregate_script = generate_identity_probability_aggregate_script(
            lib_nums, args,
            dep_job_ids=aggregate_deps if args.submit else None)
        generated.append((
            "IDENTITY_PROBABILITY_AGGREGATE", "selected_libraries",
            aggregate_script))
        if args.submit:
            identity_probability_aggregate_job_id = core.submit_job(
                aggregate_script)
            print(
                "  IDENTITY_PROBABILITY_AGGREGATE: job "
                f"{identity_probability_aggregate_job_id}")
        print()


import orchestrate_tetraploid as core



# Non-CK-only branches extracted from the shared ambient renderer.

def contam_binary_name(mode):
    """Select the historical comparator executable."""
    return "legacy2c_contam_estimate" if mode == LEGACY2C_MODE else "tet_contam_estimate"


def build_contam_mode_command(lib_num, cond, binary, out_prefix, el,
                              individual_candidates, condf_interindiv,
                              species_el, species_condf):
    """Render preserved non-CK-only model modes; shared input setup stays in core."""
    mode = cond["mode"]
    if mode == "1+SR":
        cmd = (f'{binary} -o "{out_prefix}" --interindividual -X "{el}" '
               f'--ambient_candidates "{individual_candidates}" '
               f'--condf "{condf_interindiv}" '
               f'--species_regularize --allow_legacy_species_regularize -P "{core.PANEL_METADATA}" '
               f'--profile_restarts {core.PROFILE_RESTARTS}')
    elif mode == LEGACY2C_MODE:
        variant = cond["legacy2c_variant"]
        cmd = (f'{binary} --variant {variant} '
               f'--output_prefix "{out_prefix}" '
               f'--receiver_lines "{el}" '
               f'--ambient_candidates "{individual_candidates}" '
               f'--strict_condf '
               f'--run_class production '
               f'--assignments_basis library '
               f'--expected_lines_basis library '
               f'--ambient_candidates_basis library '
               f'--run_contract "{out_prefix}.run_contract.json"')
        if variant == "tet_aware":
            cmd += f' --min_signal_gap {core.LEGACY2C_MIN_SIGNAL_GAP:.2f}'
    elif mode == 2:
        cmd = (f'{binary} -o "{out_prefix}" --interspecies '
               f'-X "{species_el}" '
               f'--species_condf "{species_condf}" '
               f'-P "{core.PANEL_METADATA}" '
               f'--profile_restarts {core.PROFILE_RESTARTS}')
    elif mode == 4:
        ed_sp = core.get_empty_drops_species(lib_num)
        cmd = (f'{binary} -o "{out_prefix}" --interspecies '
               f'-X "{species_el}" '
               f'--species_condf "{species_condf}" '
               f'-P "{core.PANEL_METADATA}" '
               f'--warm_start "{ed_sp}" '
               f'--profile_restarts {core.PROFILE_RESTARTS}')
    elif mode == 5:
        ed_sp = core.get_empty_drops_species(lib_num)
        cmd = (f'{binary} -o "{out_prefix}" --interspecies '
               f'-X "{species_el}" '
               f'--species_condf "{species_condf}" '
               f'-P "{core.PANEL_METADATA}" '
               f'--fixed_ambient "{ed_sp}" '
               f'--profile_restarts {core.PROFILE_RESTARTS}')
    else:
        raise ValueError(f"Unknown mode: {mode}")
    return cmd


def contam_species_validation_files(prefix, selected_assignments):
    """Required native-species input bundle, in its original order."""
    val_files = []
    for ext in [".species_counts", ".species_condf", ".species_samples", ".species_assignments", ".samples"]:
        val_files.append(prefix + ext)
    val_files.append(selected_assignments)
    val_files.append(core.PANEL_METADATA)
    return val_files


def contam_species_regularization_files(lib_num, cond, prefix):
    """Historical individual-plus-species-regularization inputs."""
    val_files = []
    val_files.append(core.PANEL_METADATA)
    if cond["needs_species_counts"]:
        val_files.append(core.get_species_counts(lib_num))
        val_files.append(core.get_species_condf(lib_num))
        val_files.append(prefix + ".species_samples")
    return val_files


def contam_legacy_skip_block(cond, out_prefix):
    """Preserved completion checks for historical comparator modes."""
    if cond["mode"] == LEGACY2C_MODE:
        skip_block = (
            f'if [[ -f "{out_prefix}.contam_rate" ]] && '
            f'[[ -f "{out_prefix}.contam_prof" ]] && '
            f'[[ -f "{out_prefix}.decontam.assignments" ]] && '
            f'[[ -f "{out_prefix}.legacy2c_candidates.txt" ]] && '
            f'[[ -f "{out_prefix}.condf_coverage.tsv" ]] && '
            f'[[ -f "{out_prefix}.profile_fit_diagnostics.tsv" ]] && '
            f'[[ -f "{out_prefix}.legacy2c_diagnostics.tsv" ]] && '
            f'[[ -f "{out_prefix}.run_contract.json" ]]; then\n'
            f'    echo "✅ Complete legacy2c outputs already exist: {out_prefix}"\n'
            f'    echo "Skipping (use --force to rerun)"\n'
            f'    exit 0\n'
            f'fi\n'
        )
    elif cond["mode"] in (2, 4, 5, "1+SR"):
        skip_block = (
            f'if [[ -f "{out_prefix}.contam_rate" ]] && '
            f'([[ -f "{out_prefix}.species_prof" ]] || [[ -f "{out_prefix}.contam_prof" ]]); then\n'
            f'    echo "✅ Outputs already exist: {out_prefix}.contam_rate and native species profile"\n'
            f'    echo "Skipping (use --force to rerun)"\n'
            f'    exit 0\n'
            f'fi\n'
        )
    return skip_block


def contam_species_symlink_commands(prefix, out_prefix, assignment_input_block):
    """Native-species model input links and its individual assignment view."""
    symlink_cmds = []
    for ext in [".species_assignments", ".species_counts", ".species_condf", ".species_samples"]:
        src = prefix + ext
        dst = out_prefix + ext
        symlink_cmds.append(f'ln -sf "{src}" "{dst}"')
    # Also expose the original individual assignments/sample list to
    # tet_contam_estimate.  Native species mode uses these only to derive
    # weighted endogenous species composition vectors, e.g.
    # Chinobo-mCherry+JOS3C1 -> B:0.25,C:0.25,O:0.5.
    symlink_cmds.append(assignment_input_block)
    src = prefix + ".samples"
    dst = out_prefix + ".samples"
    symlink_cmds.append(f'ln -sf "{src}" "{dst}"')
    return symlink_cmds


def contam_species_regularization_links(prefix, out_prefix):
    """Additional species links used only by the historical 1+SR mode."""
    symlink_cmds = []
    for ext in [".species_counts", ".species_condf", ".species_samples"]:
        src = prefix + ext
        dst = out_prefix + ext
        symlink_cmds.append(f'ln -sf "{src}" "{dst}"')
    return symlink_cmds


def contam_legacy_expected_outputs(cond, out_prefix):
    """Additional output contract for preserved legacy comparator modes."""
    expected_outputs = []
    if cond["mode"] == LEGACY2C_MODE:
        expected_outputs.extend([
            out_prefix + ".decontam.assignments",
            out_prefix + ".legacy2c_candidates.txt",
            out_prefix + ".condf_coverage.tsv",
            out_prefix + ".profile_fit_diagnostics.tsv",
            out_prefix + ".legacy2c_diagnostics.tsv",
            out_prefix + ".run_contract.json",
        ])
    if cond["mode"] in (2, 4, 5, "1+SR"):
        expected_outputs.append(out_prefix + ".species_prof")
    return expected_outputs


CONTAM_MODE_DESCRIPTIONS = {
    "1+SR": "Interindividual+SR",
    LEGACY2C_MODE: "Legacy two-component compatibility",
    2: "Interspecies", 4: "Interspecies+WS", 5: "Interspecies+FixedEmpty",
}


def main():
    return core.main()


if __name__ == "__main__":
    sys.exit(main())
