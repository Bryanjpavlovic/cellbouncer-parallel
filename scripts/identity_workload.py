"""Describe the normal final-evidence continuation using Slurm task counts."""


def describe_identity_workload(libraries, *, reconcile_first, droplet, ambient_reports, mt_repairs=0, evidence_mode="rna-atac"):
    """Return bounds before the new decisions and evidence receipts are inspected."""
    n = len(libraries)
    if not n:
        raise ValueError("Final evidence needs at least one selected library")
    initial = ("3 initial submissions (reconciliation, validation, final-evidence planner)"
               if reconcile_first else "1 initial submission (final-evidence planner)")
    if mt_repairs:
        initial = (f"{3 + mt_repairs} initial submissions ({mt_repairs} required MT repairs before "
                   "reconciliation, validation, final-evidence planner)")
    axis_max = 2 * n + 1
    fits_max = 4 * n
    ambient_max = fits_max + 1
    controlled_max = 2 * n + 1
    assessment = n + 1
    droplet_tasks = n + 1 if droplet else 0
    nomination_tasks = 2 + n * (2 if evidence_mode == "rna-atac" else 1)
    fixed = 1 + assessment + nomination_tasks + droplet_tasks
    upper = fixed + axis_max + ambient_max + controlled_max + 2
    lines = [
        f"Identity final-evidence workload for {n} libraries",
        f"  {initial}. Additional tasks are submitted inside the planner.",
        f"  Candidate identity comparisons     0–{axis_max} tasks (pair selection, scoring, cohort summary)",
        f"  Four-arm numerical evidence        0–{ambient_max} tasks (up to {fits_max} fits and one numerical summary)",
        f"  Controlled ambient comparisons     0–{controlled_max} tasks (a profile and a comparison per eligible library, one summary)",
        "  Canonical identity finalization    0–1 tasks",
        "  Post-finalization readiness        0–1 task when prior assessments may be reused",
        f"  All-cell identity assessment       0–{assessment} tasks (up to {n} library tasks and one summary with final validation)",
        f"  Nominated donor comparisons        0–{nomination_tasks} tasks (inventory, missing library/assay measurements, validated replay)",
        (f"  Droplet evidence                   0–{droplet_tasks} tasks (up to {n} library tasks and one cohort report)"
         if droplet else "  Droplet evidence                   0 tasks (stage unselected)"),
        ("  Figures                            1 terminal task, including the requested four-arm reports"
         if ambient_reports else "  Figures                            1 terminal task"),
        f"  Downstream task bounds             1–{upper} on successful planning, excluding the initial submissions.",
        "  The upper bound assumes all eligible inputs need work, including replacement arm D in every library.",
        "  Event eligibility and reuse are checked against the validated decisions. Each Slurm array element counts once.",
        "  Controlled comparison arms share one library task. Assessment can regenerate missing primary ambient endpoints inside its task.",
        "  Independent stages such as MT_FUSION and MT_POPULATION, and scheduler retries, are outside this count.",
    ]
    return "\n".join(lines)
