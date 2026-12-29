"""Input and publication receipts for identity evidence built as Slurm jobs."""
from evidence_files import atomic_json as atomic, json_digest as digest, pin_directory, table_digest, compatible_producer_digest
import argparse
import csv
import json
import os
from pathlib import Path
import shlex
import shutil
import tempfile


from identity_plan_inputs import proposed_digest


def snapshot(paths):
    return {path: compatible_producer_digest(path, proposed_digest(path) or table_digest(path))
            for path in sorted(set(map(str, paths)))}


def key(spec):
    return digest([spec["method"], spec["settings"], snapshot(spec["inputs"])])


def is_current(spec):
    try:
        saved = json.loads(Path(spec["receipt"]).read_text())
        return (saved["key"] == key(spec)
                and saved["outputs"] == snapshot(spec["outputs"]))
    except (OSError, EOFError, KeyError, ValueError, TypeError):
        return False


def decision_validation_path(root):
    stable = Path(root) / "validation/decision_validation_summary.tsv"
    return stable if stable.is_file() else stable.with_name("validation_summary.tsv")


def candidate_spec(core, args, stage, libraries):
    libs = sorted(set(map(int, libraries)))
    root = Path(args.identity_reconciliation_root)
    paths = {k: Path(v) for k,v in core._candidate_axis_paths(args).items()}
    helper = Path(core._identity_helper("identity_reconciliation.py"))
    scorer = Path(core.SOFTWARE_BIN) / "tetra_score_calls"
    agg_helper = Path(core._identity_helper("identity_candidate_axis_aggregate.py"))
    inputs, outputs = [], []
    settings = [libs, getattr(args,"identity_candidate_axis_event_id",None),
                getattr(args,"identity_candidate_axis_proposal",None)]
    for n in libs:
        prefix = core.get_demux_prefix(n)
        name = f"lib{n}.candidate_axis_"
        decisions = root / "decisions" / f"lib{n}.reconciled_cells.tsv.gz"
        pair = [paths["pairs"] / (name+s) for s in (
            "pair_source_audit.tsv", "pairs.tsv.gz", "pair_exclusions.tsv.gz", "pair_summary.tsv")]
        score = [paths["scorer"] / (name+s) for s in ("scores.tsv.gz","score_provenance.tsv")]
        pileup = [prefix+s for s in (".samples",".pileup_sites.tsv.gz",".pileup_obs.tsv.gz")]
        if stage == "pairs":
            inputs.extend([helper,helper.with_name("identity_reconciliation_common.py"),decisions,*pileup])
            inputs.extend(root / "metadata" / (s+".tsv") for s in
                          ("library_expected_genotypes","global_biological_lines","global_donors"))
            inputs.append(decision_validation_path(root))
            outputs.extend(pair)
        elif stage == "score":
            inputs.extend([agg_helper, scorer, *pileup, pair[1],pair[3]])
            outputs.extend(score)
        elif stage == "aggregate":
            inputs.extend([agg_helper, helper, helper.with_name("identity_reconciliation_common.py"), scorer,
                           decisions, decision_validation_path(root), *pileup, *pair, *score])
            inputs.extend(root / "metadata" / (name + ".tsv") for name in
                          ("library_expected_genotypes", "global_biological_lines", "global_donors"))
        else:
            raise ValueError(f"Unknown candidate stage {stage}")
        settings.append(core._candidate_axis_frozen_parameters(args,n))
    if stage == "aggregate":
        outputs = [paths["aggregate"] / ("candidate_axis_"+suffix) for suffix in
                   ("cell_scores.tsv.gz","event_summary.tsv","event_strata_summary.tsv","event_scope_summary.tsv",
                    "applied_vs_retained_contrast.tsv","pair_exclusions.tsv.gz","provenance.tsv","run_summary.tsv","output_manifest.tsv")]
    if not outputs:
        raise ValueError("A candidate evidence stage requires at least one library")
    receipt = paths[{"pairs":"pairs","score":"scorer","aggregate":"aggregate"}[stage]] / (
        f"lib{libs[0]}.{stage}.receipt.json" if stage != "aggregate" else "candidate_axis_aggregate.receipt.json")
    return dict(method="candidate_axis_"+stage+"_v1",settings=settings,
                inputs=list(map(str,inputs)),outputs=list(map(str,outputs)),receipt=str(receipt))


def verified_axis_generation(directory):
    """Check the frozen aggregate and the scoring inputs behind its member tables."""
    root = Path(directory)
    try:
        record = json.loads((root / "generation.json").read_text())
        inputs = snapshot(record["source_files"])
        if (not inputs or inputs != record["source_files"] or
                digest([record["method"], record["settings"], inputs]) != record["key"]):
            return False
        expected = record["outputs"]
        return ({"candidate_axis_cell_scores.tsv.gz", "candidate_axis_pair_exclusions.tsv.gz"} <= expected.keys()
                and all(table_digest(root/name) == value for name, value in expected.items()))
    except (OSError, EOFError, ValueError, TypeError, KeyError):
        return False


def aggregate_generation(spec):
    try:
        signature=key(spec)
        root=Path(spec["receipt"]).parent / ".generations" / signature
        record=json.loads((root/"generation.json").read_text())
        expected={Path(path).name for path in spec["outputs"]}
        if record["key"] == signature and set(record["outputs"]) == expected and verified_axis_generation(root):
            return root
    except (OSError,KeyError,ValueError,EOFError):
        pass
    return None


def pin_aggregate(spec, view):
    """Pin complete immutable tables for one finalizer, independent of future cohort selections."""
    generation=aggregate_generation(spec)
    if generation is None:
        if not is_current(spec):
            raise ValueError("Candidate aggregate inputs or outputs changed during publication")
        receipt=json.loads(Path(spec["receipt"]).read_text())
        generations=Path(spec["receipt"]).parent / ".generations"
        generations.mkdir(exist_ok=True)
        staging=Path(tempfile.mkdtemp(prefix="build-",dir=generations))
        generation=generations/receipt["key"]
        try:
            for src,value in receipt["outputs"].items():
                dest=staging/Path(src).name
                shutil.copyfile(src,dest)
                if table_digest(dest)!=value:
                    raise ValueError("Candidate evidence changed while pinning")
            sources = snapshot(spec["inputs"])
            if digest([spec["method"], spec["settings"], sources]) != receipt["key"]:
                raise ValueError("Candidate scoring inputs changed while pinning")
            atomic(staging/"generation.json",dict(key=receipt["key"], method=spec["method"],
                  settings=spec["settings"], source_files=sources, outputs={
                Path(path).name:v for path,v in receipt["outputs"].items()}))
            if generation.exists():
                # A damaged generation retains its history for diagnosing the failed check.
                os.rename(generation,generations/("damaged-"+staging.name))
            os.rename(staging,generation)
        finally:
            if staging.is_dir():
                shutil.rmtree(staging)
    pin_directory(generation, view)
    return generation


def report_spec(row, root, renderer, *, skipped=False):
    def present(path):
        return Path(path).is_file() and Path(path).stat().st_size > 0

    prefix = row["primary_prefix"]
    if not present(prefix + ".contam_rate") and present(row["compat_prefix"] + ".contam_rate"):
        prefix = row["compat_prefix"]
    inputs = [renderer, prefix + ".contam_rate", prefix + ".contam_prof", __file__, Path(__file__).with_name("orchestrator_jobs.py")]
    if row["arm_key"] not in {"", "NA"}:
        inputs.extend(prefix + suffix for suffix in (
            ".assignments", ".decontam.assignments", ".identity_ambient_arm.tsv", ".cell_source_profile.tsv"))
    else:
        choices = [prefix + ".decontam.assignments",prefix + ".assignments",row["demux_prefix"] + ".assignments"]
        inputs.append(next((p for p in choices if present(p)),choices[-1]))
    status = Path(root) / "contam_r/status" / f"{row['condition_slug']}.lib{row['library']}.tsv"
    outputs = [row["output_prefix"] + suffix for suffix in (".contam.pdf",".contam.png",".contam.stats")]
    outputs.append(str(status))
    inputs=list(map(str,inputs))
    if skipped:
        inputs=[p for p in inputs if Path(p).is_file()]
        outputs=[str(status)]
    profile_path=os.environ.get("CELLBOUNCER_RUN_PARAMETERS")
    module=json.loads(Path(profile_path).read_text())["project"]["AMBIENT_R_MODULE"] if profile_path else ""
    return dict(method="contam_R_report_v1", settings=[dict(row),module,skipped], inputs=inputs,
                outputs=outputs, receipt=str(status.with_suffix(".receipt.json")))


def legacy_render_spec(spec_path, manifest_path, plotter):
    config=json.loads(Path(spec_path).read_text())
    root=Path(config["plot_root"])
    with open(manifest_path,newline="",encoding="utf-8") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    inputs=[str(plotter),__file__,str(Path(__file__).with_name("orchestrator_jobs.py"))]
    for row in rows:
        status=root/"contam_r/status"/f"{row['condition_slug']}.lib{row['library']}.tsv"
        possibilities = [status, row["demux_prefix"]+".assignments"]
        for prefix in (row["primary_prefix"], row["compat_prefix"]):
            possibilities.extend(prefix+suffix for suffix in (".contam_rate",".contam_prof",".assignments",
                ".decontam.assignments",".species_prof",".geometry_gate_audit.tsv",".contam_diagnostics.tsv"))
        inputs.extend(str(path) for path in possibilities if Path(path).is_file())
    data=root/"data"
    outputs=[p for p in data.glob("*.tsv") if p.name!="contam_r_tasks.tsv"]
    manifest=data/"plot_manifest.tsv"
    if manifest.exists():
        with manifest.open(newline="") as f:
            outputs.extend(root / row["path"] for row in csv.DictReader(f,delimiter="\t"))
    return dict(method="legacy_ambient_render_v1",settings=[config,rows],inputs=inputs,
                outputs=list(map(str,outputs)),receipt=str(data/"legacy_render_receipt.json"))


def wrap(body, spec, helper):
    command = shlex.join(["python3", "-B", str(helper)])
    payload = json.dumps(spec,separators=(",",":"))
    lock=shlex.quote(spec["receipt"]+".lock")
    parent=shlex.quote(str(Path(spec["receipt"]).parent))
    return (f"mkdir -p -- {parent}\nexec 7>{lock}\nflock -x 7\n"
            f"""contract_dir=$(mktemp -d)\ntrap 'rm -rf -- "$contract_dir"' EXIT\n"""
            f"""cat > "$contract_dir/spec" <<'IDENTITY_CONTRACT_JSON'\n{payload}\nIDENTITY_CONTRACT_JSON\n"""
            f'{command} --spec-file "$contract_dir/spec" --begin "$contract_dir/start"\n'
            + body + f'\n{command} --spec-file "$contract_dir/spec" --finish "$contract_dir/start"\n')


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--spec-file")
    source.add_argument("--report-manifest")
    source.add_argument("--legacy-render", nargs=3, metavar=("SPEC","MANIFEST","WORKER"))
    parser.add_argument("--index",type=int)
    parser.add_argument("--plot-root")
    parser.add_argument("--renderer")
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--begin")
    modes.add_argument("--finish")
    modes.add_argument("--record-skip",action="store_true")
    args = parser.parse_args()
    if args.spec_file:
        spec = json.loads(Path(args.spec_file).read_text())
    elif args.legacy_render:
        spec=legacy_render_spec(*args.legacy_render)
    else:
        with open(args.report_manifest, newline="", encoding="utf-8") as manifest:
            rows = list(csv.DictReader(manifest, delimiter="\t"))
        if args.index < 1 or args.index > len(rows):
            raise SystemExit("R report index outside its frozen manifest")
        spec = report_spec(rows[args.index-1],args.plot_root,args.renderer,skipped=args.record_skip)
    current = key(spec)
    if args.record_skip:
        atomic(spec["receipt"],{"key":current,"outputs":snapshot(spec["outputs"])})
    elif args.begin:
        Path(args.begin).write_text(current)
        Path(spec["receipt"]).unlink(missing_ok=True)
    else:
        if Path(args.finish).read_text() != current:
            raise SystemExit("Identity evidence inputs changed before publication")
        atomic(spec["receipt"],{"key":current,"outputs":snapshot(spec["outputs"])})
        if spec.get("pin_view"):
            pin_aggregate(spec,spec["pin_view"])
