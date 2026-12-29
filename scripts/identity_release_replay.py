"""Bounded orchestrator recovery from a verified, already published identity release."""
from contextlib import nullcontext
from copy import copy
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path

from identity_file_checks import FileVerificationRequired, planning_reads
from identity_release_receipts import RECEIPT, require_current_final, require_validated_decisions

STAGE = "IDENTITY_RELEASE_REPLAY"
NN_STAGE = "IDENTITY_PLOIDY_REFRESH"


def published_receipt(root):
    """Read exactly one small manifest from one immutable generation."""
    aggregate = root / "aggregate"
    current = aggregate / ".identity_releases/current"
    generation = current.resolve(strict=True)
    receipt = generation / "aggregate" / RECEIPT
    if (aggregate / RECEIPT).resolve(strict=True) != receipt:
        raise ValueError(f"Published receipt does not point to the selected generation: {aggregate}")
    content = receipt.read_bytes()
    data = json.loads(content)
    if data.get("version") != 1 or data["source"].get("version") != 2 or not data.get("products"):
        raise ValueError(f"Unrecognized or incomplete published release at {receipt}")
    if current.resolve(strict=True) != generation:
        raise ValueError("The published generation changed during inspection; repeat the preview")
    return data, hashlib.sha256(content).hexdigest(), generation


def figure_publication(root):
    """Locate the input publication for rendering, including older flat signed exports."""
    marker = root / "aggregate" / RECEIPT
    current = root / "aggregate/.identity_releases/current"
    if current.is_symlink() or current.exists():
        if not marker.exists() and current.resolve(strict=True).name.startswith("legacy-"):
            return None
        return published_receipt(root)
    if not marker.is_file():
        return None
    content = marker.read_bytes()
    data = json.loads(content)
    if data.get("version") != 1 or data.get("source", {}).get("version") != 2 or not data.get("products"):
        raise ValueError(f"Invalid published figure inputs: {marker}")
    return data, hashlib.sha256(content).hexdigest(), root


def preserve_prior_release(stage, expected):
    """Keep the complete pre-change report, assignments, and receipt under their original signature."""
    from identity_release_receipts import _copy_member
    stage = Path(stage)
    source = (stage.parent.parent / "current").resolve(strict=True) / "aggregate"
    receipt = source / RECEIPT
    if hashlib.sha256(receipt.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Policy replay predecessor changed: {receipt}")
    record = json.loads(receipt.read_bytes())
    for original, snapshot in (("identity_assignments.tsv.gz", "identity_prior_assignments.tsv.gz"),
                               ("identity_review_needed.tsv.gz", "identity_prior_review_needed.tsv.gz")):
        if "aggregate/" + original not in record["products"]:
            raise ValueError(f"Required predecessor product absent from receipt: {original}")
        _copy_member(source / original, stage / snapshot)
    _copy_member(receipt, stage / "identity_prior_release_receipt.json")


def replay_plan(core, libraries, args):
    root = Path(args.identity_reconciliation_root).absolute()
    data, pin, generation = published_receipt(root)
    source = data["source"]
    expected_pin = getattr(args, "replay_from_saved_receipt", None)
    if expected_pin is not None and expected_pin != pin:
        raise ValueError(f"Expected published receipt {expected_pin}, found {pin} in {generation}")
    if (sorted(libraries) != source["libraries"] or args.identity_evidence_mode != source["mode"]
            or source["decisions"] != str(root / "decisions")):
        raise ValueError(f"Replay requires the published scope {source['libraries']} and mode {source['mode']} "
                         f"under {source['decisions']}")
    if args.identity_require_mt:
        decisions = json.loads((root / "decisions/reconciliation_manifest.json").read_text())
        if not decisions.get("required_native_mt"):
            raise ValueError("The selected release did not require native mitochondrial scoring")
    for n in libraries:
        if str(Path(core.get_demux_prefix(n) + ".assignments").absolute()) not in source["files"]:
            raise ValueError(f"Selected demux root does not match the published release for lib{n}")
    stage = (getattr(args, "stage", None) or STAGE).strip().upper()
    if args.identity_review_input or args.force:
        raise ValueError(f"{stage} reuses the release's embedded reviews and application mode; "
                         "remove --identity-review-input and --force for checkpoint replay")
    if stage == NN_STAGE:
        return ploidy_refresh_plan(core, root, libraries, args, generation.name, pin)

    cutoff = None
    if source.get("ploidy_refresh_key"):
        cutoff = source.get("release_nn_tetraploid_min")
        if cutoff is None:
            # Legacy score imports never recorded the model's cutoff in the
            # release; recover it from the source already identified by the score receipt.
            from evidence_files import raw_digest
            from identity_ploidy_candidates import model_tetraploid_cutoff
            markers = [(Path(p), sha) for p, sha in source["files"].items() if Path(p).name == "inference_receipt.json"]
            if len(markers) != 1 or raw_digest(markers[0][0]) != markers[0][1]:
                raise ValueError("Cannot verify the source model of the published ploidy scores")
            inputs = json.loads(markers[0][0].read_bytes())["inputs"]
            models = [Path(args.ploidy_nn_weights)] if args.ploidy_nn_weights else []
            if inputs.get("score_archive"):
                models.append(Path(inputs["score_archive"]).with_name("ploidy_nn_weights.pt"))
            for model in dict.fromkeys(models):
                if model.is_file() and raw_digest(model) == inputs["weights_sha256"]:
                    cutoff = model_tetraploid_cutoff(model)
                    break
            else:
                raise ValueError("Supply the matching --ploidy-nn-weights to recover the published model's cutoff")
    return _replay_with_plots(core, root, libraries, args, source, generation.name, pin, cutoff)


def _replay_with_plots(core, root, libraries, args, source, generation, pin, cutoff):
    graph, generation, pin = _checkpoint_plan(core, root, libraries, args, source, generation, pin, cutoff)
    if graph.jobs and not getattr(args, "donor_inventory_only", False):
        core.finish_plot_plan(graph, args, libraries)
    return graph, generation, pin


def published_nomination_pin(root, source):
    """Return the original nomination source, which may predate the immediate predecessor."""
    from identity_targeted_requests import published_layers
    layers = published_layers(root, source)
    return layers[-1][0] if layers else None


def _checkpoint_plan(core, root, libraries, args, source, generation, pin, cutoff):
    from identity_plan_preview import JobPlan
    from identity_reconciliation import CAPTURE_DONOR_RELEASE_SCHEMAS, FINAL_SCHEMA_VERSION, PREVIOUS_RELEASE_SCHEMA

    graph = JobPlan()
    action = "reclassify published rows and validate canonical exports"
    method = source.get("donor_release_method")
    from identity_targeted_requests import SCOPE, current_inventory, add_inventory_planner, load_plan, add_measurement_jobs
    measured_pin = published_nomination_pin(root, source)
    # Earlier inventories did not check every nominated missing same-pair assay outcome.
    requires_nominations = method in CAPTURE_DONOR_RELEASE_SCHEMAS and method != PREVIOUS_RELEASE_SCHEMA and not current_inventory(source)
    copy_path = getattr(args, "identity_copy_controls", None)
    from identity_release_receipts import copy_control_binding
    if copy_path:
        selected_copy = copy_control_binding(copy_path, expected_sha=getattr(args, "_copy_manifest_sha256", None))
        args._copy_manifest_sha256 = selected_copy["manifest_sha256"]
    else:
        selected_copy = source.get("copy_controls")
    if (method == FINAL_SCHEMA_VERSION and selected_copy == source.get("copy_controls") and not requires_nominations
            and source.get("direct_comparison_applied") is True
            and source.get("release_nn_tetraploid_min") == cutoff):
        action = "verify existing release and finish its canonical validation"
        cache = root / "timing/verified_file_generations.json"
        try:
            with planning_reads(cache):
                require_current_final(root / "aggregate")
                validation = require_validated_decisions(root, libraries, source["mode"],
                                                        require_mt=args.identity_require_mt)
                if validation.get("final_release_sha256") == pin and published_receipt(root)[1] == pin:
                    return graph, generation, pin
        except (FileVerificationRequired, OSError, ValueError):
            pass  # Confirm the publication and any interrupted validation on the worker.

    args._release_replay_pin = pin
    args._release_nn_threshold = cutoff
    details = {"source_generation": generation, "source_receipt_sha256": pin, "action": action}
    if selected_copy:
        details["copy_control_libraries"] = sorted(selected_copy["libraries"])
        details["copy_control_manifest_sha256"] = selected_copy["manifest_sha256"]
    if source.get("ploidy_refresh_key"):
        details.update(score_generation=source["ploidy_refresh_key"], release_nn_tetraploid_min=cutoff,
                       identity_release_directory=str(root), prior_release_retained=True)
    parents = []
    if requires_nominations:
        try:
            plan = load_plan(root, pin, SCOPE)
        except FileNotFoundError:
            from identity_targeted_requests import _base
            # Only an absent inventory defers planning. A published plan with
            # a missing signed input cannot authorize work against that input.
            if (_base(root, pin, SCOPE) / "plan.json").exists():
                raise
            add_inventory_planner(graph, core, args, root, generation, pin, libraries, cutoff)
            return graph, generation, pin
        if getattr(args, "donor_inventory_only", False):
            add_measurement_jobs(JobPlan(), core, args, root, plan)
            print(f"Verified per-library inventory: {root}/targeted_donor_comparisons/{pin}/{SCOPE}/plan.json")
            return graph, generation, pin
        parents = add_measurement_jobs(graph, core, args, root, plan)
        args._donor_repair_scope = SCOPE
        details.update(donor_repair_scope=SCOPE, action="adjudicate using the measured nominated comparisons and validate exports")
    elif getattr(args, "donor_inventory_only", False):
        return graph, generation, pin
    elif measured_pin:
        args._donor_repair_scope = SCOPE
        details.update(donor_repair_scope=SCOPE, measurement_source_sha256=measured_pin)
    graph.add("identity_release_replay", libraries=libraries, afterok=parents, details=details,
              build=lambda resolve: core.generate_identity_finalize_script(libraries, args, checkpoint_only=True))
    return graph, generation, pin


def ploidy_refresh_plan(core, root, libraries, args, source_generation, pin):
    from evidence_files import json_digest
    from identity_ploidy_candidates import model_tetraploid_cutoff
    from identity_plan_preview import JobPlan
    from orchestrator_jobs import (generate_identity_ploidy_refresh_script, generate_ploidy_refresh_script,
                                   ploidy_refresh_complete, ploidy_refresh_inputs)

    if args.ploidy_nn_qc_only:
        raise ValueError("The published cohort requires ploidy scores for unfiltered cells")
    archive = getattr(args, "ploidy_score_archive", None)
    inputs = ploidy_refresh_inputs(args.ploidy_nn_h5ad, args.ploidy_nn_weights, libraries, archive)
    key = json_digest(inputs)
    cutoff = model_tetraploid_cutoff(args.ploidy_nn_weights)
    work = root / "ploidy_refresh" / key
    scores = work / "scores"
    refreshed = work / ("from-" + pin) / "identity_reconciliation"
    print(f"Refreshed identity release directory: {refreshed}", flush=True)

    graph = JobPlan()
    parents = []
    if not ploidy_refresh_complete(scores, inputs):
        score_source = {"score_archive": inputs["score_archive"]} if archive else {"h5ad": inputs["h5ad"][0]}
        parents.append(graph.add("ploidy_score_import" if archive else "ploidy_nn_refresh", libraries=libraries,
                       details={**score_source, "weights_sha256": inputs["weights_sha256"],
                                "score_directory": str(scores), "ploidy_evidence_policy": inputs["policy"]},
                       build=lambda resolve: generate_ploidy_refresh_script(args, inputs, scores)))
    pointer = refreshed / "aggregate/.identity_releases/current"
    if pointer.is_symlink() and not ((pointer / "aggregate" / RECEIPT).is_file()
                                     or pointer.resolve(strict=True).name.startswith("legacy-")):
        raise ValueError(f"Incomplete published refresh generation: {pointer}")
    scoped = copy(args)
    scoped.identity_reconciliation_root = str(refreshed)
    scoped.reconciliation_figure_root = str(refreshed / "plots")
    if (pointer / "aggregate" / RECEIPT).is_file():
        receipt, digest, refresh_generation = published_receipt(refreshed)
        source = receipt["source"]
        if source.get("ploidy_refresh_key") != key or source.get("ploidy_refresh_source_sha256") != pin:
            raise ValueError(f"The existing refresh does not match this source release and ploidy model: {refreshed}")
        if parents:
            raise ValueError(f"Published refresh has lost its bound NN scores: {scores}")
        # Reclassify the actual refreshed publication, preserving its existing
        # scores and decisions. Its parent is only the namespace's original key.
        return _replay_with_plots(core, refreshed, libraries, scoped, source,
                                  refresh_generation.name, digest, cutoff)

    if getattr(args, "donor_inventory_only", False):
        raise ValueError("This ploidy refresh has no published assessment to inventory")
    graph.add("identity_ploidy_refresh", libraries=libraries, afterok=parents,
              details={"source_generation": source_generation, "source_receipt_sha256": pin,
                       "identity_release_directory": str(refreshed)},
              build=lambda resolve: generate_identity_ploidy_refresh_script(args, libraries, scores, key, pin))
    core.finish_plot_plan(graph, scoped, libraries)
    return graph, source_generation, pin


def run(core, libraries, args):
    from identity_submission import claim
    with (claim(core.AGGREGATE_ROOT, wait_for_reports=False) if args.submit else nullcontext()) as dispatch:
        if dispatch:
            writers = sorted(set(dispatch.predecessors) | set(dispatch.state["deferred"].values()))
            if writers:
                raise ValueError("Identity work is already active for this analysis: " + ", ".join(writers))
        graph, generation, pin = replay_plan(core, libraries, args)
        stage = (getattr(args, "stage", None) or STAGE).strip().upper()
        print(f"{stage}: published generation {generation}; source receipt {pin}")
        print(json.dumps(graph.describe(), indent=2, sort_keys=True), flush=True)
        if getattr(args, "replay_from_saved_receipt", None) is not None and graph.jobs:
            if ([job.name for job in graph.jobs] != ["identity_release_replay", "plots"]
                    or any(job.array or job.deferred or job.optional or job.per_task for job in graph.jobs)
                    or graph.jobs[0].dependencies(str)
                    or graph.jobs[1].parents["afterok"] != (graph.jobs[0].id,)):
                raise ValueError("The plan exceeds the requested saved-evidence replay and final plots")
        if args.submit and graph.jobs:
            if stage == NN_STAGE or any(job.name.startswith("identity_donor_") for job in graph.jobs):
                from identity_chain_timing import accepted, save
                jobs = {}
                def track(job, job_id, script):
                    jobs[job.name] = job_id
                    directory = Path(args.identity_reconciliation_root) / "timing" / next(iter(jobs.values()))
                    if job.array:
                        save(directory, str(job_id), {"job": str(job_id), "script": Path(script).name,
                            "array": ",".join(map(str, job.array))})
                    else:
                        accepted(directory, job_id, script)
                    if job.name == "identity_donor_inventory":
                        save(directory, "continuation_" + str(job_id),
                             {"journal":str(dispatch.root), "job":str(job_id), "script":Path(script).name})
                    save(directory, "submitted", jobs)
                    if len(jobs) == len(graph.jobs):
                        save(directory, "dispatched", jobs)
                        print(f"Chain timing: orchestrate_tetraploid_swap.py --identity-chain-status {directory}")
                graph.execute(core, on_accepted=track)
            else:
                graph.execute(core)
    return 0


def require_replay_input(root, libraries, mode, pin, require_mt):
    from identity_reconciliation import FINAL_SCHEMA_VERSION
    root = Path(root)
    receipt, observed, _ = published_receipt(root)
    if observed != pin:
        raise ValueError("The published identity release changed after planning; preview the current generation")
    if receipt["source"].get("donor_release_method") != FINAL_SCHEMA_VERSION:
        require_validated_decisions(root, libraries, mode, require_mt=require_mt)
    elif require_mt and not json.loads((root / "decisions/reconciliation_manifest.json").read_text()).get("required_native_mt"):
        raise ValueError("The current identity decisions did not require native mitochondrial scoring")


def validate_staged(generation, spec_path):
    """Reuse authenticated preliminary checks and validate all new release exports."""
    from evidence_files import atomic_json, persistent_stamp, raw_digest
    from identity_reconciliation_common import read_tsv, write_tsv
    from validate_identity_reconciliation import FAIL_FIELDS, SUMMARY_FIELDS, validate_downstream_safe_exports
    generation = Path(generation)
    command = json.loads(Path(spec_path).read_text())
    root = Path(command[command.index("--final-root") + 1])
    directory = generation / "release_validation"
    directory.mkdir(exist_ok=True)
    marker_path = directory / "validated_decisions.json"
    marker_path.unlink(missing_ok=True)
    signed = json.loads((generation / "aggregate" / RECEIPT).read_text())
    source = signed["source"]
    libraries, mode = source["libraries"], source["mode"]
    decisions = root / "decisions"
    if (Path(source["decisions"]) != decisions or
            (generation / "decisions").resolve(strict=True) != decisions.resolve(strict=True)):
        raise ValueError("The staged release does not reference the authenticated decisions")
    original = root / "validation" / "validated_decisions.json"
    original_sha = raw_digest(original)
    prior = require_validated_decisions(root, libraries, mode)
    preliminary = root / "validation/decision_validation_summary.tsv"
    recorded = prior["files"]
    required = [preliminary, *(decisions / f"lib{n}.reconciled_cells.tsv.gz" for n in libraries)]
    if any(not recorded.get(str(path)) for path in required):
        raise ValueError("The preliminary validation receipt does not authenticate every decision table and its summary")
    if raw_digest(preliminary) != recorded[str(preliminary)]:
        raise ValueError("The preliminary validation summary differs from its recorded digest")
    summaries = read_tsv(str(preliminary))
    if not summaries or any(row.get("status") != "PASS" or row.get("n_failures") != "0" for row in summaries):
        raise ValueError("Replay requires a passing preliminary decision validation summary")
    gather = "aggregate/final_identity_assessment_inputs.json"
    if gather in signed["products"]:
        from identity_release_receipts import verify_replayed_assessment_worker
        gathered = json.loads((generation / gather).read_text())
        for library in libraries:
            verify_replayed_assessment_worker(str(root), library, gathered)

    figures = generation / "release_figures"
    if not figures.is_dir():
        figures = Path(command[command.index("--figure-root") + 1])
    workers = int(command[command.index("--workers") + 1])
    failures, final_checks = validate_downstream_safe_exports(
        str(generation), libraries, evidence_mode=mode, figure_root=str(figures),
        workers=workers, authenticated_decision_keys=True)
    summaries.extend(final_checks)
    shutil.copyfile(preliminary, directory / preliminary.name)
    write_tsv(str(directory / "validation_summary.tsv"), summaries, SUMMARY_FIELDS)
    write_tsv(str(directory / "validation_failures.tsv"), failures, FAIL_FIELDS)
    report = ["# Identity reconciliation validation", "", f"Evidence mode: {mode}",
              f"Reused preliminary validation: {original_sha}", f"Failures: {len(failures)}", ""]
    report.extend(f"- {row['status']} {row['check']}: {row['n_failures']} failure(s) {row['detail']}"
                  for row in summaries)
    (directory / "validation_report.md").write_text("\n".join(report) + "\n")
    if failures or any(row["status"] == "FAIL" for row in final_checks):
        from collections import Counter
        diagnostics = root / "replay_failures" / generation.name
        diagnostics.mkdir(parents=True, exist_ok=True)
        for name in ("validation_failures.tsv", "validation_summary.tsv"):
            _copy_report(directory / name, diagnostics / name)
        counts = Counter(row["check"] for row in failures)
        raise ValueError(f"Canonical replay validation failed: {dict(sorted(counts.items()))}. "
                         f"Full reports: {diagnostics}")
    # A validation writer owns a separate lock from the release writer. Refuse
    # to attest a different decision-validation generation if it moved mid-pass.
    require_validated_decisions(root, libraries, mode)
    snapshot = directory / "preliminary_validation_receipt.json"
    shutil.copyfile(original, snapshot)
    if raw_digest(snapshot) != original_sha or raw_digest(original) != original_sha:
        raise ValueError("The preliminary validation receipt changed during replay validation")
    files = dict(recorded)
    stamps = dict(prior.get("file_stamps", {}))
    for name in ("decision_validation_summary.tsv", "validation_summary.tsv", "validation_failures.tsv"):
        old_path = str(root / "validation" / name)
        files.pop(old_path, None)
        stamps.pop(old_path, None)
        new_path = directory / name
        files[str(new_path)] = raw_digest(new_path)
        stamps[str(new_path)] = persistent_stamp(new_path)
    receipt = dict(prior, libraries=sorted(libraries), files=files, file_stamps=stamps,
                   preliminary_validation_sha256=original_sha,
                   downstream_validator_sha256=raw_digest(Path(__file__).with_name("validate_identity_reconciliation.py")),
                   final_release_sha256=raw_digest(generation / "aggregate" / RECEIPT))
    atomic_json(marker_path, receipt)


def _copy_report(source, target):
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as tmp:
        scratch = Path(tmp.name)
    try:
        shutil.copyfile(source, scratch)
        shutil.copymode(source, scratch)
        os.replace(scratch, target)
    finally:
        scratch.unlink(missing_ok=True)


def _publish_validation(root, generation, observed):
    """Publish the exact validated reports, recording their canonical file stamps last."""
    from evidence_files import atomic_json, persistent_stamp, raw_digest
    from final_identity_assessment import owned_lock
    directory = generation / "release_validation"
    marker = json.loads((directory / "validated_decisions.json").read_text())
    if marker.get("final_release_sha256") != observed:
        raise ValueError("The staged validation belongs to a different identity generation")
    output = root / "validation"
    with owned_lock(output, "validation"):
        for name in ("decision_validation_summary.tsv", "validation_summary.tsv", "validation_failures.tsv",
                     "validation_report.md"):
            source = directory / name
            target = output / name
            source_key = str(source.absolute())
            if name != "validation_report.md" and raw_digest(source) != marker["files"][source_key]:
                raise ValueError(f"Staged validation report changed: {source}")
            _copy_report(source, target)
            if source_key in marker["files"]:
                marker["files"][str(target.absolute())] = marker["files"].pop(source_key)
                marker["file_stamps"].pop(source_key, None)
                marker["file_stamps"][str(target.absolute())] = persistent_stamp(target)
        atomic_json(output / "validated_decisions.json", marker)


def _validated_candidate(generation, digest):
    from evidence_files import raw_digest
    directory = generation / "release_validation"
    try:
        marker = json.loads((directory / "validated_decisions.json").read_text())
        if marker["final_release_sha256"] != digest:
            return False
        for name in ("decision_validation_summary.tsv", "validation_summary.tsv", "validation_failures.tsv"):
            report = directory / name
            if marker["files"][str(report)] != raw_digest(report):
                return False
        return (directory / "validation_report.md").is_file()
    except (KeyError, OSError, ValueError, TypeError):
        return False


def validate_replay(root, atac_root, libraries, mode, pin, validation_spec):
    """Validate and attest only the release derived from this submission's pin."""
    from final_identity_assessment import owned_lock
    from identity_reconciliation import FINAL_SCHEMA_VERSION
    from identity_release_receipts import record_replayed_identity_stage
    root = Path(root)
    with owned_lock(root / "decisions", "reconcile"), owned_lock(root / "aggregate"):
        receipt, observed, generation = published_receipt(root)
        source = receipt["source"]
        if (source.get("donor_release_method") != FINAL_SCHEMA_VERSION
                or (observed != pin and source.get("replayed_from_receipt_sha256") != pin)
                or source["libraries"] != sorted(libraries) or source["mode"] != mode):
            raise ValueError("The current publication is not the pinned replay result")
        require_current_final(root / "aggregate")
        if not _validated_candidate(generation, observed):
            # A pre-existing v10 release can lack our staged validation (e.g. it
            # came from the regular assessment route or an interrupted recovery).
            validate_staged(generation, validation_spec)
        if mode == "rna-atac" and not source.get("ploidy_refresh_key"):
            # Projected refreshes retain native evidence from the source run and
            # do not produce a second set of ATAC pipeline stage receipts.
            gather = "aggregate/final_identity_assessment_inputs.json"
            gathered = json.loads((root / gather).read_text()) if gather in receipt["products"] else {}
            for library in libraries:
                record_replayed_identity_stage(str(root), atac_root, library, gathered)
        figure_source = generation / "release_figures"
        if figure_source.is_dir():
            validator = json.loads(Path(validation_spec).read_text())
            destination = Path(validator[validator.index("--figure-root") + 1])
            for name in ("identity_reconciliation_joint_supported_held_transitions.png",
                         "identity_assignment_status.png", "identity_line_changes.png",
                         "A8_final_identity_assessment.png"):
                figure = figure_source / name
                if figure.is_file() and figure.stat().st_size:
                    destination.mkdir(parents=True, exist_ok=True)
                    _copy_report(figure, destination / name)
        _publish_validation(root, generation, observed)
        validation = require_validated_decisions(root, libraries, mode)
        if validation.get("final_release_sha256") != observed:
            raise ValueError("Validation did not authenticate this published identity release")
        print(f"Validated published identity release {observed}", flush=True)
