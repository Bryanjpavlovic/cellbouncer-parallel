"""Use saved fixed-profile donor comparisons as physical controls in diploid-only captures."""
import hashlib
import json
import re
from pathlib import Path

import final_identity_assessment as assessment
from identity_replay_context import active as replay_active
from identity_assay_evidence import _genotype_expectation_key, release_pair_votes
from identity_direct_comparison import (
    _axis_evidence, _both_assays_support_copy_winner, _combine_axis, _oriented_vote, _pair,
    copy_nomination_proof, decision_trace, dosage_pair,
)
from identity_reconciliation_common import (
    DEMUX_BASELINE_RETENTION, _diploid_capture_rivals, canonical_genotype, capture_barcode_key,
    donor_components,
)

TAG = "VERIFIED_ARCHIVED_COPY_CONTROLS"
REPLAY_TAG = "SAVED_COPY_CONTROLS_PROVENANCE_NOT_VERIFIED"
BASELINE_REQUALIFIED = "DEMUX_BASELINE_REQUALIFIED_WITH_ARCHIVED_COPY_CONTROLS"
FORMAT = "identity_copy_controls_v1"


def load_copy_manifest(path):
    if path is None:
        return {}
    payload = json.loads(Path(path).read_text())
    if payload.get("schema") != FORMAT or not isinstance(payload.get("libraries"), dict) or not payload["libraries"]:
        raise ValueError(f"Invalid copy-control manifest: {path}")
    for library, spec in payload["libraries"].items():
        if not re.fullmatch(r"lib[1-9][0-9]*", library):
            raise ValueError(f"Invalid copy-control capture: {library}")
        path_fields = ("manifest", "native_directory") if replay_active() else ("manifest", "worker_store", "native_directory")
        for field in path_fields:
            if not isinstance(spec.get(field), str) or not Path(spec[field]).is_absolute():
                raise ValueError(f"{library}: expected absolute path for {field}")
        if replay_active():
            continue
        hashes = spec.get("score_sha256", {})
        if set(hashes) != {"rna", "atac"} or not all(
            isinstance(x, str) and re.fullmatch(r"[a-f0-9]{64}", x)
            for x in (*hashes.values(), spec.get("worker_sha256"), spec.get("manifest_sha256"))
        ) or not isinstance(spec.get("producer"), str) or not spec["producer"]:
            raise ValueError(f"{library}: invalid copy-control evidence identifiers")
    return payload["libraries"]


def _native_paths(library, spec, source):
    # The copy panel can belong to an earlier release. Match its authenticated
    # original measurements to this capture's active assessment, not a release name.
    if not source or set(source.get("scores", {})) != {"rna", "atac"}:
        raise ValueError(f"{library}: expected original RNA and ATAC score sources for copy controls")
    if replay_active():
        paths = {assay: Path(spec["native_directory"]) / assay / f"{library}.final_call_axis_scores.tsv.gz"
                 for assay in ("rna", "atac")}
        for path in paths.values():
            with path.open("rb"):
                pass
        return paths
    for filename in sorted(Path(spec["worker_store"]).glob("scores-*/receipt.json")):
        raw = filename.read_bytes()
        if hashlib.sha256(raw).hexdigest() == spec["worker_sha256"]:
            worker = json.loads(raw)
            break
    else:
        raise ValueError(f"{library}: original copy-control worker receipt unavailable")
    if worker["spec"]["lib"] != library or any(
        not digest or worker["products"].get(f"{assay}/{library}.final_call_axis_scores.tsv.gz") != digest
        for assay, digest in source["scores"].items()
    ):
        raise ValueError(f"{library}: expanded copy controls and current assessment use different measurements")
    paths = {}
    for assay, digest in spec["score_sha256"].items():
        directory = Path(spec["native_directory"]) / assay
        marker = json.loads((directory / "scoring.json").read_text())
        expected = dict(assay=assay, manifest=spec["manifest_sha256"], source_receipt=spec["worker_sha256"],
                        method=spec["producer"])
        if marker.get("inputs") != expected or marker.get("output_sha256") != digest:
            raise ValueError(f"{library}: expanded {assay} scoring receipt differs from manifest")
        paths[assay] = directory / f"{library}.final_call_axis_scores.tsv.gz"
    return paths


def _eligible(row):
    warnings = row["direct_comparison_warning"].split("|")
    return (row["direct_comparison_status"] == "SUPPORTED" and row["direct_comparison_complete"] == "TRUE"
            and "NOMINATED_DONOR_COMPARISONS" in warnings
            and row["direct_diploid_comparison"] != "PASS"
            and len(donor_components(row["direct_comparison_winner"])) == 1)


def read_control_targets(library, spec):
    """Read the signed manifest once for both the native and expanded decisions."""
    targets = {}
    with assessment._score_rows(spec["manifest"], None if replay_active() else spec["manifest_sha256"]) as manifest:
        for record in manifest:
            key = capture_barcode_key(record["barcode"], library)
            if record["library"] != library or key[1] is None:
                raise ValueError(f"{library}: invalid capture barcode in copy-control manifest")
            anchor = canonical_genotype(record["final_donor_genotype"])
            name, endpoints = targets.setdefault(key, (anchor, set()))
            endpoint = canonical_genotype(record["donor_genotype"])
            if (not anchor or anchor != name or not endpoint or endpoint in endpoints
                    or record["candidate_scope_complete"] != "TRUE"):
                raise ValueError(f"{library}/{key}: inconsistent, duplicate or incomplete copy-control manifest entry")
            endpoints.add(endpoint)
    return targets


def defer_native_copy_controls(provider, barcode, library, retained, manifest):
    """An authenticated larger panel for this incumbent must participate in the decision."""
    entry = manifest.get(capture_barcode_key(barcode, library))
    provider.defer_native_copy_controls = bool(entry and entry[0] == canonical_genotype(retained))


def _expanded_votes(library, spec, paths, targets, rows):
    # Keep only the already-supported donor's copy controls; verify both score
    # files during the same sequential reads used to grade them.
    panels = {key: {} for key in targets}
    for assay, path in sorted(paths.items()):
        print(f"Checking archived {assay.upper()} copy controls for {library}", flush=True)
        seen = set()
        stream = assessment.score_groups(path, library, assay, None if replay_active() else spec["score_sha256"][assay])
        for n_cells, (barcode, models) in enumerate(stream, 1):
            if n_cells % 1000 == 0:
                print(f"{library} {assay.upper()}: read native comparisons for {n_cells:,} archived cells", flush=True)
            key = capture_barcode_key(barcode, library)
            if key not in targets:
                continue
            anchor = canonical_genotype(rows[key]["direct_comparison_winner"])
            if key in seen:
                raise ValueError(f"{library}/{barcode}: duplicate normalized archive barcode")
            seen.add(key)
            for model in (assessment.REFERENCE_MODEL, assessment.AMBIENT_MODEL, assessment.PAIRED_AMBIENT_MODEL):
                records = models.get(model, {})
                if model != assessment.PAIRED_AMBIENT_MODEL and set(records) != targets[key]:
                    raise ValueError(f"{library}/{barcode}: {assay} {model} controls differ from candidate manifest")
                if set(records) - targets[key] or any(
                    canonical_genotype(r["candidate_a"]) != name or canonical_genotype(r["candidate_b"]) != anchor
                    or canonical_genotype(r["final_donor_genotype"]) != anchor or r["candidate_scope_complete"] != "TRUE"
                    for name, r in records.items()
                ):
                    raise ValueError(f"{library}/{barcode}: expanded {assay} copy-control endpoints disagree")
            for rival in targets[key] - {anchor}:
                raw = models[assessment.REFERENCE_MODEL][rival]
                adjusted = models[assessment.AMBIENT_MODEL][rival]
                if assessment.number(adjusted.get("common_sites")) == 0:
                    adjusted = models.get(assessment.PAIRED_AMBIENT_MODEL, {}).get(rival, adjusted)
                sign = 1 if _genotype_expectation_key(anchor) < _genotype_expectation_key(rival) else -1
                panels[key].setdefault(rival, {})[assay] = tuple(
                    _oriented_vote(_axis_evidence(assessment, record, ambient=is_adjusted), sign)
                    for record, is_adjusted in ((raw, False), (adjusted, True)))
        if seen != targets.keys():
            raise ValueError(f"{library}: {assay} scores omit {len(targets.keys() - seen)} manifested cells")
    return panels


def _joint_measurements(archive, targeted):
    """Compare exact saved axes in their shared dosage orientation before combining them."""
    votes = dict(archive)
    for assay, new in targeted.items():
        if assay not in votes:
            votes[assay] = new
            continue
        combined = []
        if len(votes[assay]) != 2 or len(new) != 2:
            raise ValueError(f"{assay}: expected both raw and adjusted pair scores")
        for saved_axis, targeted_axis in zip(votes[assay], new):
            axis, conflict = _combine_axis(saved_axis, targeted_axis)
            if conflict:
                return None
            combined.append(axis)
        votes[assay] = tuple(combined)
    return votes


def apply_copy_panel(row, panel, provider, original_models, original_anchor, targeted=None):
    """Check authentic copy controls together with the active evidence for this donor."""
    if not _eligible(row) or provider.capture_ploidy_context != "DIPLOID_ONLY":
        return False
    winner = canonical_genotype(row["direct_comparison_winner"])
    winner_key = _genotype_expectation_key(winner)
    roster = set(provider.capture_expected_genotypes)
    if winner not in roster or any(len(donor_components(g)) != 1 for g in roster):
        return False
    if set(panel) != _diploid_capture_rivals("|".join(sorted(roster))) - {winner}:
        return False
    nominated = getattr(provider, "nomination_sources", None)
    if nominated is None:
        return False
    previous_warnings = set(row["direct_comparison_warning"].split("|"))
    if replay_active():
        previous_warnings.discard(TAG)
    if "QUALIFIED_COPY_CONTROL_OPPOSITION" in previous_warnings:
        return False
    baseline = DEMUX_BASELINE_RETENTION in previous_warnings
    if baseline and (_genotype_expectation_key(original_anchor) != winner_key
                     or _genotype_expectation_key(provider.baseline_anchor) != winner_key):
        return False
    names = {_genotype_expectation_key(name): name for name in panel}
    nominees = {_genotype_expectation_key(name): name for name in sorted(nominated)}
    nominees.pop(winner_key, None)
    # Authenticate every current nominee for a formerly baseline-dependent donor.
    # Off-roster nominees can have a measured targeted or original contrast.
    for key, name in nominees.items():
        names.setdefault(key, name)
    required_mixtures = {key for key in nominees if len(key) == 2}
    winning_mixtures, winning_nominees = set(), set()
    nominee_proofs = {}
    warnings = previous_warnings | {REPLAY_TAG if replay_active() else TAG}
    single, mixture = [], []
    for rival_key, rival in sorted(names.items()):
        archived = panel.get(rival, {})
        if rival in panel and set(archived) != {"rna", "atac"}:
            return False
        active = (targeted or {}).get(dosage_pair(winner, rival), {})
        measures = _joint_measurements(archived, active)
        if measures is None:
            return False
        trace = {}
        grades = provider(winner, rival)
        side, conflict, adjusted, flags = _pair(
            assessment, original_models, original_anchor, winner, rival, grades,
            anchored_retention=baseline, targeted=measures, trace=trace)
        if (side == -1 and adjusted) or "QUALIFIED_DONOR_PAIR_RIGHT" in flags:
            return False
        warnings.update(flags - {"QUALIFIED_DONOR_PAIR_LEFT", "QUALIFIED_DONOR_PAIR_RIGHT", DEMUX_BASELINE_RETENTION})
        if baseline and any(g["adjusted"] == "QUALIFIED_RIGHT" for g in trace.values()):
            return False
        if side == 1 and adjusted and not conflict:
            if baseline and not _both_assays_support_copy_winner(trace, side):
                continue
            if rival_key in nominees:
                winning_nominees.add(rival_key)
                if baseline:
                    nominee_proofs[rival_key] = (winner, rival, side, trace)
            parts = donor_components(rival)
            strength = sum(g[mode] == "QUALIFIED_LEFT" for g in trace.values() for mode in ("raw", "adjusted"))
            item = (-strength, rival, (winner, rival, side, trace))
            if len(parts) == 1 and rival in roster:
                single.append(item)
            if len(parts) == 2:
                winning_mixtures.add(rival_key)
                if winner in parts and rival in panel:
                    mixture.append(item)
    if baseline and set(nominees) != winning_nominees:
        return False
    if not single or not mixture or not required_mixtures <= winning_mixtures:
        return False
    tested = set(row["direct_comparison_tested"].split("|")) - {"", "NA"}
    proof = json.loads(decision_trace("DIRECT_DIPLOID_CONTROLS", [min(single)[2], min(mixture)[2]]))
    if baseline:
        warnings.remove(DEMUX_BASELINE_RETENTION)
        warnings.update((BASELINE_REQUALIFIED, "BILATERAL_EXACT_COPY_CONTROLS", "DEMUX_RETENTION_ON_PARTIAL_COMPARISON"))
        evidence = copy_nomination_proof(nominated, winner, winner, [nominee_proofs[k] for k in sorted(nominee_proofs)])
        evidence["previous_warnings"] = sorted(previous_warnings)
        evidence["previous_decision"] = json.loads(row["direct_comparison_trace"])
        proof["copy_nomination_proof"] = evidence
    row.update(
        direct_diploid_comparison="PASS",
        direct_comparison_tested="|".join(sorted(tested | set(names.values()) | {winner})),
        direct_comparison_trace=json.dumps(proof, separators=(",", ":")),
        direct_comparison_warning="|".join(sorted(warnings)),
    )
    return True


def apply_archived_copy_controls(rows, library, decisions_root, spec, source, candidate_audit, targeted_by_cell=None,
                                 target_manifest=None):
    if not spec:
        return 0
    print(f"{library}: reading saved copy-control tables" if replay_active() else
          f"{library}: checking the original worker and archived copy-control receipts", flush=True)
    paths = _native_paths(library, spec, source)
    records = {}
    for row in rows:
        if _eligible(row):
            key = capture_barcode_key(row["barcode"], library)
            if key in records or key[1] is None or row["library"] != library:
                raise ValueError(f"{library}: invalid or duplicate assessment barcode for copy controls")
            records[key] = row
    print(f"{library}: matching the copy-control candidate manifest to {len(records):,} supported donors", flush=True)
    manifest = read_control_targets(library, spec) if target_manifest is None else target_manifest
    targets = {key: endpoints for key, (name, endpoints) in manifest.items()
               if key in records and name == canonical_genotype(records[key]["direct_comparison_winner"])}
    if not targets:
        print(f"{library}: no eligible donor matches the archived copy-control anchors", flush=True)
        return 0
    panels = _expanded_votes(library, spec, paths, targets, records)
    print(f"{library}: loading previously measured donor likelihoods for {len(targets):,} matching cells", flush=True)
    original_files = assessment._native_locations(library, source)
    if candidate_audit is None:
        raise ValueError(f"{library}: copy-control scoring requires the signed candidate audit")
    votes = release_pair_votes(decisions_root, library, candidate_audit=candidate_audit)
    print(f"{library}: comparing the expanded controls with the active RNA and ATAC scores", flush=True)
    completed = 0
    for barcode, models in assessment._paired_scores(library, original_files, None if replay_active() else source["scores"]):
        key = capture_barcode_key(barcode, library)
        panel = panels.pop(key, None)
        if panel is None:
            continue
        anchors = {canonical_genotype(r["candidate_b"]) for tables in models.values()
                   for r in tables[assessment.REFERENCE_MODEL].values()}
        if len(anchors) != 1:
            raise ValueError(f"{library}/{barcode}: canonical saved score anchors disagree")
        completed += apply_copy_panel(records[key], panel, votes(barcode), models, anchors.pop(),
                                      (targeted_by_cell or {}).get(key))
    if panels:
        raise ValueError(f"{library}: signed assessment lacks {len(panels)} archived copy-control barcodes")
    print(f"{library}: {completed:,} newly supported copy controls across {len(targets):,} eligible anchors", flush=True)
    return completed
