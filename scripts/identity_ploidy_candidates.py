"""Rebuild NN-sensitive baseline and candidate tables from an existing run's saved inputs."""
import json
import os
import pickletools
import shlex
import subprocess
import sys
import zipfile
from pathlib import Path


def model_tetraploid_cutoff(weights):
    """Read the trainer's scalar from the PyTorch metadata without loading tensors or unpickling."""
    if not weights or not Path(weights).is_file() or not zipfile.is_zipfile(weights):
        return None  # Legacy models have no learned cutoff.
    with zipfile.ZipFile(weights) as checkpoint:
        metadata = [n for n in checkpoint.namelist() if n.endswith("/data.pkl")]
        if len(metadata) != 1:
            raise ValueError(f"{weights}: expected one model metadata record")
        data = checkpoint.read(metadata[0])
    key = "tetraploid_score_min"
    if key.encode() not in data:
        return None
    found = []
    ops = iter(pickletools.genops(data))
    for op, value, _ in ops:
        if op.name in {"BINUNICODE", "SHORT_BINUNICODE", "UNICODE", "BINUNICODE8"} and value == key:
            for op, value, _ in ops:
                if op.name in {"BINPUT", "LONG_BINPUT", "PUT", "MEMOIZE"}:
                    continue
                if op.name not in {"BINFLOAT", "FLOAT"} or not 0.5 < value <= 1:
                    raise ValueError(f"{weights}: invalid saved {key}")
                found.append(value)
                break
    if len(found) != 1:
        raise ValueError(f"{weights}: ambiguous or missing {key}")
    return found[0]


def score_tetraploid_cutoff(weights, calls_root):
    from evidence_files import raw_digest
    cutoff = model_tetraploid_cutoff(weights)
    if not calls_root:
        return cutoff
    directory = Path(calls_root)
    for marker, field in (("inference_receipt.json", "weights_sha256"), ("ploidy_nn_inputs.json", "model_sha256")):
        receipt = directory / marker
        if receipt.is_file():
            if not weights or not Path(weights).is_file():
                raise ValueError(f"Supply --ploidy-nn-weights for the verified NN scores in {directory}")
            model = Path(weights).resolve()
            expected = json.loads(receipt.read_bytes())["inputs"][field]
            if raw_digest(model) != expected:
                raise ValueError(f"NN scores in {directory} belong to a different model than {model}")
            return cutoff
    if cutoff is not None and any(directory.glob("*.ploidy_calls_nn.tsv")):
        raise ValueError(f"Existing scores in {directory} have no receipt for the selected trained model")
    return cutoff


def _scripts(aggregate, names):
    for root in dict.fromkeys(aggregate):
        for name in names:
            yield from (root / "slurm_scripts").glob(name)
            yield from (root / "identity_evidence_dispatches").glob("dispatch_*/" + name)


def _command_lines(files, executable, subcommand=None):
    """Read literal arguments emitted by the orchestrator. Never execute archived shell text."""
    for path in files:
        for line in path.read_text().splitlines():
            if executable not in line or not line.lstrip().startswith(("python3 ", "/", "'/", '"/')):
                continue
            tokens = shlex.split(line)
            index = 1 if tokens and Path(tokens[0]).name == "python3" else 0
            if len(tokens) <= index or Path(tokens[index]).name != executable:
                continue
            index += 1
            if subcommand is not None:
                if tokens[index:index+1] != [subcommand]:
                    continue
                index += 1
            yield tokens[index:]


def _arg(tokens, key, default=None):
    return tokens[tokens.index(key) + 1] if key in tokens else default


def _same_path(value, expected):
    return bool(value) and Path(value).resolve() == Path(expected).resolve()


def _measured(measurements, name, *, optional=False):
    paths = [Path(p) for p, stamp in measurements.items()
             if Path(p).name == name and stamp[-1] is not None]
    if not paths and optional:
        return None
    if len(paths) != 1:
        raise ValueError(f"Expected one measured {name}, found {paths}")
    return paths[0]


def _refine(old, original_calls, new_calls, destination, aggregate, bin_dir, cutoff):
    """The native summary records the actual optional inputs, including scoring-only runs."""
    summary = old.with_suffix(".refine_summary")
    fields = dict(line.strip().split(": ", 1) for line in summary.read_text().splitlines()
                  if ": " in line.strip())
    if "External ploidy" not in fields or fields.get("Mode", "").startswith("scoring-only"):
        # The old file was produced independently of NN predictions.
        destination.parent.mkdir(parents=True, exist_ok=True)
        if not destination.is_symlink() or destination.resolve() != old.resolve():
            destination.symlink_to(old.resolve(), target_is_directory=False)
        return
    old_input = fields["External ploidy"]
    if not _same_path(old_input, original_calls):
        raise ValueError(f"Refinement used {old_input}, but reconciliation measured {original_calls}")
    prefix = old.with_suffix("")
    if cutoff is None:
        roots = [aggregate, *[p for p in old.parents if p.name == "aggregate_library_analysis"]]
        logs = (p for root in dict.fromkeys(roots) for p in (root / "logs" / "TETRA_REFINE").glob(f"tetra_refine_{prefix.name}_*.out"))
        thresholds = {float(_arg(cmd, "--external_ploidy_min_prob", "0.9"))
                      for cmd in _command_lines(logs, "tetra_refine")
                      if _same_path(_arg(cmd, "--output"), prefix)
                      and _same_path(_arg(cmd, "--external_ploidy"), original_calls)}
        if not thresholds:
            scripts = _scripts(roots, [f"tetra_refine_{prefix.name}.sbatch"])
            thresholds = {float(_arg(cmd, "--external_ploidy_min_prob", "0.9"))
                          for cmd in _command_lines(scripts, "run_tetra_refine_for_library.py")
                          if _same_path(_arg(cmd, "--output_root"), old.parent.parent)
                          and _same_path(_arg(cmd, "--ploidy_calls_root"), original_calls.parent)
                          and "--scoring_only" not in cmd}
        if len(thresholds) != 1:
            raise ValueError(f"{prefix.name}: cannot identify original external NN threshold, found {sorted(thresholds)}")
        cutoff, = thresholds
        if not 0.0 <= cutoff <= 1.0:
            raise ValueError(f"{prefix.name}: invalid external NN cutoff {cutoff}")
    cmd = [str(bin_dir / "tetra_refine")]
    for flag, field in [("--assignments", "Assignments"), ("--diagnostics", "Diagnostics"),
                        ("--runner_ups", "Runner-ups"), ("--expected", "Expected lines")]:
        cmd.extend((flag, fields[field]))
    if fields.get("Contam rate"):
        cmd.extend(("--contam_rate", fields["Contam rate"]))
    destination.parent.mkdir(parents=True, exist_ok=True)
    cmd.extend(("--external_ploidy", str(new_calls), "--external_ploidy_min_prob", str(cutoff),
                "--output", str(destination.with_suffix("")), "--write_simple", "--write_changed_only"))
    if "External ploidy library filter" in fields:
        cmd.extend(("--external_ploidy_library", fields["External ploidy library filter"]))
    subprocess.run(cmd, check=True)


def refresh_capture_candidates(lib_num, *, aggregate, decisions, workspace, calls_root, bin_dir=None, cutoff=None):
    from identity_reconciliation import candidate_atac_audits_current, demux_prefix
    bin_dir = Path(bin_dir) if bin_dir else Path(__file__).resolve().parent
    lib = f"lib{lib_num}"
    aggregate, decisions, workspace, calls_root = map(Path, (aggregate, decisions, workspace, calls_root))
    manifest = json.loads((decisions / "reconciliation_manifest.json").read_text())
    m = manifest["input_generations"]["measurements"]
    original_calls = _measured(m, f"{lib}.ploidy_calls_nn.tsv")
    old_refined = _measured(m, f"{lib}.refined_assignments", optional=True)
    old_candidates = _measured(m, f"{lib}.identity_candidates.tsv.gz").parent
    assignments = _measured(m, f"{lib}_demuxed.assignments")
    demux = assignments.parents[2]
    if os.path.abspath(demux_prefix(str(demux), lib_num) + ".assignments") != str(assignments):
        raise ValueError(f"{lib}: cannot resolve saved demultiplexed assignments {assignments}")
    audit = _measured(m, f"{lib}.call_qc.tsv.gz").parents[1]
    metadata = _measured(m, "library_expected_genotypes.tsv").parent
    new_calls = calls_root / original_calls.name
    if not new_calls.is_file():
        raise FileNotFoundError(new_calls)
    roots = [aggregate, *[p for p in old_candidates.parents if p.name == "aggregate_library_analysis"]]
    configs = set()
    for cmd in _command_lines(_scripts(roots, [f"identity_candidates_{lib}.sbatch"]),
                              "identity_reconciliation.py", "candidates"):
        if (not _same_path(_arg(cmd, "--demux-root"), demux)
                or not _same_path(_arg(cmd, "--audit-root"), audit)
                or not _same_path(_arg(cmd, "--metadata-root"), metadata)
                or not _same_path(_arg(cmd, "--nn-root"), original_calls.parent)
                or _arg(cmd, "--libraries") != str(lib_num)):
            continue
        if old_refined and not _same_path(_arg(cmd, "--refined-root"), old_refined.parents[1]):
            continue
        configs.add((int(_arg(cmd, "--top-k", "5")), int(_arg(cmd, "--max-candidates", "12")),
                     float(_arg(cmd, "--nn-homotypic-threshold", "0.90")),
                     _arg(cmd, "--atac-nominations-root", _arg(cmd, "--atac-root", "")), "--require-atac-audits" in cmd))
    if len(configs) != 1:
        raise ValueError(f"{lib}: expected one saved candidate configuration for the published inputs, found {configs}")
    top_k, cap, threshold, atac, require_atac = configs.pop()
    if manifest["evidence_mode"] == "rna-atac" and not require_atac:
        raise ValueError(f"{lib}: published RNA+ATAC run has no matching independent ATAC audit selection")
    if require_atac and not candidate_atac_audits_current(old_candidates, atac, lib_num, str(audit)):
        raise ValueError(f"{lib}: the saved RNA/ATAC audit inputs differ from the original candidate generation")
    refined_root = workspace / "tetra_refine"
    if old_refined:
        _refine(old_refined, original_calls, new_calls, refined_root / lib / old_refined.name, aggregate, bin_dir, cutoff)
    command = [sys.executable, str(bin_dir / "identity_reconciliation.py"), "candidates",
               "--libraries", str(lib_num), "--demux-root", str(demux), "--audit-root", str(audit),
               "--metadata-root", str(metadata), "--nn-root", str(calls_root),
               "--measured-candidate-root", str(old_candidates),
               "--output-root", str(workspace / "candidates"), "--top-k", str(top_k),
               "--max-candidates", str(cap), "--nn-homotypic-threshold", str(threshold if cutoff is None else cutoff)]
    if old_refined:
        command.extend(("--refined-root", str(refined_root)))
    if atac:
        command.extend(("--atac-nominations-root", atac))
    if require_atac:
        command.append("--require-atac-audits")
    subprocess.run(command, check=True)
