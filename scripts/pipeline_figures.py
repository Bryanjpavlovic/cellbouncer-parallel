"""Publish the existing CellBouncer plots and an images-only archive from this render."""
from contextlib import ExitStack, nullcontext
import fcntl
from filecmp import cmp
import importlib.util
import os
from pathlib import Path
import shutil
import tarfile
from tempfile import TemporaryDirectory

from identity_release_replay import figure_publication


def _scoped(directory, scope):
    return directory / scope if scope and directory.name != scope else directory


def _cohort_scope(libraries, full_cohort):
    if set(libraries) == set(full_cohort):
        return ""
    return "subset_" + "_".join(f"lib{n}" for n in sorted(libraries))


def archive_path(core, args, libraries):
    return _scoped(Path(args.figure_root), _cohort_scope(libraries, core.ALL_LIBRARIES)) / "CellBouncer_figures.tar.gz"


def render(core, args, libraries, conditions):
    """Run on the compute node after the last producer. Archive only this invocation's images."""
    from final_identity_assessment import owned_lock

    root = Path(args.identity_reconciliation_root)
    figure_root = Path(args.figure_root)
    ambient_root = Path(args.ambient_plot_root)
    archive = archive_path(core, args, libraries)
    archive_dir = archive.parent
    identity_destinations = {Path(args.reconciliation_figure_root)}
    central = figure_root / "reconciliation/final_assignment"
    # Refresh branches have a local plot directory as well as the dataset's public figures.
    if root.parent.parent.parent == Path(core.AGGREGATE_ROOT) / "identity_reconciliation/ploidy_refresh":
        identity_destinations.update((root / "plots", central))

    for directory in (archive_dir, ambient_root, *identity_destinations):
        if ".identity_releases" in directory.resolve().parts:
            raise ValueError(f"Figure destinations must be outside the identity release store: {directory}")
    archive_dir.mkdir(parents=True, exist_ok=True)
    with (figure_root / ".plots.lock").open("a") as lock, ExitStack() as stack:
        fcntl.flock(lock, fcntl.LOCK_EX)
        temp = Path(stack.enter_context(TemporaryDirectory(dir=archive_dir, prefix=".render-")))
        publication = figure_publication(root)
        receipt = publication[0] if publication else {}
        generation = publication[1:] if publication else None
        # Keep the numerical modules and scientific workers off the launch path.
        print("Checking completed ambient phases for the selected run.", flush=True)
        ambient = core._ambient_figures().render_completed(
            args, libraries, conditions, temp / "ambient", receipt=receipt)
        images = {}
        destinations = {}

        def add(source, member, target):
            source, target, member = Path(source), Path(target), Path(member)
            magic = {".png": b"\x89PNG\r\n\x1a\n", ".pdf": b"%PDF-"}
            if (source.suffix.lower() not in magic or source.suffix.lower() != target.suffix.lower()
                    or not source.is_file() or not source.resolve().is_relative_to(temp)):
                raise ValueError(f"Invalid staged figure for {target}: {source}")
            with source.open("rb") as handle:
                if not handle.read(8).startswith(magic[source.suffix.lower()]):
                    raise ValueError(f"Renderer produced an invalid image: {source}")
            if member.is_absolute() or ".." in member.parts or ".identity_releases" in target.parent.resolve().parts:
                raise ValueError(f"Invalid figure destination: {target}")
            if images.setdefault(member, source) != source or destinations.setdefault(target, source) != source:
                raise ValueError(f"Different figures use the same name: {member} / {target}")

        for source, target in ambient:
            add(source, Path("ambient_RNA") / Path(target).relative_to(ambient_root), target)
        if generation:
            print(f"Checking final identity figures for {generation[1].name}.", flush=True)
            spec = importlib.util.spec_from_file_location("identity_reconciliation_figures", core.IDENTITY_RECONCILIATION_FIGURES)
            plots = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(plots)
            identity = plots.render_completed_identity(root, libraries, core.get_demux_mapping_root(),
                core.IDENTITY_LIBRARY_CONVERSIONS_XLSX, temp / "identity")
            members = set(libraries).intersection(receipt["source"]["libraries"])
            identity_scope = _cohort_scope(members, core.ALL_LIBRARIES)
            for source in identity:
                for directory in identity_destinations:
                    add(source, Path("reconciliation/final_assignment") / source.name,
                        _scoped(directory, identity_scope) / source.name)
        else:
            print(f"Skipping final identity figures: no published release in {root}", flush=True)

        if not images:
            message = f"No completed phase supplied figures for this selection under {core.AGGREGATE_ROOT}."
            stages = {item.strip().upper() for item in str(args.stage or "").split(",")}
            if stages <= {"PLOTS", "AMBIENT_PLOTS"}:
                raise ValueError(message)
            print(message + " Skipping figure publication.", flush=True)
            return
        temporary_archive = temp / archive.name
        with tarfile.open(temporary_archive, "w:gz", compresslevel=1, dereference=True) as output:
            for member, source in sorted(images.items()):
                output.add(source, arcname=str(member), recursive=False)

        # Prepare replacements on each destination filesystem. Replacing the
        # public entry also leaves an older symlink or hardlink's target intact.
        prepared = []
        work_dirs = {}
        for target, source in destinations.items():
            # The native ambient report can have published this exact image
            # through its current_report pointer. Keep that public link live.
            if (target.is_relative_to(ambient_root) and target.is_symlink()
                    and "current_report" in target.readlink().parts and target.is_file()
                    and cmp(source, target, shallow=False)):
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.parent not in work_dirs:
                work_dirs[target.parent] = Path(stack.enter_context(
                    TemporaryDirectory(dir=target.parent, prefix=".plots-")))
            fresh = work_dirs[target.parent] / target.name
            shutil.copyfile(source, fresh)
            prepared.append((fresh, target))
        release_lock = owned_lock(root / "aggregate") if (root / "aggregate").is_dir() else nullcontext()
        with release_lock:
            current = figure_publication(root)
            if (current[1:] if current else None) != generation:
                raise RuntimeError(f"Identity publication changed while rendering. Repeat PLOTS for {root}")
            for source, target in prepared:
                os.replace(source, target)
            os.replace(temporary_archive, archive)
        print(f"Published {len(images)} figures. Image archive: {archive}", flush=True)
