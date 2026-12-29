"""Bind per-library assessment and droplet results to their scientific inputs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import os
import sys
import shutil
from tempfile import mkdtemp

from evidence_files import optional_raw_digest as fingerprint, atomic_json as _json, raw_digest as file_sha256, persistent_stamp, replace_link

from identity_file_checks import planning_active, snapshot_files, verification_cache

REPORT_MEMBERS = ('droplets.tsv.gz', 'doublet_candidates.tsv.gz', 'reference_controls.tsv.gz',
                  'reason_counts.tsv', 'ambient_strata.tsv', 'sensitivity.tsv', 'provenance.json')
COHORT_MEMBERS = ('libraries.tsv', 'droplets.tsv.gz', 'rna_pairs.tsv', 'lines.tsv', 'RESULTS.md')


# These versions describe scientific outputs. A change to an estimator, its
# input convention, or its output meaning must bump the affected version.
ASSESSMENT_METHOD = 1
DROPLET_METHOD = 2

_ASSESSMENT_SETTINGS = {'mode', 'poor_fit', 'min_evidence', 'atac_error_ref', 'atac_error_alt'}
_DROPLET_SCRIPTS = (
    'identity_tail_receipts.py', 'droplet_evidence.py', 'droplet_inputs.py',
    'droplet_rna.py', 'droplet_evidence_background.py', 'droplet_evidence_scores.py', 'atac_posthoc.py',
    'atac_refresh.py', 'atac_ambient.py', 'identity_release_receipts.py', 'identity_reconciliation.py',
    'identity_reconciliation_common.py', 'mt_pairwise_contract.py', 'evidence_files.py', 'swap_audit_lib.py',
)
_PYTHON_TOOLS = {*_DROPLET_SCRIPTS, 'final_identity_assessment.py'}
_NATIVE_TOOLS = {'atac_ambient_model', 'demux_parallel', 'tetra_score_calls', 'tet_contam_estimate'}
_warned = set()


def _warn_software(stage):
    if stage not in _warned:
        _warned.add(stage)
        print(f'WARNING: {stage} software fingerprints differ or could not be confirmed from the receipt. '
              'Reuse follows the scientific method version and input data.', file=sys.stderr, flush=True)


def _software_paths(paths):
    # Helpers can live beside the binaries or in a separate scripts directory.
    # Only files named by the worker's tool list in its install directories
    # are diagnostic. Biological data and generated JSON are always checked.
    names = [Path(p) for p in paths]
    helpers = {p.parent for p in names if p.name == 'identity_tail_receipts.py'} | {Path(__file__).parent}
    native = {p.parent for p in names if p.name in ('tetra_score_calls', 'demux_parallel')}
    return {str(p) for p in names if (p.parent in helpers and p.name in _PYTHON_TOOLS)
            or (p.parent in (native | helpers) and p.name in _NATIVE_TOOLS)}


def completed_inputs_match(saved, current, stage='Identity evidence'):
    if not isinstance(saved, dict) or not isinstance(current, dict) or not saved:
        return False
    if saved == current:
        return True
    keys = saved.keys() | current.keys()
    software = _software_paths(keys)
    if any(p not in saved or p not in current or saved[p] != current[p] for p in keys - software):
        return False
    _warn_software(stage)
    return True


def _semantic_version(value, expected):
    return type(value) is int and value == expected


def _digest(value):
    return isinstance(value, str) and len(value) == 64 and all(c in '0123456789abcdef' for c in value)


def assessment_settings_match(saved_settings, expected_settings):
    def science(settings):
        settings = dict(settings)
        method = settings.pop('method_version', 1)
        command = settings.pop('command_method', None)
        if not _semantic_version(method, ASSESSMENT_METHOD) or not _digest(command):
            return None
        if not _ASSESSMENT_SETTINGS <= settings.keys():
            return None
        return settings

    if not isinstance(saved_settings, dict) or not isinstance(expected_settings, dict):
        return False
    before, now = science(saved_settings), science(expected_settings)
    if before is None or before != now:
        return False
    if saved_settings['command_method'] != expected_settings['command_method']:
        _warn_software('Identity assessment')
    return True


def assessment_gather_method_current(receipt, current_script_digest):
    if not _semantic_version(receipt.get('method_version', 1), ASSESSMENT_METHOD) or not _digest(receipt.get('method')):
        return False
    if receipt['method'] != current_script_digest:
        _warn_software('Identity assessment gather')
    return True


def _file_snapshot(paths, previous=None, receipt=None):
    previous = previous or {}
    paths = set(map(str, paths))
    saved = previous.get('files', {})
    stamps = previous.get('file_stamps', {})
    software = paths & _software_paths(paths | saved.keys())
    files, generations = snapshot_files(paths - software, previous=saved, stamps=stamps,
                                        receipt=receipt, legacy_before_ns=previous.get('plan_time', 0))
    # Missing code provenance in a legacy receipt is advisory. Interactive
    # planning never reads or defers a binary simply to produce this warning.
    if planning_active():
        tools, tool_stamps = {}, {}
        for name in software:
            old = stamps.get(name)
            if old and Path(name).is_file() and persistent_stamp(name) == old:
                tools[name], tool_stamps[name] = saved[name], old
            else:
                tools[name] = tool_stamps[name] = None
    else:
        tools, tool_stamps = snapshot_files(software)
    files.update(tools)
    generations.update(tool_stamps)
    return files, generations


def product_snapshot(base, names, saved=None, stamps=None, receipt=None):
    base = Path(base)
    paths = {str(base / name): name for name in names}
    prior = {p: saved[n] for p, n in paths.items() if saved is not None and n in saved}
    generations = {p: stamps[n] for p, n in paths.items() if stamps is not None and n in stamps}
    # The publisher wrote and hashed these products in its private directory
    # before sealing the receipt. Check that physical generation, independently
    # of when the public pointer was installed.
    sealed = Path(receipt).stat().st_mtime_ns if receipt else 0
    files, current = snapshot_files(paths, previous=prior, stamps=generations, receipt=receipt,
                                    legacy_before_ns=sealed)
    return ({n: files[p] for p, n in paths.items()}, {n: current[p] for p, n in paths.items()})


def members(base, names):
    return {name: file_sha256(Path(base) / name) for name in names}


def _report_products_current(base, names, summary):
    saved = summary.get('products_sha256')
    if not isinstance(saved, dict) or set(saved) != set(names) or not all(_digest(d) for d in saved.values()):
        return False
    actual, _ = product_snapshot(base, names, saved, summary.get('product_stamps'), Path(base) / 'summary.json')
    return saved == actual


def verify_droplet_report(base, summary):
    return _report_products_current(base, REPORT_MEMBERS, summary)


def evidence_paths(library):
    model = library / 'ambient_model'
    manifest = model / 'evidence.tsv'
    paths = [model / name for name in ('model.complete','samples.txt','sources.txt','evidence.tsv','inputs.json')]
    paths.extend((library / 'called.txt', library / 'evidence/part.000000.state'))
    if manifest.is_file():
        with manifest.open(newline='') as f:
            paths.extend(row['path'] for row in csv.DictReader(f, delimiter='\t') if row.get('path'))
    return paths


def droplet_input_paths(identity, refresh, posthoc, expected_pool, binary, lib):
    from identity_release_receipts import AUDITED_SCORE_PRODUCTS

    identity, refresh, posthoc, binary = map(Path, (identity, refresh, posthoc, binary))
    tag = f'lib{lib}'
    library = refresh / tag
    capabilities = posthoc / tag / f'{tag}.capabilities.json'
    fit_task = library / 'fit_task.json'
    paths = [expected_pool, capabilities, fit_task, library/'fit_complete.json', library/'ambient_fit.json',
             binary/'atac_ambient_model', binary/'demux_parallel', identity/'metadata/library_expected_genotypes.tsv',
             identity/'candidates'/f'{tag}.identity_candidates.tsv.gz', identity/'candidates'/f'{tag}.atac_audit_inputs.json',
             identity/'all_cell_axis/manifests'/f'{tag}.final_call_candidates.tsv.gz',
             identity/'all_cell_axis/rna'/f'{tag}.final_call_axis_scores.tsv.gz',
             identity/'audit_provenance'/f'{tag}.axis.json', identity/'audit_provenance'/f'{tag}.scores.json',
             *evidence_paths(library)]
    paths.extend(identity / key.format(lib=tag) for key in AUDITED_SCORE_PRODUCTS)
    scripts = Path(__file__).parent
    paths.extend(scripts / name for name in _DROPLET_SCRIPTS)
    model = library / 'ambient_model'
    paths.extend(library/'demux'/f'{tag}_atac_demuxed.{suffix}' for suffix in ('samples','counts','counts.capture_keys.tsv'))
    paths.extend(model/name for name in ('model.ambient_endpoint_profile.tsv','candidates.tsv',
                                        'model.candidate_fits.tsv','model.candidate_fits.tsv.gz'))
    paths.extend(identity/'atac'/f'{tag}.{suffix}' for suffix in ('ambient_endpoint_profile.tsv','ambient_selected_state.tsv'))
    for root in (posthoc/tag,library/'posthoc'):
        paths.extend(root/f'{tag}_audit_unconstrained.{s}' for s in ('assignments','diagnostics.gz'))
    if fit_task.is_file():
        tasks = [r for r in json.loads(fit_task.read_bytes())['tasks'] if r['library']==int(lib)]
        for task in tasks:
            paths.extend(task[k] for k in ('barcodes','roster'))
    if capabilities.is_file():
        rna = Path(json.loads(capabilities.read_bytes())['demux_prefix'])
        paths.extend(str(rna)+'.'+suffix for suffix in ('counts','counts.capture_keys.tsv','samples'))
        paths.append(rna.parent/'contamination/IND_CK_RF_SX0_GATED_RFREE_PFIT'/f'{tag}_demuxed.ambient_selected_state.tsv')
    receipt = library/'posthoc'/'complete.json'
    paths.append(receipt)
    if receipt.is_file():
        files = json.loads(receipt.read_bytes())['inputs']['files']
        paths.extend(item[0] for item in files.values() if item)
    return sorted(set(map(str, paths)))


def droplet_inputs(*args, **kwargs):
    """Return the digest map used by older callers."""
    return droplet_snapshot(droplet_input_paths(*args, **kwargs))['files']


def droplet_snapshot(paths, previous=None, *, receipt=None):
    files, stamps = _file_snapshot(paths, previous, receipt)
    return dict(method_version=DROPLET_METHOD, files=files, file_stamps=stamps)


def droplet_snapshot_from_report(summary):
    return dict(method_version=summary.get('method_version', 1), files=summary['inputs_sha256'],
                file_stamps=summary.get('input_stamps', {}), plan_time=summary.get('plan_time', 0))


def droplet_snapshots_match(previous, current):
    return (_semantic_version(previous.get('method_version'), DROPLET_METHOD)
            and _semantic_version(current.get('method_version'), DROPLET_METHOD)
            and completed_inputs_match(previous.get('files'), current.get('files'), 'Droplet evidence'))


def droplet_worker_snapshot(paths, identity, lib, previous=None, receipt=None):
    # A new report shares most expensive ATAC inputs with the assessment that
    # just finished. Its immutable, verified input receipt already bound these
    # names and bytes even when this library has never had a droplet report.
    paths = set(map(str, paths))
    previous = previous or {}
    covered = paths.intersection(previous.get('files', {}))
    result = droplet_snapshot(covered, previous, receipt=receipt)
    remaining = paths - covered
    if remaining:
        assessment = assessment_record(dict(identity=identity, lib=f'lib{lib}'))
        prior = _prior_sources(assessment)
        extra = droplet_snapshot(remaining, prior, receipt=assessment.resolve(strict=True) if prior else None)
        result['files'].update(extra['files'])
        result['file_stamps'].update(extra['file_stamps'])
    return result


def droplet_report_inputs_current(summary_path, summary, current_paths=None):
    if summary.get('schema') != 'droplet_evidence_v1' or not summary.get('inputs_sha256'):
        return False
    saved = droplet_snapshot_from_report(summary)
    if not _semantic_version(saved['method_version'], DROPLET_METHOD):
        return False
    paths = saved['files'] if current_paths is None else current_paths
    current = droplet_snapshot(paths, saved, receipt=summary_path)
    return droplet_snapshots_match(saved, current)


def droplet_current(output, lib, sources, producer_roots=None, mode='three-component'):
    from droplet_cohort import LIMITED

    root = Path(output)
    report = (root/f'lib{lib}').resolve(strict=True)
    if root.resolve() not in report.parents:
        return False
    summary_path = report/'summary.json'
    summary = json.loads(summary_path.read_bytes())
    status = summary.get('status')
    if (summary.get('atac_ambient_model') != mode or summary.get('library') != lib or not summary.get('library_type')
            or (status != 'complete' and summary.get('reason') not in LIMITED.get(status, ()))):
        return False
    array = summary.get('array_job')
    if array:
        if not str(array).isdecimal():
            return False
        directory = root/'submissions'/str(array)
        marker = directory/f'lib{lib}.ok'
        pin = directory/f'lib{lib}.report'
        if ((os.path.lexists(pin) and pin.resolve(strict=True) != report)
                or marker.read_text().split() != [file_sha256(summary_path)]):
            return False
    if not verify_droplet_report(report, summary) or not droplet_report_inputs_current(summary_path, summary, sources):
        return False
    if isinstance(sources, dict) and not completed_inputs_match(summary['inputs_sha256'], sources, 'Droplet evidence'):
        return False
    if producer_roots is not None:
        from droplet_inputs import require_current_droplet_sources
        require_current_droplet_sources(*producer_roots, lib)
    return True


def cohort_current(output, libs):
    root = Path(output)
    libraries = list(libs)
    tag = 'cohort' if libraries == list(range(1,41)) else 'cohort_lib'+'_'.join(map(str,libraries))
    report = (root/tag).resolve(strict=True)
    summary = json.loads((report/'summary.json').read_bytes())
    return (summary['status']=='complete' and summary['requested_libraries']==libraries
            and _semantic_version(summary.get('method_version', 1), DROPLET_METHOD)
            and summary['members']=={str(n):file_sha256(root/f'lib{n}/summary.json') for n in libraries}
            and _report_products_current(report, COHORT_MEMBERS, summary))


def assessment_sources(spec, fallback_index=None, *, previous=None, receipt=None, published_projection=None):
    from final_identity_assessment import assignment_projection
    root = Path(spec['identity'])
    ledger = root/'aggregate/identity_reconciliation_final_cells.tsv.gz'
    cache = root/'all_cell_axis/final_assignment_index.sqlite'
    paths = list(spec['inputs'])
    if spec.get('atac_library'):
        paths.extend(evidence_paths(Path(spec['atac_library'])))
    files, stamps = _file_snapshot(paths, previous, receipt)
    settings = dict(spec['settings'])
    settings.setdefault('method_version', ASSESSMENT_METHOD)
    if not assessment_settings_match(settings, settings):
        raise ValueError('Unsupported identity assessment method or settings')
    return dict(version=1, settings=settings, files=files, file_stamps=stamps,
                final_calls=(published_projection if published_projection is not None else
                             assignment_projection(ledger,spec['lib'],cache,fallback_index)))


def assessment_record(spec):
    return Path(spec['identity'])/'all_cell_axis'/'.releases'/spec['lib']/'current'/'receipt.json'


def _prior_sources(path):
    """Read either an assessment worker's start snapshot or its published receipt."""
    try:
        record = json.loads(path.read_bytes())
        source = record.get('sources', record)
        if source.get('version') == 1 and isinstance(source.get('files'), dict):
            return dict(source, plan_time=record.get('plan_time', 0))
    except (OSError, ValueError, TypeError, AttributeError):
        pass
    return None


def _assessment_sources_match(saved, current):
    return (saved.get('version') == current['version'] == 1
            and assessment_settings_match(saved.get('settings'), current['settings'])
            and saved.get('final_calls') == current['final_calls']
            and completed_inputs_match(saved.get('files'), current['files'], 'Identity assessment'))


def assessment_current(spec, fallback_index=None, published_worker=None):
    root = Path(spec['identity'])/'all_cell_axis'
    record = assessment_record(spec)
    release = record.parent.resolve(strict=True)
    if not record.parent.is_symlink() or release.parent != record.parent.parent.resolve():
        return False
    path = release/'receipt.json'
    content = path.read_bytes()
    if published_worker is not None and hashlib.sha256(content).hexdigest() != published_worker:
        return False
    receipt = json.loads(content)
    saved = dict(receipt['sources'], plan_time=receipt.get('plan_time', 0))
    if not assessment_settings_match(saved.get('settings'), spec['settings']):
        return False
    old_spec = receipt['spec']
    if any(old_spec.get(key) != spec.get(key)
           for key in ('identity', 'lib', 'atac_library', 'assay_evidence', 'endpoints', 'outputs')):
        return False
    if (set(receipt['products']) != set(spec['outputs'])
            or not _digest(receipt['products'].get(spec['outputs'][0]))):
        return False
    for name in spec['outputs']:
        public = root/name
        if not public.is_symlink() or os.readlink(public) != os.path.relpath(record.parent/name, public.parent):
            return False
    # A validated nomination replay may explicitly retain a worker as historical
    # evidence after changing its reference donor. Its source bytes and output
    # products must still match; the producer's original comparison remains labeled.
    projection = saved['final_calls'] if published_worker is not None else None
    current = assessment_sources(spec, fallback_index, previous=saved, receipt=path, published_projection=projection)
    actual, _ = product_snapshot(release, spec['outputs'], receipt['products'], receipt.get('product_stamps'), path)
    return (_assessment_sources_match(saved, current) and receipt['products'] == actual
            and record.parent.resolve(strict=True) == release)


def commit_assessment(spec, initial, scratch, plan_time=0):
    root = Path(spec['identity'])/'all_cell_axis'
    current = assessment_record(spec).parent
    current.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(mkdtemp(prefix='scores-',dir=current.parent))
    try:
        for name in spec['outputs']:
            source = scratch/name
            if source.is_file():
                dest = stage/name
                dest.parent.mkdir(parents=True,exist_ok=True)
                shutil.copy2(source,dest)
        if not (stage/spec['outputs'][0]).is_file():
            raise ValueError('Assessment did not produce the candidate manifest')
        products, stamps = product_snapshot(stage, spec['outputs'])
        for assay,evidence in spec['assay_evidence'].items():
            has_sites = all(Path(p).is_file() and Path(p).stat().st_size for p in evidence)
            has_fit = has_sites and all(Path(p).is_file() and Path(p).stat().st_size for p in spec['endpoints'][assay])
            for suffix,expected in (('final_call_axis_scores.tsv.gz',has_sites),('ambient_candidate_fits.tsv',has_fit)):
                member = f"{assay}/{spec['lib']}.{suffix}"
                if (products[member] is not None)!=bool(expected):
                    raise ValueError(f'Assessment product coverage disagrees with available evidence: {member}')
        previous = current/'receipt.json'
        if plan_time and previous.is_file() and json.loads(previous.read_bytes()).get('plan_time',0)>plan_time:
            raise ValueError('A newer assessment dispatch has already published this library')
        verified = assessment_sources(spec, previous=initial, receipt=scratch/'inputs.json')
        if not _assessment_sources_match(initial, verified):
            raise ValueError('Assessment inputs changed during scoring; previous generation retained')
        _json(stage/'receipt.json', dict(spec=spec, sources=verified, products=products, product_stamps=stamps, plan_time=plan_time))
        for name in spec['outputs']:
            replace_link(current/name,root/name)
        replace_link(stage,current)
    finally:
        if current.resolve()!=stage:
            shutil.rmtree(stage,ignore_errors=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('command',choices=('start','finish','verify'))
    p.add_argument('--spec',required=True)
    p.add_argument('--plan-time',type=int,default=0)
    p.add_argument('--scratch',type=Path,required=True)
    a = p.parse_args()
    spec = json.loads(a.spec)
    cache = Path(spec['identity'])/'timing/verified_file_generations.json'
    with verification_cache(cache):
        _worker(a, spec)


def _worker(a, spec):
    snapshot=a.scratch/'inputs.json'
    if a.command=='start':
        previous = _prior_sources(snapshot)
        anchor = snapshot
        if previous is None:
            anchor = assessment_record(spec)
            previous = _prior_sources(anchor)
        source = assessment_sources(spec, previous=previous, receipt=anchor if previous else None)
        source['plan_time'] = a.plan_time
        _json(snapshot, source)
    elif a.command=='finish':
        commit_assessment(spec,json.loads(snapshot.read_bytes()),a.scratch,a.plan_time)
    else:
        try:
            if assessment_current(spec):
                return
        except (OSError, ValueError, KeyError, TypeError, IndexError, RuntimeError):
            pass
        raise SystemExit(1)

if __name__=='__main__':
    main()
