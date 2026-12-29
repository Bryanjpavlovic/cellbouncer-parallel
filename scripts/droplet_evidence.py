#!/usr/bin/env python3
"""Report RNA-nominated donor pairs against same-capture linked ATAC fragments."""
import hashlib
import argparse
from atac_ambient import DEFAULT_MODEL, MODELS, model_version
from collections import Counter, defaultdict
import csv
import fcntl
import gzip
import json
import os
from pathlib import Path
import sys
import tempfile
from uuid import uuid4

from droplet_evidence_background import background_folds
from droplet_evidence_scores import classify, read_public, score_fold

SCHEMA = 'droplet_evidence_v1'
DECISIONS = ('doublet_candidate', 'singlet_favored', 'pair_genotype_supported',
             'component_genotype_supported', 'unresolved', 'pair_not_screened')
CORE = ('library', 'barcode', 'library_type', 'decision', 'reason', 'supported_genotype', 'rna_pair',
        'pair_on_expected_roster', 'supported_expected_line_genotypes', 'occupancy_interpretation',
        'corrected_identity', 'corrected_kind', 'corrected_resolved', 'background_fold',
        'rna_ambient_fraction', 'rna_ambient_fit_interpretation', 'dna_status', 'dna_trio_outcome',
        'dna_fragments', 'dna_winner_nearest_margin', 'dna_min_rival_fragments')
BINS = ('below_10pct', '10_to_below_30pct', '30_to_below_50pct', '50_to_100pct', 'unavailable')


def ambient_bin(fraction):
    if fraction is None or fraction in ('', 'NA'):
        return 'unavailable'
    x = float(fraction)
    if not 0 <= x <= 1:
        raise ValueError(f'Invalid called-cell RNA ambient fraction: {fraction}')
    return BINS[0] if x < .1 else BINS[1] if x < .3 else BINS[2] if x < .5 else BINS[3]


def verdict(rec, library_type, controls_ready=True, gap=10, fragments=10):
    outcome, reason, winner = classify(rec, gap=gap, fragments=fragments)
    if outcome == 'unresolved':
        if rec.get('blocked_reason'):
            reason = rec['blocked_reason']
        elif rec.get('dna_status') == 'CORRECTED_INPUT_UNAVAILABLE':
            reason = rec.get('dna_projection_reason') or reason
        return outcome, reason, None
    if rec.get('dna_bg_status') != 'complete':
        return 'unresolved', 'ambient_background_'+str(rec.get('dna_bg_status', 'unavailable')), None
    if library_type != 'tetraploid' and not controls_ready:
        return 'unresolved', 'heldout_reference_controls_unavailable_or_disagree', None
    if library_type != 'diploid':
        outcome = 'pair_genotype_supported' if outcome == 'doublet_candidate' else 'component_genotype_supported'
    return outcome, reason, winner


def _json(path, data):
    path.write_text(json.dumps(data, sort_keys=True, indent=2, default=str, allow_nan=False)+'\n')


def _tsv(path, columns, records):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'wt', newline='') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(records)


def _models(inputs, library, work, threads, binary):
    proposals = inputs['proposals']
    excluded = set(proposals).intersection(inputs.get('atac_unlinked', ()))
    if excluded:
        eligible = dict(inputs, proposals={k:p for k,p in proposals.items() if k not in excluded})
        rows, controls, diagnostics, usable = _models(eligible, library, work, threads, binary)
        fold = 'unverified_physical_capture'
        rows.update({key:dict(dna_status='CAPTURE_KEY_UNRESOLVED', dna_trio_pass=False, dna_menu_complete=False,
                              blocked_reason='ATAC_fragment_or_receiver_capture_unresolved', background_fold=fold)
                     for key in excluded})
        usable[fold] = False
        return rows, controls, diagnostics, usable
    rows_by, control_rows, diagnostics, usable = {}, [], [], {}
    if not proposals:
        return rows_by, control_rows, diagnostics, usable
    public = read_public(inputs, library)
    refs, inputs['score_anchors'] = public[0], public[1]
    for fold in background_folds(inputs,library,refs,proposals,work/'background',threads,binary):
        name = fold['fold']
        targets = dict(fold['nominations'])
        controls = fold['controls']
        if targets.keys() & controls.keys():
            raise ValueError('Target and control populations overlap in an evaluation fold')
        all_pairs = dict(targets)
        all_pairs.update({key:pair for key,(_,pair) in controls.items()})
        if fold['blocked_reason']:
            fits = {k:dict(dna_status='BACKGROUND_UNAVAILABLE', dna_trio_pass=False,
                           dna_menu_complete=False, blocked_reason=fold['blocked_reason']) for k in all_pairs}
        else:
            fits = score_fold(inputs,all_pairs,library,fold,work/'projection'/name,threads,binary,public)
        if fits.keys() != all_pairs.keys():
            raise ValueError('Missing or unexpected target barcode in linked ATAC comparison')
        tested = agree = opposed = 0
        for key,(reference,pair) in sorted(controls.items()):
            r = fits.pop(key)
            decision, why, winner = verdict(r,inputs['library_type'],True)
            comparable = bool(r.get('dna_menu_complete') and r.get('dna_trio_pass') and r.get('dna_bg_status')=='complete')
            tested += int(comparable)
            if comparable:
                agree += int(winner == reference)
                opposed += int(winner is not None and winner != reference)
            control_rows.append(dict(barcode=inputs.get('barcode_namespaces', {}).get(key, key), library=library, background_fold=name, reference_genotype=reference,
                       tested_pair=pair, decision=decision, reason=why, supported_genotype=winner,
                       passing_complete_trio=comparable, fragments=r.get('dna_fragments'),
                       min_rival_fragments=r.get('dna_min_rival_fragments'), worst_ll_margin=r.get('dna_winner_nearest_margin')))
        usable[name] = agree > 0 and opposed == 0
        diag = dict(fold['diagnostics'], fold=name, blocked_reason=fold['blocked_reason'],
                    reference_controls_evaluable=tested, reference_controls_agree=agree, reference_controls_opposed=opposed, evaluated_target_barcodes=len(fits),
                    heldout_control_requirement=('at_least_one_reference_agrees_no_directly_opposed_reference' if inputs['library_type'] != 'tetraploid'
                                                else 'no_observational_singlet_controls_genotype_only'))
        diagnostics.append(diag)
        for k,rec in fits.items():
            if k in rows_by:
                raise ValueError(f'Target {k} occurs in more than one fold')
            rows_by[k] = dict(rec, background_fold=name)
    if set(rows_by) != set(proposals):
        raise ValueError('Held-out folds did not cover the full target population')
    return rows_by,control_rows,diagnostics,usable


def write_report(folder, inputs, library, scores, control_rows, diagnostics, usable, annotations, info):
    calls = inputs['calls']
    proposals = inputs['proposals']
    kind = inputs['library_type']
    if len(calls) == 0 or not set(proposals) <= set(calls):
        raise ValueError('Empty RNA cell universe or unbound RNA nomination')
    aliases = defaultdict(set)
    for line in inputs['expected']:
        dosage = '+'.join(sorted(set(line.split('+'))))
        aliases[dosage].add(line)
    rows, reasons, decisions, strata = [],Counter(),Counter(),defaultdict(Counter)
    for key, call in sorted(calls.items()):
        pair = proposals.get(key)
        row = dict(call)
        row.update(annotations.get(key, {}))
        row.update(library=library, barcode=inputs.get('barcode_namespaces', {}).get(key, key), library_type=kind, rna_pair=pair,
                   pair_on_expected_roster=(bool(aliases.get(pair)) if pair else None))
        if pair:
            rec = scores[key]
            row.update(rec)
            outcome, reason, win = verdict(rec,kind,usable[rec['background_fold']])
        else:
            outcome, reason, win = 'pair_not_screened','no_resolved_distinct_donor_RNA_pair',None
            if call.get('nomination_status') == 'no_RNA_count_diagnostics':
                reason = 'no_RNA_count_diagnostics'
        row.update(decision=outcome, reason=reason, supported_genotype=win,
                   supported_expected_line_genotypes=','.join(sorted(aliases.get(win, ()))),
                   occupancy_interpretation=('mixed_donor_candidate' if outcome=='doublet_candidate' else
                       'one_component_favored' if outcome=='singlet_favored' else
                       'genotype_only_occupancy_unresolved' if outcome in ('pair_genotype_supported','component_genotype_supported') else
                       'unassessed'))
        rows.append(row)
        reasons[outcome,reason] += 1
        decisions[outcome] += 1
        group = strata[ambient_bin(row.get('rna_ambient_fraction'))]
        group['barcodes'] += 1
        group['rna_pair_nominations'] += int(bool(pair))
        group[outcome] += 1
    columns = list(CORE) + sorted({k for row in rows for k in row} - set(CORE))
    _tsv(folder/'droplets.tsv.gz',columns,rows)
    _tsv(folder/'doublet_candidates.tsv.gz',columns,(r for r in rows if r['decision']=='doublet_candidate'))
    ctrl_fields = ('library','barcode','reference_genotype','tested_pair','background_fold','decision','reason',
                   'supported_genotype','passing_complete_trio','fragments','min_rival_fragments','worst_ll_margin')
    _tsv(folder/'reference_controls.tsv.gz',ctrl_fields,control_rows)
    _tsv(folder/'reason_counts.tsv',('decision','reason','barcodes'),
         (dict(decision=d,reason=r,barcodes=n) for (d,r),n in sorted(reasons.items())))
    _tsv(folder/'ambient_strata.tsv',('rna_ambient_bin','barcodes','rna_pair_nominations',*DECISIONS),
         (dict(rna_ambient_bin=i,**{k:strata[i][k] for k in ('barcodes','rna_pair_nominations',*DECISIONS)}) for i in BINS))
    sensitivity = []
    for fragments in (5,10,20):
        for gap in (5,10,20):
            c = Counter(verdict(r,kind,usable[r['background_fold']],gap=gap,fragments=fragments)[0]
                        for r in scores.values())
            sensitivity.append(dict(min_discriminating_fragments=fragments,min_log_likelihood_margin=gap,
                                    **{k:c[k] for k in DECISIONS if k!='pair_not_screened'}))
    _tsv(folder/'sensitivity.tsv',('min_discriminating_fragments','min_log_likelihood_margin',*DECISIONS[:-1]),sensitivity)
    comparable = sum(r.get('dna_trio_pass') is True for r in scores.values())
    def complete_menu(r):
        return bool(r.get('dna_trio_pass') and r.get('dna_menu_complete') and r.get('dna_bg_status') == 'complete')
    closed = sum(complete_menu(r) for r in scores.values())
    qualified = sum(complete_menu(r) and usable[r['background_fold']] for r in scores.values())
    uncontrolled = closed - qualified if kind == 'tetraploid' else 0
    decisive = sum(decisions[k] for k in DECISIONS if k not in ('unresolved', 'pair_not_screened'))
    if not proposals and inputs.get('provenance',{}).get('evaluated_RNA_barcodes') == 0:
        status, why = 'unavailable','no_barcodes_evaluated_by_RNA_nomination'
    elif not proposals:
        status, why = 'complete','no_resolved_distinct_donor_RNA_pairs'
    elif uncontrolled:
        status, why = 'partial', 'genotype_comparisons_without_observational_singlet_controls'
    elif qualified == 0:
        status, why = 'unavailable','no_evaluable_corrected_background_comparison'
    elif qualified < len(proposals):
        status, why = 'partial','one_or_more_nominations_lack_qualified_comparisons'
    else:
        status, why = 'complete','corrected_ambient_DNA_comparisons_reported'
    if status == 'complete' and inputs['provenance']['source_missing_RNA_barcodes']:
        status, why = 'partial', 'RNA_nomination_coverage_incomplete'
    deposited = {k:v for k,v in inputs.get('provenance',{}).items()}
    _json(folder/'provenance.json',dict(inputs=deposited, rna=info, background_folds=diagnostics,
                                        source_models='retained_production_dosages_and_broad_winners_plus_tested_trio'
                                        + ('_plus_expected_lines' if kind!='diploid' else ''),
                                        log_likelihood_threshold=10,min_discriminating_fragments=10))
    summary = dict(schema=SCHEMA, library=library, library_type=kind, status=status, reason=why,
                   barcodes=len(rows), rna_pair_nominations=len(proposals), comparable_passing_trios=comparable,
                   evaluated_rna_barcodes=inputs['provenance']['evaluated_RNA_barcodes'],
                   missing_rna_diagnostics_barcodes=inputs['provenance']['source_missing_RNA_barcodes'],
                   closed_menu_comparisons=closed, controls_qualified_comparisons=qualified,
                   uncontrolled_genotype_comparisons=uncontrolled, decisive_comparisons=decisive,
                   decisions=dict(decisions), reference_controls=len(control_rows),
                   controls=dict(Counter(r['decision'] for r in control_rows)),
                   expected_pair_nominations=sum(p in aliases for p in proposals.values()),
                   interpretation=('exploratory_mixed_donor_candidates' if kind=='diploid' else
                                   'genotype_comparison_only_physical_occupancy_unresolved'),
                   array_job=os.environ.get('SLURM_ARRAY_JOB_ID'))
    from identity_tail_receipts import product_snapshot
    names = [item.name for item in sorted(folder.iterdir()) if item.is_file()]
    summary['products_sha256'], summary['product_stamps'] = product_snapshot(folder, names)
    _json(folder/'summary.json',summary)
    return summary


def _commit_array_member(root, library, array, report, origin, digest):
    if not array or not array.isdigit():
        return
    receipts = root/'submissions'/array
    receipts.mkdir(parents=True,exist_ok=True)
    if array!=origin:
        from identity_release_receipts import _json as atomic_json
        atomic_json(receipts/f'lib{library}.reused.json',
                    dict(library=library,array=array,origin=origin,sha256=digest))
    _publish_link(receipts/f'lib{library}.report', report)
    marker = receipts/f'lib{library}.ok'
    tmp = marker.with_name('.'+marker.name+'.'+uuid4().hex)
    tmp.write_text(digest+'\n')
    os.replace(tmp,marker)


def run(args):
    from droplet_inputs import load_inputs, _stamp as nomination_stamp
    from droplet_rna import rna_context
    from identity_file_checks import verification_cache
    lib = args.library
    if not 1 <= lib <= 40 or args.threads < 1:
        raise ValueError('Invalid library or thread count')
    root = args.output_root.resolve()
    mode = getattr(args, 'atac_ambient_model', DEFAULT_MODEL)
    work = root/'work'/f'lib{lib}'
    work.mkdir(exist_ok=True,parents=True)
    cache = Path(args.identity_root)/'timing/verified_file_generations.json'
    with verification_cache(cache, write=False), (work/'worker.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        from identity_tail_receipts import (DROPLET_METHOD, droplet_current, droplet_input_paths,
                                           droplet_snapshot_from_report, droplet_snapshots_match,
                                           droplet_worker_snapshot, file_sha256)
        producer_roots = (args.identity_root, args.atac_refresh_root, args.posthoc_root)
        def input_paths():
            return droplet_input_paths(*producer_roots, args.expected_pool, args.binary_dir, lib)
        paths = input_paths()
        array = os.environ.get('SLURM_ARRAY_JOB_ID')
        if not getattr(args,'force',False):
            try:
                current = droplet_current(root, lib, paths, producer_roots, mode)
            except (OSError,ValueError,KeyError,TypeError,IndexError):
                current = False
            if current:
                report = (root/f'lib{lib}').resolve(strict=True)
                summary = json.loads((report/'summary.json').read_bytes())
                _commit_array_member(root,lib,array,report,summary.get('array_job'),file_sha256(report/'summary.json'))
                print(f'Reused verified droplet report for lib{lib}')
                return 0
        previous = root/f'lib{lib}'/'summary.json'
        old_snapshot = None
        if previous.is_file():
            try:
                old = json.loads(previous.read_bytes())
                origin = str(old.get('array_job') or '')
                marker = root/'submissions'/origin/f'lib{lib}.ok'
                if (old['library'] == lib and old['schema'] == SCHEMA and origin.isdecimal()
                        and marker.read_text().strip() == file_sha256(previous)):
                    old_snapshot = droplet_snapshot_from_report(old)
            except (ValueError, OSError, KeyError, TypeError):
                pass
        initial = droplet_worker_snapshot(paths, args.identity_root, lib, old_snapshot,
                                          receipt=previous if old_snapshot else None)
        inputs = load_inputs(args.analysis_root.parent,lib,out=work/'input',threads=args.threads,
                             binary_dir=args.binary_dir,identity_root=args.identity_root,atac_root=args.atac_refresh_root,
                             expected_pool=args.expected_pool,posthoc_root=args.posthoc_root,analysis_root=args.analysis_root)
        inputs['atac_ambient_model'] = mode
        inputs['calls'] = dict(inputs['calls'])
        annotations, info = rna_context(args.identity_root,lib,inputs['proposals'],list(inputs['calls']),
                                         rna_prefix=inputs['rna_prefix'],barcode_namespaces=inputs['barcode_namespaces'])
        snapshots = [Path(inputs[k]) for k in ('linked','states','profile')]
        model = Path(inputs['model'])
        snapshots += [model/n for n in ('model.complete','samples.txt','sources.txt','evidence.tsv')]
        snapshots += [Path(r['path']) for r in _evidence_manifest(model/'evidence.tsv')]
        snapshots += [Path(item['path']) for item in info.values() if item.get('stamp')]
        stamp_before = [_stamp(p) for p in snapshots]
        fit_work = work/model_version(mode)
        fit_work.mkdir(exist_ok=True)
        scores, controls, diagnostics, usable = _models(inputs,lib,fit_work,args.threads,args.binary_dir/'atac_ambient_model')
        versions = root/'reports'/f'lib{lib}'
        versions.mkdir(parents=True,exist_ok=True)
        folder = Path(tempfile.mkdtemp(prefix='report_',dir=versions))
        summary = write_report(folder,inputs,lib,scores,controls,diagnostics,usable,annotations,info)
        if [_stamp(p) for p in snapshots] != stamp_before:
            raise ValueError('RNA or linked ATAC producer files changed during droplet evaluation')
        for s in inputs['provenance']['ordered_source_stamps']:
            if nomination_stamp(s[0]) != s:
                raise ValueError(f'Nomination source changed during droplet evaluation: {s[0]}')
        current = droplet_worker_snapshot(input_paths(), args.identity_root, lib, initial)
        if not droplet_snapshots_match(initial, current):
            raise ValueError('Droplet inputs changed during scoring')
        plan_time = getattr(args,'plan_time',0)
        if plan_time and previous.is_file() and json.loads(previous.read_bytes()).get('plan_time',0)>plan_time:
            raise ValueError('A newer droplet dispatch already published this library')
        summary['atac_ambient_model'] = mode
        summary['plan_time'] = plan_time
        summary['method_version'] = DROPLET_METHOD
        summary['inputs_sha256'] = initial['files']
        summary['input_stamps'] = initial['file_stamps']
        _json(folder/'summary.json',summary)
        _commit_array_member(root,lib,array,folder,array,file_sha256(folder/'summary.json'))
        _publish_link(root/f'lib{lib}', folder)
        print(json.dumps(summary,sort_keys=True))
        # A report can successfully measure that evidence is unavailable. Exceptions
        # from missing or corrupt inputs still fail the Slurm task.
        return 0


def _evidence_manifest(path):
    from droplet_evidence_scores import records
    return records(path, 'path rows')


def _stamp(path):
    s = path.stat()
    return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns


def _publish_link(public, folder):
    link = public.parent/f'.{public.name}.{uuid4().hex}'
    try:
        link.symlink_to(os.path.relpath(folder,public.parent),target_is_directory=True)
        os.replace(link,public)
    finally:
        link.unlink(missing_ok=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('command',choices=['library'])
    p.add_argument('--library',type=int,required=True)
    p.add_argument('--threads',type=int,required=True)
    p.add_argument('--atac-ambient-model', choices=MODELS, default=DEFAULT_MODEL)
    p.add_argument('--plan-time',type=int,default=0)
    p.add_argument('--force',action='store_true')
    for name in ('analysis-root','identity-root','atac-refresh-root','output-root','binary-dir','expected-pool','posthoc-root'):
        p.add_argument('--'+name,type=Path,required=True)
    args = p.parse_args()
    try:
        return run(args)
    except Exception as err:
        array = os.environ.get('SLURM_ARRAY_JOB_ID', '')
        if array.isdigit():
            directory = args.output_root/'submissions'/array
            directory.mkdir(parents=True, exist_ok=True)
            failure = directory/f'lib{args.library}.failure.json'
            temp = failure.with_suffix('.'+uuid4().hex+'.tmp')
            _json(temp, dict(schema=SCHEMA, library=args.library, array_job=array,
                             status='failed', reason=f'{type(err).__name__}: {err}'))
            os.replace(temp, failure)
        raise


if __name__=='__main__':
    sys.exit(main())
