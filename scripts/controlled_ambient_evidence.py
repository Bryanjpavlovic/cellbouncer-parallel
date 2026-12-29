"""Reduce matched fixed and refitted donor swaps without a plotting dependency."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import tempfile

from evidence_files import atomic_json, replace_link, raw_digest as fingerprint

CELL = 'ambient_swap_cell_contrasts.tsv.gz'
PLAN = 'ambient_swap_candidate_cells.tsv'
SCOPE = 'ambient_swap_library_applicability.tsv'
RECEIPT = 'controlled_numeric_receipt.json'


def _sources(spec):
    from ambient_fit_receipt import digest, ready
    paths = [Path(__file__), Path(__file__).with_name("ambient_fit_receipt.py")]
    fit_paths = set()
    numbers = [int(lib['library']) for lib in spec['libraries']]
    scope = spec['applicability']
    planned = [int(str(row['library']).removeprefix('lib')) for row in scope]
    applicable = {n for n,row in zip(planned,scope) if row.get('applicable','yes') == 'yes'}
    if (not numbers or len(numbers) != len(set(numbers)) or len(planned) != len(set(planned))
            or set(numbers) != applicable):
        raise ValueError("Controlled numerical inputs do not cover exactly the applicable libraries")
    for lib in spec['libraries']:
        if not lib['conditions'] or set(lib['fit_contracts']) != set(lib['conditions']):
            raise ValueError("Controlled condition scope and fit contracts differ")
        paths.extend(Path(lib[key]) for key in ('cell_strata','candidate_cells'))
        profile = lib["profile_contract"]
        if profile["scope"] != {"kind":"empty_profile","library":int(lib["library"])} or profile["outputs"]["profile"] != lib["fixed_profile"]:
            raise ValueError("Controlled profile does not describe the requested library")
        fits = [profile]
        for condition, rates in lib['conditions'].items():
            if set(rates) != set("GHJK") or set(lib["fit_contracts"][condition]) != set(rates):
                raise ValueError("Incomplete controlled G/H/J/K scope")
            for arm, rate in rates.items():
                fit = lib["fit_contracts"][condition][arm]
                scope = fit["scope"]
                if (scope["kind"] != "controlled_arm" or int(scope["library"]) != int(lib["library"])
                        or scope["condition"] != condition or fit["annotation"]["arm"] != arm
                        or fit["outputs"][".contam_rate"] != rate):
                    raise ValueError("Controlled numerical endpoint does not match the requested arm")
                fits.append(fit)
        for fit in fits:
            if not ready(fit):
                raise ValueError(f"Stale controlled fit or profile: {fit['receipt']}")
            if fit["scope"]["kind"] != "empty_profile":
                fit_paths.add(Path(fit["demux_weight_source"]))
            fit_paths.update(Path(p) for p in (*fit["files"].values(), *fit["outputs"].values(), fit["receipt"]))
    records = {str(p.absolute()): digest(p) for p in paths}
    records.update({str(path.absolute()): digest(path) for path in fit_paths})
    if any(v is None for v in records.values()):
        raise ValueError('Controlled swap source is missing')
    return dict(spec=spec, files=records)


def require_generation(root):
    root = Path(root)
    data = (root if (root/RECEIPT).is_file() else root/'data').resolve(strict=True)
    receipt = json.loads((data/RECEIPT).read_text())
    from identity_release_receipts import _unchanged
    if (receipt.get('method') != 'controlled_matched_fits_v2' or not _unchanged(receipt['inputs']['files']) or
            any(receipt['products'][name] != fingerprint(data/name) for name in (CELL,PLAN,SCOPE))):
        raise ValueError(f'Stale controlled ambient evidence in {data}')
    return data


def current(spec_path, root, *, checked_inputs=None):
    try:
        data = (Path(root)/'data').resolve(strict=True)
        receipt = json.loads((data/RECEIPT).read_text())
        if checked_inputs is None:
            spec = spec_path if isinstance(spec_path, dict) else json.loads(Path(spec_path).read_text())
            checked_inputs = _sources(spec)
        return (receipt.get('method') == 'controlled_matched_fits_v2' and receipt['inputs'] == checked_inputs
                and all(receipt['products'][n] == fingerprint(data/n) for n in (CELL, PLAN, SCOPE)))
    except (OSError, ValueError, KeyError, TypeError):
        return False


def _rows(path):
    with open(path,newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def _rates(path):
    result = {}
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as stream:
        for line in stream:
            fields = line.split()
            if not fields or fields[0].lower() in ('barcode','cell'):
                continue
            if len(fields) < 2 or fields[0] in result:
                raise ValueError(f'Malformed or duplicate controlled rate in {path}')
            token = fields[1].strip()
            value = math.nan if token.upper() in {"NA", "NAN", "."} else float(token)
            if math.isinf(value) or math.isfinite(value) and not 0 <= value <= 1:
                raise ValueError(f'Invalid controlled contamination rate in {path}')
            result[fields[0]] = value if math.isfinite(value) else None
    return result


def _indexed(rows):
    result = {row['barcode']:row for row in rows}
    if len(result) != len(rows) or '' in result:
        raise ValueError('Blank or duplicate controlled barcode')
    return result


def _table(path, fields, rows):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path,'wt',newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


CELL_FIELDS = ['library','library_num','condition','barcode','original_identity','candidate_identity',
            'event_id','combined_stratum','fixed_original_c','fixed_proposed_c','joint_original_c',
            'joint_proposed_c','fixed_delta_c','joint_delta_c','fixed_pair_available','joint_pair_available']


def matched_rows(spec, candidates):
    """Yield all eligible barcodes with each swap's own paired endpoints."""
    for lib in spec['libraries']:
        number = int(lib['library'])
        name = f'lib{number}'
        menu = _indexed(_rows(lib['candidate_cells']))
        strata = _indexed(_rows(lib['cell_strata']))
        if not menu.keys() <= strata.keys():
            raise ValueError(f'{name}: planned candidate missing from cell strata')
        candidates.extend(dict(row, library=name) for row in menu.values())
        for condition, paths in sorted(lib['conditions'].items()):
            rates = {arm:_rates(paths[arm]) for arm in 'GHJK'}
            if any(values.keys() - strata.keys() for values in rates.values()):
                raise ValueError(f'{name}: unplanned barcode in controlled rate file')
            for barcode, row in sorted(strata.items()):
                proposal = menu.get(barcode,{})
                if proposal and any(row[k] != proposal[k] for k in ('original_identity','candidate_identity')):
                    raise ValueError(f'{name}/{barcode}: controlled endpoints disagree')
                values = [rates[k].get(barcode) for k in 'GHJK']
                g,h,j,k = values
                fixed = g is not None and h is not None
                joint = j is not None and k is not None
                yield dict(zip(CELL_FIELDS,[name,number,condition,barcode,row['original_identity'],
                    proposal.get('candidate_identity','NA'),proposal.get('event_id','NA'),
                    {'candidate_cell':'changed_target','source_control':'scrutinized_other'}.get(row['stratum'],row['stratum']),
                    *['NA' if v is None else v for v in values],
                    h-g if fixed else 'NA',k-j if joint else 'NA',int(fixed),int(joint)]))


def generate(spec_path, output):
    spec = json.loads(Path(spec_path).read_text())
    inputs = _sources(spec)
    root = Path(output)
    root.mkdir(parents=True, exist_ok=True)
    if current(spec, root, checked_inputs=inputs):
        return
    candidates = []
    with tempfile.TemporaryDirectory(dir=root, prefix='.build-') as tmp:
        data = Path(tmp)/'data'
        data.mkdir()
        _table(data/CELL, CELL_FIELDS, matched_rows(spec, candidates))
        _table(data/PLAN, list(dict.fromkeys(k for r in candidates for k in r)) or
               ['library','barcode','event_id','original_identity','candidate_identity'], candidates)
        scope = spec['applicability']
        _table(data/SCOPE, list(scope[0]), scope)
        if _sources(spec) != inputs:
            raise ValueError('Controlled evidence changed during reduction')
        atomic_json(data/RECEIPT,dict(method='controlled_matched_fits_v2',inputs=inputs, products={n:fingerprint(data/n) for n in (CELL,PLAN,SCOPE)}))
        generation = root / ('generation-' + Path(tmp).name.removeprefix('.build-'))
        data.rename(generation)
        replace_link(generation,root/'data')


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('spec')
    parser.add_argument('output')
    args=parser.parse_args()
    generate(args.spec,args.output)
