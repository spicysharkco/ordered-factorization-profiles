#!/usr/bin/env python3
"""Verify ancillary file integrity and the transcription of the finite records with the standard library.

This default check does not run the scalar kernel, the 138 sufficient tests,
collision or stopping-set searches, rank calculations, or branch proofs.
Exact mathematical replay commands and availability limits are in README.md.
Run: python3 -I -B replay.py
"""
from __future__ import annotations

import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import stat
import sys


CHAIN_HASH = '77981c1aefac988205a1379e32f1b4eee1065813a1204a8922fb14f1147ccc6f'
SCALAR_HASH = 'dc81a80377660c927634b3ce3123c2874e6f29b799a2f6ec064ac22b72094c27'
SCALAR_CODE_HASH = '676457b3c97f60cbb34304acae650387a2ae60da75afa1f2cd087d1488d36c2e'
CURRENT_BOUNDS = [[1,4,4],[2,11,11],[3,39,39],[4,121,121],[5,790,790],
                  [6,2251,3509],[7,5026,20060],[8,5026,163751]]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, 'Duplicate JSON key: ' + key)
        result[key] = value
    return result


def read_json(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique_object)


def safe_path(name):
    path = PurePosixPath(name)
    require(name and not path.is_absolute() and '\\' not in name,
            'Unsafe path: ' + name)
    require(all(part not in ('', '.', '..') for part in name.split('/')),
            'Noncanonical path: ' + name)
    return path


def check_manifest(root):
    files = {}
    for path in root.rglob('*'):
        mode = path.lstat().st_mode
        require(not stat.S_ISLNK(mode), 'Symlink in package')
        require(stat.S_ISREG(mode) or stat.S_ISDIR(mode), 'Special file in package')
        if stat.S_ISREG(mode):
            name = path.relative_to(root).as_posix()
            safe_path(name)
            files[name] = path
    require('SHA256SUMS' in files, 'No SHA256SUMS')
    rows = {}
    for line in files['SHA256SUMS'].read_text().splitlines():
        match = re.fullmatch(r'([0-9a-f]{64})  (.+)', line)
        require(match is not None, 'Invalid manifest line')
        expected, name = match.groups()
        safe_path(name)
        require(name not in rows and name != 'SHA256SUMS', 'Duplicate/self manifest entry')
        require(name in files, 'Missing file: ' + name)
        require(digest(files[name]) == expected, 'Hash mismatch: ' + name)
        rows[name] = expected
    require(set(rows) == set(files) - {'SHA256SUMS'}, 'Incomplete manifest inventory')
    return rows


def check_tree(root):
    manifest = check_manifest(root)
    require(digest(root/'cubic_chain_m187081.json') == CHAIN_HASH, 'Chain hash changed')
    require(digest(root/'scalar_cells.json') == SCALAR_HASH, 'Scalar data hash changed')
    require(digest(root/'code/verify_scalar_cells.py') == SCALAR_CODE_HASH, 'Scalar source changed')
    chain = read_json(root/'cubic_chain_m187081.json')
    require(chain['start'] == 187081 and chain['target'] == 2**100, 'Wrong chain endpoints')
    steps = chain['steps']
    require(len(steps) == 138, 'Wrong chain length')
    with (root/'chain_table_v16.csv').open(newline='') as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames == ['i','m_i','T_i','l_i','q_i'], 'Missing table columns')
        actual = [[int(row[k]) for k in reader.fieldnames] for row in reader]
    expected = [[i, s['m'], s['T'], s['ell'], s['q']] for i, s in enumerate(steps)]
    require(actual == expected, 'Table differs from the certificate')
    slacks = []
    for i, s in enumerate(steps):
        require(all(type(s[k]) is int for k in ['m','T','ell','q']), 'Noninteger chain parameter')
        r = 2*((s['m']-1)//2)
        require(s['q'] == r//2 - s['ell'] - 1, 'Displayed q rule fails')
        end = steps[i+1]['m'] if i+1 < len(steps) else chain['target']
        require(s['m'] < end, 'Chain depths are not increasing')
        slack = s['T'] - (end-1)**3//100
        require(slack >= 0 and s['covers_to'] >= end-1, 'Integer coverage join fails')
        slacks.append(slack)
    scalar = read_json(root/'scalar_cells.json')
    cells = scalar['cells']
    require(len(cells) == scalar['finite_cells'] == 200, 'Wrong scalar cell count')
    bounds = []
    for i, cell in enumerate(cells):
        require(type(cell['cell']) is int and cell['cell'] == i, 'Scalar indices changed')
        require(Fraction(cell['midpoint']) == Fraction(401+2*i, 4000), 'Scalar midpoint changed')
        value = Fraction(cell['certified_upper'])
        require(0 < value < Fraction(99,100), 'Invalid scalar bound')
        require((value*10**12).denominator == 1, 'Scalar output grid changed')
        bounds.append(value)
    maximum = max(bounds)
    require(maximum == Fraction(scalar['maximum_cell_upper']) == Fraction(983856135437,10**12),
            'Scalar maximum differs')
    require([i for i,x in enumerate(bounds) if x == maximum] == [199], 'Wrong maximizing cell')
    finite = read_json(root/'finite_record.json')
    require(finite['bounds'] == CURRENT_BOUNDS, 'Finite bounds differ')
    require(finite['schema'] == 'factorization-profiles-finite-record-v2', 'Finite schema differs')
    require(finite['replay_scope'] == {
        'default_command':'python3 -I -B replay.py',
        'default_check':'Artifact integrity and transcription only.',
        'exact_upper_witness_command':'python3 -I -B code/verify_finite_witnesses.py',
        'exact_upper_witness_depths':[5,6,7,8],
        'exact_upper_witness_expected_results':'witness_verification.json',
        'mathematical_certificate_commands':'README.md'}, 'Replay scope differs')
    require([[r['m'],r['lower'],r['upper']] for r in finite['records']] == CURRENT_BOUNDS,
            'Finite record rows differ')
    missing_counts = {}
    all_pinned = {}
    for row in finite['records']:
        m = row['m']
        if m in (4,5):
            require(digest(root/row['lower_certificate']) == row['lower_certificate_sha256'],
                    'Lower certificate identity differs')
            cutoff = 120 if m == 4 else 789
            require(row['lower_replay_command'] ==
                    f"python3 -I -B verify_collision_cert.py -m {m} -T {cutoff} {row['lower_certificate']}"
                    and row['lower_replay_expected_exit_code'] == 0, 'Lower replay command differs')
        if m >= 5:
            require(digest(root/row['witness']) == row['witness_sha256'], 'Upper witness identity differs')
            witness = read_json(root/row['witness'])
            require(witness['format'] == 'integer-collision-witness-v1', 'Witness format differs')
            require(witness['m'] == m and witness['weight'] == row['upper'], 'Upper witness metadata differs')
            require(type(witness.get('signed_multiplicity_gcd')) is int
                    and witness['signed_multiplicity_gcd'] == 1, 'Signed multiplicity gcd metadata differs')
            require(row['upper_replay_command'] == finite['replay_scope']['exact_upper_witness_command']
                    and row['upper_replay_specification'] == 'witness_verification.json',
                    'Upper replay specification differs')
            for rk,wk in [('witness_length','length'),('witness_E','largest_exponent'),
                          ('witness_support_size','support_size')]:
                require(row[rk] == witness[wk], 'Upper witness summary differs')
            for key in ['quotient_degree','quotient_content']:
                require(row[key] == witness['polynomial'][key], 'Quotient summary differs')
        if m not in (6,7):
            continue
        name = row['manifest']
        require(digest(root/name) == row['manifest_sha256'], 'Finite manifest identity differs')
        source = read_json(root/name)
        require(source['m'] == m and source['T']+1 == row['lower'], 'Finite cutoff differs')
        require(row['lower_replay_command'] == f'python3 -I -B verify_branch_cert.py {name}'
                and row['lower_replay_expected_exit_code'] == 0, 'Branch replay command differs')
        pinned = {}
        prefix = 'components/c%d_T%d/' % (m,source['T'])
        for part in source['pieces']:
            for obj in [part] + ([part['input']] if 'input' in part else []):
                safe_path(obj['path'])
                require(obj['path'].startswith(prefix), 'Unexpected component layout')
                require(obj['path'] not in pinned or pinned[obj['path']] == obj['sha256'],
                        'Conflicting pinned identity')
                pinned[obj['path']] = obj['sha256']
        require(len(pinned) == (12 if m == 6 else 9), 'Unexpected branch component count')
        absent = {n:h for n,h in pinned.items() if not (root/n).is_file()}
        recorded = {obj['path']:obj['sha256'] for obj in row['missing_pieces']}
        require(absent == recorded, 'Missing-piece record differs')
        for n,h in pinned.items():
            if n not in absent:
                require(digest(root/n) == h, 'Supplied branch piece differs')
        require(row['complete_branch_certificate_present'] == (not absent), 'Availability overstatement')
        missing_counts[str(m)] = len(absent)
        all_pinned.update(pinned)
    require(len(all_pinned) == 21, 'Wrong combined component count')
    c8 = finite['records'][-1]
    require(c8['lower_status'] == 'proved by monotonicity'
            and c8['lower_derivation'] == 'C(8) >= C(7) >= 5026', 'Depth-eight lower derivation differs')
    dependency = c8['lower_dependency']
    require(dependency['m'] == 7 and dependency['lower'] == 5026
            and digest(root/dependency['manifest']) == dependency['manifest_sha256'],
            'Depth-eight lower dependency differs')
    index = read_json(root/'certificate_index.json')
    require(index['current_finite_bounds'] == CURRENT_BOUNDS, 'Index finite table differs')
    require(index['schema'] == 'factorization-profiles-certificate-index-v2', 'Index schema differs')
    require(index['replay_scope'] == finite['replay_scope'], 'Index replay scope differs')
    seen = set()
    for item in index['files']:
        safe_path(item['file'])
        require(item['file'] not in seen, 'Duplicate indexed file')
        seen.add(item['file'])
        require(digest(root/item['file']) == item['sha256'], 'Index identity differs: '+item['file'])
        require((root/item['file']).stat().st_size == item['bytes'], 'Index size differs')
    expected_indexed = set(manifest) - {'certificate_index.json','chain_table_v16.pdf','full_manuscript_v16.pdf'}
    require(seen == expected_indexed, 'Index data inventory differs')
    recorded_pins = {p['path']:p['sha256'] for c in index['branch_chains'] for p in c['components']}
    require(recorded_pins == all_pinned, 'Index branch identities differ')
    specification = read_json(root/'witness_verification.json')
    require(specification['schema'] == 'finite-upper-witness-replay-specification-v1'
            and specification['kind'] == 'command-and-expected-results',
            'Witness replay specification schema differs')
    require(specification['expected_status'] == 'PASS'
            and specification['expected_mode'] == 'collision_upper_witnesses'
            and specification['expected_exit_code'] == 0, 'Expected witness result differs')
    require(specification['command'] == finite['replay_scope']['exact_upper_witness_command'],
            'Exact witness command differs')
    require(digest(root/specification['checker']) == specification['checker_sha256'],
            'Expected checker identity differs')
    require([r['m'] for r in specification['checks']] == [5,6,7,8],
            'Witness specification scope differs')
    for row,check in zip(finite['records'][4:],specification['checks']):
        require(check['expected_status'] == 'PASS' and check['file'] == row['witness']
                and check['sha256'] == row['witness_sha256'], 'Expected witness identity differs')
        require(check['weight'] == row['upper'] and check['common_reduced_length'] == row['witness_length']
                and check['union_support_size'] == row['witness_support_size']
                and check['largest_exponent'] == row['witness_E'], 'Expected witness summary differs')
        require(check['quotient_degree'] == row['quotient_degree']
                and check['quotient_content'] == row['quotient_content'], 'Expected quotient summary differs')
        require(check['shifted_products_equal'] == list(range(1,row['m'])),
                'Expected shifted-product scope differs')
    profile = read_json(root/'data/large_row_profile_summary.json')['cases']
    large = read_json(root/'large_row_onsets.json')
    require(len(profile) == len(large['cases']) == 8, 'Wrong large-row table length')
    for original, row in zip(profile, large['cases']):
        for key in ['m','A','first_E','last_zero_E','support_size']:
            require(original[key] == row[key], 'Large-row transcription differs')
        require(original['optimal_diameter_m_cover_count'] == row['diameter_m_witness_cover'],
                'Large-row witness cover differs')
    source_stops = read_json(root/'data/stopping_results_summary.json')
    stops = read_json(root/'stopping_set_records.json')
    require(source_stops['unsigned_onsets'] == stops['unsigned_forced_onset'], 'Unsigned onset table differs')
    require(source_stops['signed_onsets_both_models'] == stops['signed_onsets_boundary_and_all'],
            'Signed onset table differs')
    require([(x['lower'],x['upper']) for x in stops['open_ranges']] == [(27,32),(48,61)],
            'Current stopping ranges differ')
    return {'status':'PASS', 'scope':'Archive integrity and record transcription only; no certificate execution.',
            'manifest_files':len(manifest), 'chain_rows':len(steps),
            'chain_columns':['i','m_i','T_i','l_i','q_i'], 'minimum_integer_join_slack':min(slacks),
            'scalar_cells':len(cells), 'scalar_maximum':str(maximum), 'maximizing_cell':199,
            'current_C_bounds':CURRENT_BOUNDS, 'missing_current_branch_pieces':missing_counts,
            'exact_witness_replay_specifications':[5,6,7,8],
            'default_check_scope':'Artifact integrity and transcription; no mathematical certificate execution.'}


if __name__ == '__main__':
    try:
        require(sys.flags.isolated and sys.dont_write_bytecode, 'Use python3 -I -B replay.py')
        require(len(sys.argv) == 1, 'No arguments; exact mathematical commands are in README.md')
        print(json.dumps(check_tree(Path(__file__).resolve().parent), indent=2))
    except (ValueError, KeyError, TypeError, OSError, csv.Error) as error:
        print(json.dumps({'status':'FAIL','error':str(error)},indent=2))
        raise SystemExit(1)
