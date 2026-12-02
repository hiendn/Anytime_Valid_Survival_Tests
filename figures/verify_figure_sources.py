#!/usr/bin/env python3
"""Verify canonical assets or separately generated Python/R renderings.

Uses the standard library and Poppler pdfinfo. Exact CSV field comparison is
performed against each frozen source that is present. --require-frozen-sources
makes every frozen source file mandatory. No simulation or manuscript is changed.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PROFILES = ('LR', 'GB', 'PP', 'FH', 'GT', 'LR--GT')
SAMPLE_SIZES = {100, 200, 500, 1000, 2000}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    with Path(path).open(newline='') as stream:
        return list(csv.DictReader(stream))


def source_rows(name, rows):
    if name == 'primary_comparison.csv':
        return [r for r in rows if r['procedure'] in ('E_growth', 'E_power', 'GS', 'Fixed')]
    if name == 'pilot_curves.csv':
        return [r for r in rows if r['n'] in ('100', '200') and r['alpha'] == '0.05']
    if name == 'gs_calibration.csv':
        return [r for r in rows if r['truth'] == 'Alternative']
    if name == 'cav_evidence.csv':
        return [r for r in rows if r['q'] == '0.25' and r['floor'] == '0.5' and r['delay_death'] == 'False']
    if name == 'psa_evidence.csv':
        return [r for r in rows if r['q'] == '6.0']
    if name == 'coefficient_operating_characteristics.csv':
        return [r for r in rows if r['truth'] == 'Alternative' and r['alpha'] == '0.05'
                and r['procedure'] in ('E_growth', 'E_power')]
    raise ValueError('Unknown input ' + name)


def numerical_checks(data):
    checks = {}
    primary = data['primary_comparison.csv']
    keys = [tuple(r[k] for k in ('scenario', 'n', 'scheme', 'truth', 'alpha', 'procedure')) for r in primary]
    require(len(set(keys)) == 320, 'Primary comparison cells are not unique/complete.')
    require({int(r['n']) for r in primary} == SAMPLE_SIZES, 'Wrong primary sample-size grid.')
    error_probability = error_mcse = 0.
    for r in primary:
        n, count, p, se = int(r['replicates']), int(r['crossings']), float(r['probability']), float(r['mcse'])
        require(n > 0 and 0 <= count <= n and 0 <= p <= 1 and se >= 0, 'Invalid primary probability/count.')
        error_probability = max(error_probability, abs(p - count / n))
        error_mcse = max(error_mcse, abs(se - math.sqrt(p * (1 - p) / n)))
    require(error_probability < 1e-14 and error_mcse < 1e-14, 'Primary probability or MCSE differs from counts.')
    checks['primary'] = {'probability_count_max_error': error_probability, 'binomial_mcse_max_error': error_mcse}
    pilot = data['pilot_curves.csv']
    groups = {}
    for r in pilot:
        key = tuple(r[k] for k in ('scenario', 'n', 'scheme', 'alpha'))
        groups.setdefault(key, []).append(r)
        require(float(r['eta']) < 0 and 0 <= float(r['crossing_probability']) <= 1, 'Invalid pilot point.')
    markers = 0
    require(len(groups) == 8, 'Wrong number of pilot curves.')
    for key, rows in groups.items():
        require(len(rows) == 50 and len({r['eta'] for r in rows}) == 50, 'Wrong pilot grid: ' + str(key))
        for selection in ('selected_growth', 'selected_power'):
            count = sum(r[selection].lower() == 'true' for r in rows)
            require(count == 1, 'Each curve must have exactly one marker for ' + selection)
            markers += count
    checks['pilot'] = {'curve_points': len(pilot), 'selection_markers': markers, 'level': .05}
    gs = data['gs_calibration.csv']
    require({r['procedure'] for r in gs} == {'E_all', 'E_annual', 'GS_calibrated', 'OBF_1.96', 'Fixed'}, 'Wrong GS series.')
    gs_error = 0.
    for r in gs:
        p, n = float(r['rejection_probability']), int(r['replicates'])
        require(n == 5000 and 0 <= p <= 1, 'Wrong GS probability or evaluation size.')
        require(abs(p * n - round(p * n)) < 1e-9, 'GS probability is inconsistent with an integer rejection count.')
        gs_error = max(gs_error, abs(float(r['mcse']) - math.sqrt(p * (1 - p) / n)))
        require(0 <= float(r['mean_capped_stop']) <= (8 if r['scenario'] == 'S1' else 10), 'GS capped duration exceeds horizon.')
        require(float(r['mean_capped_stop_mcse']) >= 0, 'Invalid GS duration MCSE.')
    require(gs_error < 1e-14, 'GS power MCSE is inconsistent with its probability.')
    indexed = {(r['scenario'], r['n'], r['scheme'], r['procedure']): r for r in gs}
    require(len(indexed) == 100, 'Wrong GS cell count.')
    for sc in ('S1', 'S2'):
        for n in SAMPLE_SIZES:
            a, b = (indexed[(sc, str(n), 'interval', m)] for m in ('E_all', 'E_annual'))
            require(all(a[k] == b[k] for k in ('rejection_probability', 'mcse', 'mean_capped_stop', 'mean_capped_stop_mcse')),
                    'The interval E curves no longer coincide.')
    checks['GS'] = {'power_points': 100, 'duration_points': 100, 'binomial_mcse_max_error': gs_error,
                    'duration_error_column': 'mean_capped_stop_mcse', 'nonrejections': 'included at the planned horizon'}
    for name, expected, width in [('cav_evidence.csv', 51, .25), ('psa_evidence.csv', 4, 6.)]:
        rows = data[name]
        require({r['weight'] for r in rows} == set(PROFILES), 'Wrong clinical profiles: ' + name)
        require(all(float(r['q']) == width for r in rows), 'Wrong reference width: ' + name)
        grouped = {c: [r for r in rows if r['weight'] == c] for c in PROFILES}
        reference_times = None
        log_error = 0.
        for code, path in grouped.items():
            times = [float(r['look_time']) for r in path]
            require(len(path) == expected and all(b > a for a, b in zip(times, times[1:])), 'Invalid clinical release order: ' + code)
            if reference_times is None:
                reference_times = times
            require(times == reference_times, 'Clinical profiles use different release times.')
            if name == 'psa_evidence.csv':
                require(times == [6., 12., 18., 24.], 'PsA stored release times changed.')
            for r in path:
                e = float(r['e']); require(math.isfinite(e) and e > 0, 'Invalid evidence value.')
                log_error = max(log_error, abs(math.log(e) - float(r['log_e'])))
        mix_error = max(abs(float(m['e']) - (float(a['e']) + float(b['e'])) / 2)
                        for m, a, b in zip(grouped['LR--GT'], grouped['LR'], grouped['GT']))
        require(log_error < 1e-12 and mix_error < 1e-10, 'Clinical log evidence or arithmetic mixture check failed.')
        checks[name] = {'profiles': 6, 'release_points_per_profile': expected,
                        'log_evidence_max_error': log_error, 'arithmetic_mixture_max_error': mix_error,
                        'initial_evidence': 1, 'step_convention': 'right-continuous after complete release',
                        'time_units': 'stored time units' if name == 'psa_evidence.csv' else 'years'}
    return checks


def pdf_info(pdf):
    text = subprocess.check_output(['pdfinfo', str(pdf)], text=True)
    producer = re.search(r'^Producer:\s*(.+)$', text, re.M)
    size = re.search(r'^Page size:\s+([\d.]+) x ([\d.]+) pts', text, re.M)
    require(bool(producer and size and re.search(r'^Pages:\s+1$', text, re.M)), 'Invalid single-page PDF: ' + pdf.name)
    return producer.group(1), tuple(map(float, size.groups()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=HERE, help='Canonical directory or separate generated output directory.')
    parser.add_argument('--output', type=Path, required=True, help='JSON verification report destination.')
    parser.add_argument('--mode', choices=('auto', 'canonical', 'python', 'r'), default='auto')
    parser.add_argument('--archive-root', type=Path, default=ROOT / 'revision', help='Directory containing round61, round62 and round63.')
    parser.add_argument('--require-frozen-sources', action='store_true')
    args = parser.parse_args()
    # Verification receipts belong in build/ or outside the repository. Resolve
    # symlinks as well, so --output cannot overwrite a checked-in source/asset.
    args.output = args.output.resolve()
    if (args.output.is_relative_to(ROOT.resolve()) and
            not args.output.is_relative_to((ROOT / 'build').resolve())):
        parser.error('--output must be under build/ or outside the repository; versioned paths are protected.')
    specs = json.loads((HERE / 'FIGURE_SOURCES.json').read_text())
    meta = json.loads((HERE / 'data/DATA_MANIFEST.json').read_text())
    data = {}; inputs = {}; copied_rows = copied_fields = frozen_comparisons = 0
    for name, item in meta['files'].items():
        path = HERE / 'data' / name; rows = read(path)
        require(sha(path) == item['sha256'] and len(rows) == item['rows'], 'Compact input hash/row mismatch: ' + name)
        require(list(rows[0]) == item['columns'], 'Compact input columns differ: ' + name)
        data[name] = rows; copied_rows += len(rows); copied_fields += len(rows) * len(item['columns'])
        source = args.archive_root / Path(item['source']).relative_to('revision')
        if source.is_file():
            require(sha(source) == item['source_sha256'], 'Frozen source hash changed: ' + item['source'])
            selected = source_rows(name, read(source))
            require([{k: r[k] for k in item['columns']} for r in selected] == rows, 'Copied CSV fields differ: ' + name)
            frozen_comparisons += 1
        else:
            require(not args.require_frozen_sources, 'Frozen source is missing: ' + item['source'])
        inputs[name] = {'rows': len(rows), 'fields': len(rows) * len(item['columns']), 'sha256': sha(path),
                        'source': item['source'], 'source_sha256': item['source_sha256'],
                        'compared_to_frozen_source': source.is_file()}
    numerical = numerical_checks(data)
    mode = args.mode
    if mode == 'auto':
        if (args.output_dir / 'PYTHON_FIGURE_INVENTORY.json').is_file():
            mode = 'python'
        else:
            first = args.output_dir / (next(iter(specs['figures'])) + '_inventory.csv')
            mode = 'r' if first.is_file() and 'R' in read(first)[0] else 'canonical'
    python_inventory = None
    if mode == 'python':
        python_inventory = json.loads((args.output_dir / 'PYTHON_FIGURE_INVENTORY.json').read_text())
        require(python_inventory['asset_kind'] == 'python-alternative' and python_inventory['simulations_run'] is False,
                'Incorrect Python inventory kind.')
    figures = {}
    for name, spec in specs['figures'].items():
        pdf = args.output_dir / spec['PDF']; require(pdf.is_file(), 'Missing figure: ' + name)
        producer, size = pdf_info(pdf)
        actual_sha = sha(pdf)
        require(max(abs(a - b) for a, b in zip(size, spec['canonical_size_points'])) <= (.51 if mode == 'r' else .01),
                'Unexpected figure dimensions: ' + name)
        r_source = HERE / spec['R_source']
        require(r_source.is_file() and "render_current_figure('" + name + "'" in r_source.read_text(), 'Missing matching R entry point: ' + name)
        if mode == 'canonical':
            require(actual_sha == spec['canonical_sha256'], 'Canonical PDF hash mismatch: ' + name)
            require(producer == spec['canonical_producer'], 'Canonical PDF producer changed: ' + name)
            inv = read(args.output_dir / (name + '_inventory.csv'))
            require(len(inv) == 1 and inv[0]['asset_kind'] == 'canonical', 'Incorrect canonical inventory kind: ' + name)
            require(inv[0]['PDF_sha256'] == actual_sha and inv[0]['data_sha256'] == sha(HERE / spec['data']),
                    'Canonical inventory hashes differ: ' + name)
        elif mode == 'r':
            require(bool(re.match(r'R(?: version)? \d+[.]\d+', producer)), 'Generated R output has wrong producer: ' + name)
            rows = read(args.output_dir / (name + '_inventory.csv')); require(len(rows) == 1, 'Invalid R inventory.')
            item = rows[0]
            require(item['figure'] == name and item['data_CSV'] == spec['data'] and int(item['plotted_values']) == spec['plotted_values'],
                    'R figure/source/value-count inventory mismatch: ' + name)
            for key, path in [('source_MD5', r_source), ('helper_MD5', HERE / 'figure_helpers.R'),
                              ('data_MD5', HERE / spec['data']), ('PDF_MD5', pdf)]:
                require(hashlib.md5(path.read_bytes()).hexdigest() == item[key], 'R inventory mismatch: ' + name + '/' + key)
        else:
            require(producer.startswith('Matplotlib pdf backend'), 'Wrong Python PDF producer: ' + name)
            item = python_inventory['figures'][name]
            require(item['PDF_sha256'] == actual_sha and item['source_sha256'] == sha(HERE / 'reproduce_figures.py') and
                    item['data_sha256'] == sha(HERE / spec['data']) and item['plotted_values'] == spec['plotted_values'],
                    'Python source/data/PDF inventory mismatch: ' + name)
        figures[name] = {'asset_kind': 'canonical' if mode == 'canonical' else mode + '-alternative',
                         'PDF': pdf.name, 'PDF_sha256': actual_sha, 'PDF_producer': producer, 'PDF_size_points': size,
                         'byte_identical_to_canonical': actual_sha == spec['canonical_sha256'],
                         'R_source': spec['R_source'], 'R_source_sha256': sha(r_source),
                         'data': spec['data'], 'data_sha256': sha(HERE / spec['data']),
                         'plotted_values': spec['plotted_values'], 'python_route': spec['python_route']}
    report = {'status': 'passed', 'mode': mode, 'generated_utc': datetime.now(timezone.utc).isoformat(),
              'scope': 'Canonical PDF identity or separately generated renderer outputs, exact frozen input fields, and numeric consistency checks.',
              'figures': figures, 'data_inputs': inputs, 'numerical_checks': numerical,
              'copied_rows': copied_rows, 'copied_fields': copied_fields,
              'frozen_source_files_compared': frozen_comparisons, 'frozen_source_files_expected': len(inputs),
              'canonical_PDFs_verified': mode == 'canonical', 'generated_R_PDFs_verified': mode == 'r',
              'generated_Python_PDFs_verified': mode == 'python',
              'original_gs_python_source_recovered': False, 'no_Monte_Carlo_run': True,
              'checker_sha256': sha(__file__)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: report[k] for k in ('status', 'mode', 'copied_rows', 'copied_fields', 'frozen_source_files_compared')}, indent=2))


if __name__ == '__main__':
    main()
