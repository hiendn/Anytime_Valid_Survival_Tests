"""Verify frozen PsA results or regenerate the deterministic replay.

The default checks frozen checksums, summaries and manuscript table data.
--replay regenerates the deterministic calculation in a separate build directory.
--results checks an existing replay directory. Every mode prints a JSON receipt.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
RTOL = 1e-12
ATOL = 1e-12
WIDTHS = (3, 6, 12)
WEIGHTS = ('LR', 'GB', 'PP', 'FH', 'GT', 'LR--GT')
CSV_NAMES = tuple(sorted(
    [f'psa_{name}_q{q}.csv' for q in WIDTHS
     for name in ('members', 'cells', 'km', 'endpoints', 'factors')]
    + [f'psa_{name}63.csv' for name in
       ('paths', 'summary', 'counts', 'baseline', 'raw_intervals')]
))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compare_csv(reference, actual):
    a = pd.read_csv(reference)
    b = pd.read_csv(actual)
    require(a.shape == b.shape, f'{reference.name}: shape changed')
    require(list(a) == list(b), f'{reference.name}: columns changed')
    maximum_error = 0.0
    for column in a.columns:
        require(a[column].isna().equals(b[column].isna()),
                f'{reference.name}: missingness changed in {column}')
        if pd.api.types.is_float_dtype(a[column]):
            keep = a[column].notna()
            left = a.loc[keep, column].to_numpy(dtype=float)
            right = b.loc[keep, column].to_numpy(dtype=float)
            require(np.isfinite(left).all() and np.isfinite(right).all(),
                    f'{reference.name}: nonfinite value in {column}')
            if len(left):
                maximum_error = max(maximum_error,
                                    float(np.max(np.abs(left - right))))
            require(np.allclose(left, right, rtol=RTOL, atol=ATOL),
                    f'{reference.name}: numerical difference in {column}')
        else:
            require(a[column].equals(b[column]),
                    f'{reference.name}: integer, Boolean or label changed in {column}')
    return {
        'file': reference.name,
        'rows': len(a),
        'columns': len(a.columns),
        'byte_identical': reference.read_bytes() == actual.read_bytes(),
        'maximum_absolute_error': maximum_error,
    }


def table_rows(path):
    rows = []
    for line in path.read_text().splitlines():
        if re.match(r'^\s*(3|6|12)\s*&', line):
            rows.append([cell.strip() for cell in
                         line.strip().rstrip('\\').split('&')])
    return rows


def verify_tables(results, manuscript, generated):
    counts = pd.read_csv(results / 'psa_counts63.csv').set_index('q')
    summary = pd.read_csv(results / 'psa_summary63.csv').set_index(['q', 'weight'])
    information = []
    evidence = []
    for q in WIDTHS:
        r = counts.loc[q]
        information.append([
            str(q), str(int(r.retained_records)), str(int(r.releases)),
            f'{int(r.informative_tables)}/{int(r.nominal_tables)}',
            f'{int(r.informative_events)}/{int(r.events)}',
        ])
        evidence.append([str(q)] + [
            f'{summary.loc[(q, code), "terminal_e"]:.2f}' for code in WEIGHTS
        ])
    checks = [
        (manuscript / 'tables/psa_information63.tex', information),
        (manuscript / 'tables/psa_summary63.tex', evidence),
    ]
    if generated:
        checks.extend([
            (results / 'psa_information63.tex', information),
            (results / 'psa_evidence_summary63.tex', evidence),
        ])
    for path, expected in checks:
        require(table_rows(path) == expected,
                f'{path.name}: table data differ at published precision')
    return {
        'information_rows': information,
        'terminal_evidence_rows': evidence,
        'canonical_table_data_equal': True,
        'generated_table_data_equal': True if generated else None,
        'comparison': 'exact displayed cells; captions and wrappers excluded',
    }


def verify_path_summaries(results):
    paths = pd.read_csv(results / 'psa_paths63.csv')
    summaries = pd.read_csv(results / 'psa_summary63.csv').set_index(['q', 'weight'])
    require(len(summaries) == len(WIDTHS) * len(WEIGHTS),
            'Summary configuration count changed')
    checked = 0
    for (q, code), group in paths.groupby(['q', 'weight'], sort=False):
        require(group.look_time.is_monotonic_increasing,
                'Evidence releases are not ordered')
        require(np.allclose(np.exp(group.log_e), group.e, rtol=RTOL, atol=ATOL),
                'Evidence and log-evidence differ')
        r = summaries.loc[(q, code)]
        peak = group.loc[group.e.idxmax()]
        expected = [max(1.0, float(peak.e)),
                    float(peak.look_time) if peak.e >= 1 else 0.0,
                    float(group.e.iloc[-1]), float(group.look_time.iloc[-1])]
        observed = [r.max_e, r.max_time, r.terminal_e, r.terminal_time]
        require(np.allclose(expected, observed, rtol=RTOL, atol=ATOL),
                f'q={q}, {code}: summary differs from path')
        crossing = group[group.e >= 20]
        require((len(crossing) == 0 and pd.isna(r.first_crossing_20)) or
                (len(crossing) > 0 and
                 float(crossing.look_time.iloc[0]) == r.first_crossing_20),
                f'q={q}, {code}: crossing time differs from path')
        checked += 1
    require(checked == len(summaries), 'Path configuration count changed')
    for q in WIDTHS:
        wide = paths[paths.q == q].pivot(index='look_time', columns='weight', values='e')
        require(np.allclose((wide.LR + wide.GT) / 2, wide['LR--GT'],
                            rtol=RTOL, atol=ATOL),
                f'q={q}: LR--GT differs from the complete-path mixture')
    return {'path_summary_configurations': checked,
            'complete_LR_GT_mixtures': len(WIDTHS)}


def regenerate(args, parser):
    output = args.output.resolve()
    for frozen in ((HERE / 'results').resolve(), args.reference_results.resolve()):
        if output == frozen or frozen in output.parents:
            parser.error('--output must be outside the archived results directory')
    command = [sys.executable, '-B', str(HERE / 'psa_replay63.py'),
               '--data', str(args.data),
               '--reference-tables', str(args.reference_tables),
               '--output', str(output)]
    environment = os.environ.copy()
    environment.update(MPLCONFIGDIR=str(output / '.matplotlib'),
                       XDG_CACHE_HOME=str(output / '.cache'),
                       PYTHONDONTWRITEBYTECODE='1')
    result = subprocess.run(command, capture_output=True, text=True, env=environment)
    require(result.returncode == 0, 'Replay failed:\n' + result.stderr)
    (output / 'replay.stdout').write_text(result.stdout)
    (output / 'replay.stderr').write_text(result.stderr)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', action='store_true',
                        help='Regenerate the deterministic replay before comparison')
    parser.add_argument('--results', type=Path,
                        help='Compare this existing replay directory with frozen results')
    parser.add_argument('--output', type=Path, default=REPO / 'build/psa_replay63',
                        help='Output for --replay (default: repository build/psa_replay63)')
    parser.add_argument('--reference-results', type=Path, default=HERE / 'results')
    parser.add_argument('--manuscript-root', type=Path, default=REPO)
    parser.add_argument('--data', type=Path,
                        default=REPO / 'revision/round62/clinical/data/psor_msm_1.8.2.csv')
    parser.add_argument('--reference-tables', type=Path,
                        default=REPO / 'revision/round62/clinical/results/psor_tables_native_units62.csv')
    args = parser.parse_args()
    if args.replay and args.results is not None:
        parser.error('Choose --replay or --results, not both')
    mode = 'replayed' if args.replay else ('existing_run' if args.results else 'frozen')
    provenance = json.loads((HERE / 'PROVENANCE63.json').read_text())
    require(sha(HERE / 'psa_replay63.py') == provenance['replay_sha256'],
            'Replay source differs from its recorded version')
    if args.replay:
        for name, path in [('csv', args.data), ('reference_tables', args.reference_tables)]:
            require(sha(path) == provenance['inputs'][name]['sha256'],
                    f'{name}: replay input checksum changed')
    results = (regenerate(args, parser) if args.replay else
               (args.results if args.results is not None else args.reference_results))
    expected_files = provenance['frozen_results_sha256']
    require(set(expected_files) == set(CSV_NAMES), 'Frozen file inventory changed')
    for directory in (results, args.reference_results):
        require({p.name for p in directory.glob('*.csv')} == set(CSV_NAMES),
                f'{directory}: CSV inventory differs from the 20-file replay')
    for name in CSV_NAMES:
        require(sha(args.reference_results / name) == expected_files[name],
                f'{name}: frozen reference checksum changed')
    if mode == 'frozen':
        comparisons = []
        for name in CSV_NAMES:
            frame = pd.read_csv(results / name)
            comparisons.append({'file': name, 'rows': len(frame),
                                'columns': len(frame.columns),
                                'sha256_verified': True})
        checks = provenance['integration_verification']['factor_and_KM_checks']
    else:
        manifest = json.loads((results / 'psa_replay_manifest63.json').read_text())
        require(manifest['data_sha256'] == provenance['inputs']['csv']['sha256'],
                'Replay used a different data export')
        require(manifest['script_sha256'] == sha(HERE / 'psa_replay63.py'),
                'Replay was not generated by the current replay source')
        comparisons = [compare_csv(args.reference_results / name, results / name)
                       for name in CSV_NAMES]
        checks = manifest['verification']
    tables = verify_tables(results, args.manuscript_root, generated=mode != 'frozen')
    path_checks = verify_path_summaries(results)
    require([check['q'] for check in checks] == list(WIDTHS),
            'Verification widths differ from the declared configuration')
    for check in checks:
        require(check['archived_nominal_table_margins_exactly_reproduced'],
                'Archived nominal table margins were not reproduced')
        require(check['independent_KM_error'] < 1e-14,
                'Independent KM check failed')
        require(check['direct_integer_combination_log_factor_max_error'] < 1e-11,
                'Direct factor check failed')
        require(check['conditional_mean_factor_max_error'] < 1e-11,
                'Conditional mean factor check failed')
        require(check['zero_variance_factor_log_error'] == 0,
                'Degenerate comparison contributed a nonunit factor')
    receipt = {
        'status': 'pass',
        'mode': mode,
        'fresh_replay_executed': args.replay,
        'scope': 'deterministic PsA replay; no Monte Carlo or R execution',
        'relative_tolerance': RTOL,
        'absolute_tolerance': ATOL,
        'integers_booleans_labels_and_missingness': 'exact',
        'csv_files': comparisons,
        'csv_count': len(comparisons),
        'csv_row_count': sum(item['rows'] for item in comparisons),
        'byte_identical_csv_count': (sum(item['byte_identical'] for item in comparisons)
                                     if mode != 'frozen' else None),
        'maximum_absolute_error': (max(item['maximum_absolute_error']
                                       for item in comparisons)
                                   if mode != 'frozen' else None),
        'tables': tables,
        'path_summary_checks': path_checks,
        'factor_and_KM_checks': checks,
        'factor_and_KM_checks_source': ('saved integration receipt' if mode == 'frozen'
                                       else 'compared replay manifest'),
        'excluded_from_byte_comparison': [
            'runtime and machine paths in replay manifest',
            'PDF metadata and renderer-specific image bytes',
            'manuscript captions and LaTeX wrapper wording',
        ],
    }
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
