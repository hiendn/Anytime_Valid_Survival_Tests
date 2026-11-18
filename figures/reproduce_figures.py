#!/usr/bin/env python3
"""Render the eight figures from saved values; never rerun a simulation.

Seven drawing routines retain the recovered Matplotlib plotting statements.
The GS routine is a documented reconstruction because its original plotting
script was not recovered. Included canonical PDFs remain separate assets.
"""
from pathlib import Path
import argparse
import hashlib
import json
import platform

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SOURCES = json.loads((HERE / 'FIGURE_SOURCES.json').read_text())
PROFILES = ['LR', 'GB', 'PP', 'FH', 'GT', 'LR--GT']
SIZES = [100, 200, 500, 1000, 2000]
SIM_STYLE = {'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
             'legend.fontsize': 9, 'pdf.fonttype': 42, 'ps.fonttype': 42,
             'axes.spines.top': False, 'axes.spines.right': False}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def primary(data, name):
    """Recovered make_outputs62.py plotting loop, with explicit arguments."""
    alpha = .05 if name.endswith('005') else .025
    metric = 'Alternative' if name.startswith('power') else 'Null'
    methods = ['E_growth', 'E_power', 'GS', 'Fixed']
    styles = {'E_growth': ('#2166ac', 'o', 'Growth-selected E'),
              'E_power': ('#b2182b', 's', 'Power-selected E'),
              'GS': ('#1b7837', '^', 'Calibrated GS'),
              'Fixed': ('#6a3d9a', 'D', 'Terminal score')}
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.35), sharex=True, sharey=True)
    for i, sc in enumerate(['S1', 'S2']):
        for j, scheme in enumerate(['exact', 'interval']):
            ax = axes[i, j]
            for method in methods:
                if metric == 'Null' and method == 'Fixed':
                    continue
                z = data[(data.scenario == sc) & (data.scheme == scheme) &
                         (data.alpha == alpha) & (data.truth == metric) &
                         (data.procedure == method)].sort_values('n')
                assert z.n.tolist() == SIZES
                col, mark, label = styles[method]
                ax.errorbar(z.n, z.probability, yerr=z.mcse, color=col,
                            marker=mark, label=label, lw=1.35, ms=4, capsize=2)
            ax.set_title(f'{sc}: {"exact failures" if scheme == "exact" else "annual intervals"}')
            ax.set_xscale('log'); ax.set_xlim(80, 2500)
            ax.set_xticks(SIZES); ax.set_xticklabels([str(n) for n in SIZES])
            ax.grid(axis='y', alpha=.2)
            ax.set_ylim((-.015, 1.02) if metric == 'Alternative'
                        else (0, .065 if alpha == .05 else .035))
            if metric == 'Null':
                ax.axhline(alpha, ls=':', color='.35', lw=.9)
            if j == 0:
                ax.set_ylabel('Power' if metric == 'Alternative' else 'Null crossing probability')
            if i == 1:
                ax.set_xlabel('Total sample size')
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=2,
               bbox_to_anchor=(.5, -.005), frameon=False)
    fig.tight_layout(rect=(0, .105, 1, 1))
    return fig


def pilot(curves):
    """Recovered make_outputs62.py pilot section; shared y scale is retained."""
    fig, axes = plt.subplots(2, 2, figsize=(7, 5.3), sharex=True, sharey=True)
    for i, sc in enumerate(['S1', 'S2']):
        for j, n in enumerate([100, 200]):
            ax = axes[i, j]
            for scheme, ls in [('exact', '-'), ('interval', '--')]:
                z = curves[(curves.scenario == sc) & (curves.n == n) &
                           (curves.scheme == scheme) & (curves.alpha == .05)].sort_values('eta')
                assert len(z) == 50
                ax.plot(-z.eta, z.crossing_probability, ls=ls, color='#333333',
                        lw=1.2, label=scheme.capitalize())
                for col, objective in [('#2166ac', 'growth'), ('#b2182b', 'power')]:
                    selected = z[z['selected_' + objective]]
                    assert len(selected) == 1
                    r = selected.iloc[0]
                    ax.scatter(-r.eta, r.crossing_probability, c=col,
                               marker='o' if objective == 'growth' else 's', s=27, zorder=4,
                               label=objective.capitalize() + ' selection' if scheme == 'exact' else None)
            ax.set_title(f'{sc}, n={n}'); ax.grid(axis='y', alpha=.2)
            if i == 1:
                ax.set_xlabel(r'Tilt magnitude $|\eta|$')
            if j == 0:
                ax.set_ylabel('Pilot crossing probability')
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=2, frameon=False)
    fig.tight_layout(rect=(0, .12, 1, 1))
    return fig


def clinical(paths, name):
    """Recovered CAV/PsA drawing statements; data already select the width."""
    psa = name == 'psa_evidence63'
    fig, ax = plt.subplots(figsize=(7.6, 4.25 if psa else 4.65))
    colors = ['#185778', '#bb6631', '#368578', '#9263a2', '#ae3d47', '#666666']
    for code, color in zip(PROFILES, colors):
        z = paths[paths.weight == code]
        assert len(z) == (4 if psa else 51)
        assert np.all(np.diff(z.look_time) > 0)
        ax.step(np.r_[0, z.look_time], np.r_[1, z.e], where='post',
                label=code.replace('--', '–'), lw=1.8, color=color)
    ax.set_yscale('log'); ax.axhline(20, color='#333333', ls='--', lw=1)
    ax.text(23.5 if psa else 18, 22 if psa else 23, 'Reference 20',
            ha='right', va='bottom', fontsize=9)
    ax.set(xlabel='Aligned follow-up (stored time units)' if psa else
           'Aligned follow-up since transplantation (years)',
           ylabel='Descriptive accumulated evidence', xlim=(0, 24.5 if psa else 18.5))
    ticks = [.5, 1, 2, 5, 10, 20] if psa else [.1, 1, 10, 100, 1000]
    ax.set_xticks(np.arange(0, 25, 6) if psa else np.arange(0, 19, 3))
    ax.set_yticks(ticks)
    ax.set_yticklabels(['0.5', '1', '2', '5', '10', '20'] if psa else ['0.1', '1', '10', '100', '1000'])
    ax.spines[['top', 'right']].set_visible(False); ax.grid(axis='y', alpha=.2)
    ax.legend(loc='upper center', bbox_to_anchor=(.5, 1.17), ncol=6,
              frameon=False, handlelength=1.5, columnspacing=1)
    fig.tight_layout()
    return fig


def gs(data):
    """Numerically faithful new rendering; the original plot script is missing."""
    methods = ['E_all', 'E_annual', 'GS_calibrated', 'OBF_1.96', 'Fixed']
    labels = ['E: every release', 'E: annual looks', 'Calibrated GS', 'OBF(1.96)', 'Fixed endpoint']
    colors = ['#116b97', '#39a5c5', '#df6726', '#8a8a8a', '#333333']
    marks = ['o', 's', '^', 'D', 'x']; lines = ['-', '--', '-', '-.', ':']
    fig, axes = plt.subplots(4, 2, figsize=(7.2, 9.5), sharex=True)
    for i, sc in enumerate(['S1', 'S2']):
        for j, scheme in enumerate(['interval', 'exact']):
            for k, metric in enumerate(['rejection_probability', 'mean_capped_stop']):
                ax = axes[2 * i + k, j]
                for method, label, color, mark, line in zip(methods, labels, colors, marks, lines):
                    z = data[(data.scenario == sc) & (data.scheme == scheme) &
                             (data.procedure == method)].sort_values('n')
                    assert z.n.tolist() == SIZES
                    err = z.mcse if k == 0 else z.mean_capped_stop_mcse
                    ax.errorbar(z.n, z[metric], yerr=err, label=label, color=color,
                                marker=mark, ls=line, lw=1.2, ms=3.8, capsize=2)
                ax.set_xscale('log'); ax.set_xlim(80, 2500)
                ax.set_xticks(SIZES); ax.set_xticklabels([str(n) for n in SIZES])
                cap = 8 if sc == 'S1' else 10
                ax.set_ylim((0, 1.04) if k == 0 else (0, cap * 1.04))
                ax.set_yticks(np.arange(0, 1.01, .2) if k == 0 else np.arange(0, cap + .1, 2))
                ax.grid(axis='y', alpha=.2)
                if j == 0:
                    ax.set_ylabel(('Timing effect' if sc == 'S1' else 'Cure difference') + '\n' +
                                  ('Power by planned end' if k == 0 else 'Mean capped duration (years)'))
                else:
                    ax.tick_params(labelleft=False)
                if i == 0 and k == 0:
                    ax.set_title('Interval observations' if scheme == 'interval' else 'Exact observations')
                if i == 1 and k == 1:
                    ax.set_xlabel('Total sample size')
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', ncol=3, frameon=False)
    fig.subplots_adjust(left=.14, right=.98, top=.91, bottom=.105, hspace=.23, wspace=.12)
    fig.text(.5, .037, '5,000 alternative datasets per design; bars show one Monte Carlo SE.', ha='center', fontsize=8)
    fig.text(.5, .019, 'The two E curves coincide for annual interval observations.', ha='center', fontsize=8)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE.parent / 'build/figures-python')
    parser.add_argument('--figures', nargs='+', choices=list(SOURCES['figures']), default=list(SOURCES['figures']))
    args = parser.parse_args()
    output = args.output.resolve()
    if output == HERE:
        parser.error('Use a separate output directory; canonical PDFs are preserved.')
    output.mkdir(parents=True, exist_ok=True)
    figures = {}
    data_manifest = json.loads((HERE / 'data/DATA_MANIFEST.json').read_text())
    for name in args.figures:
        spec = SOURCES['figures'][name]
        input_path = HERE / spec['data']
        assert sha(input_path) == data_manifest['files'][input_path.name]['sha256']
        data = pd.read_csv(input_path)
        # Clinical original scripts run in Matplotlib's default style. Isolating
        # rcParams prevents simulation styles leaking into their fonts or ticks.
        with plt.rc_context(matplotlib.rcParamsDefault):
            if name not in ('cav_evidence62', 'psa_evidence63'):
                plt.rcParams.update(SIM_STYLE)
            if name.startswith(('power_comparison', 'null_comparison')):
                fig = primary(data, name)
            elif name == 'pilot_power_vs_eta62':
                fig = pilot(data)
            elif name == 'gs_calibration61':
                fig = gs(data)
            else:
                fig = clinical(data, name)
            pdf = output / (name + '.pdf')
            # No timestamp in new files; exact canonical-byte equality is not asserted.
            fig.savefig(pdf, bbox_inches=None if name == 'gs_calibration61' else 'tight',
                        metadata={'CreationDate': None, 'ModDate': None})
            plt.close(fig)
        figures[name] = {'asset_kind': 'python-alternative', 'PDF': pdf.name,
                         'PDF_sha256': sha(pdf), 'source': 'reproduce_figures.py',
                         'source_sha256': sha(__file__), 'data': spec['data'],
                         'data_sha256': sha(input_path), 'plotted_values': spec['plotted_values'],
                         'route': spec['python_route'],
                         'byte_identical_to_canonical': sha(pdf) == spec['canonical_sha256']}
    report = {'asset_kind': 'python-alternative', 'python': platform.python_version(),
              'matplotlib': matplotlib.__version__, 'numpy': np.__version__, 'pandas': pd.__version__,
              'simulations_run': False, 'figures': figures}
    (output / 'PYTHON_FIGURE_INVENTORY.json').write_text(json.dumps(report, indent=2) + '\n')
    print(f'Rendered {len(figures)} figures from saved values in {output}')


if __name__ == '__main__':
    main()
