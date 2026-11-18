#!/usr/bin/env python3
"""Optional graphical correspondence check (requires PyMuPDF and NumPy).

Compare separately generated PDFs at 144 dpi. For the canonical GS figure,
also read vector centre lines and error bars and compare their coordinates with
the frozen CSV values. This does not claim that its missing plot source has
been recovered. No PDF or scientific data is modified.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math

import fitz
import numpy as np

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gs_geometry(pdf, data_path):
    with data_path.open(newline='') as stream:
        data = list(csv.DictReader(stream))
    with fitz.open(pdf) as document:
        paths = document[0].get_drawings()
    groups = []
    previous_index = -100
    for i, path in enumerate(paths):
        items = path['items']
        if len(items) != 1 or items[0][0] != 'l':
            continue
        _, a, b = items[0]
        if abs(a.y - b.y) > 1e-5 or b.x - a.x < 100 or not path['color']:
            continue
        if max(abs(c - .69) for c in path['color']) > .002 or abs(path['width'] - .6) > .001:
            continue
        if i - previous_index > 3:
            groups.append([])
        groups[-1].append((i, a, b))
        previous_index = i
    assert len(groups) == 8, 'Expected eight GS panels.'
    panels = []; max_point_error = max_errorbar_error = 0.; point_count = bar_count = 0
    for panel, grid in enumerate(groups):
        sc = 'S1' if panel < 4 else 'S2'
        scheme = 'interval' if panel % 2 == 0 else 'exact'
        power = panel % 4 < 2
        metric = 'rejection_probability' if power else 'mean_capped_stop'
        error_column = 'mcse' if power else 'mean_capped_stop_mcse'
        top_value = 1 if power else (8 if sc == 'S1' else 10)
        assert len(grid) == (5 if not power and sc == 'S1' else 6)
        start = grid[0][0]
        end = groups[panel + 1][0][0] if panel + 1 < len(groups) else len(paths)
        part = paths[start:end]
        left, right = grid[0][1].x, grid[0][2].x
        bottom, top = grid[0][1].y, grid[-1][1].y
        scale = (bottom - top) / top_value
        curves = []
        for path in part:
            items = path['items']
            if len(items) == 4 and all(x[0] == 'l' for x in items):
                points = [items[0][1]] + [x[2] for x in items]
                if all(b.x > a.x for a, b in zip(points, points[1:])):
                    curves.append((path, points))
        methods = ['E_all', 'GS_calibrated', 'OBF_1.96', 'Fixed'] if scheme == 'interval' else [
            'E_all', 'E_annual', 'GS_calibrated', 'OBF_1.96', 'Fixed']
        assert len(curves) == len(methods)
        for method, (curve, points) in zip(methods, curves):
            selected = sorted((r for r in data if r['scenario'] == sc and r['scheme'] == scheme and
                               r['procedure'] == method), key=lambda r: int(r['n']))
            assert [int(r['n']) for r in selected] == [100, 200, 500, 1000, 2000]
            bars = []
            for path in part:
                items = path['items']
                if path['color'] == curve['color'] and len(items) == 1 and items[0][0] == 'l' and abs(path['width'] - 1.4) < .001:
                    _, a, b = items[0]
                    if (abs(a.x - b.x) < 1e-5 and left <= a.x <= right and
                            top - 20 <= a.y <= bottom + 20):
                        bars.append((a, b))
            bars.sort(key=lambda pair: pair[0].x)
            assert len(bars) == 5, (sc, scheme, metric, method, len(bars))
            for row, point, bar in zip(selected, points, bars):
                x = left + math.log(int(row['n']) / 80) / math.log(2500 / 80) * (right - left)
                y = bottom - float(row[metric]) * scale
                se = float(row[error_column]) * scale
                max_point_error = max(max_point_error, abs(x - point.x), abs(y - point.y))
                actual_y = sorted([bar[0].y, bar[1].y])
                max_errorbar_error = max(max_errorbar_error, abs(bar[0].x - x), abs(actual_y[0] - (y - se)), abs(actual_y[1] - (y + se)))
                point_count += 1; bar_count += 1
        panels.append({'scenario': sc, 'scheme': scheme, 'metric': metric, 'visible_series': methods})
    # FitZ returns single-precision coordinates; 0.00015 point is far below a
    # rendered pixel and covers that extraction precision, not data rounding.
    assert max_point_error < .00015 and max_errorbar_error < .00015
    return {'status': 'passed', 'canonical_sha256': sha(pdf), 'data_sha256': sha(data_path),
            'visible_center_points_checked': point_count, 'visible_error_bars_checked': bar_count,
            'coincident_interval_E_annual_points': 20,
            'coincidence_check': 'Exact equality of the E_all and E_annual saved values is checked by verify_figure_sources.py.',
            'maximum_center_coordinate_error_points': max_point_error,
            'maximum_errorbar_coordinate_error_points': max_errorbar_error,
            'coordinate_tolerance_points': .00015, 'panels': panels,
            'scope': 'Numerical agreement at PDF vector-coordinate precision; no original GS plotting-source recovery claim.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--canonical-dir', type=Path, default=HERE)
    parser.add_argument('--generated-dir', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    specs = json.loads((HERE / 'FIGURE_SOURCES.json').read_text())
    comparisons = {}
    for name, item in specs['figures'].items():
        original = args.canonical_dir / item['PDF']
        generated = args.generated_dir / item['PDF']
        assert sha(original) == item['canonical_sha256'], name
        with fitz.open(original) as a, fitz.open(generated) as b:
            ap = a[0].get_pixmap(matrix=fitz.Matrix(2, 2), alpha=False)
            bp = b[0].get_pixmap(matrix=fitz.Matrix(2, 2), alpha=False)
            same_size = (ap.width, ap.height) == (bp.width, bp.height)
            same_pixels = same_size and ap.samples == bp.samples
            comparisons[name] = {'canonical_sha256': sha(original), 'generated_sha256': sha(generated),
                                 'byte_identical': sha(original) == sha(generated),
                                 'same_raster_dimensions_144dpi': same_size, 'pixels_identical_144dpi': same_pixels,
                                 'canonical_size_points': [a[0].rect.width, a[0].rect.height],
                                 'generated_size_points': [b[0].rect.width, b[0].rect.height]}
            if same_size:
                aa = np.frombuffer(ap.samples, dtype=np.uint8)
                bb = np.frombuffer(bp.samples, dtype=np.uint8)
                comparisons[name]['changed_channel_fraction'] = float((aa != bb).mean())
    report = {'status': 'completed', 'method': 'PyMuPDF vector inspection plus 144-dpi RGB raster comparison',
              'pymupdf': fitz.VersionBind, 'figure_comparisons': comparisons,
              'GS_numeric_geometry': gs_geometry(args.canonical_dir / 'gs_calibration61.pdf', HERE / 'data/gs_calibration.csv'),
              'all_eight_canonical_PDFs_preserved': True,
              'R_runtime_executed': False, 'original_GS_plot_source_recovered': False,
              'checker_sha256': sha(Path(__file__))}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'pixel_identical_figures': sum(r['pixels_identical_144dpi'] for r in comparisons.values()),
                      'figures': len(comparisons), 'GS_numeric_geometry': report['GS_numeric_geometry']['status']}, indent=2))


if __name__ == '__main__':
    main()
