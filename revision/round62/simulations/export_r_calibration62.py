#!/usr/bin/env python3
"""Export frozen NumPy GS inputs to plain CSV for the native R driver."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
CAL = HERE.parents[1] / 'round61/work/gs_calibration61/final_verified_results'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', type=Path, default=HERE/'r_calibration')
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
rows = []
sources = {}
for source in sorted(CAL.glob('calibration_*.npz')):
    scenario, sample, scheme = source.stem[len('calibration_'):].split('_')
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    sources[source.name] = digest
    with np.load(source) as z:
        fractions = z['information_fraction']
        maxima = np.sort(z['max_score'])
        for alpha in (.05, .025):
            rank = int(np.ceil((len(maxima)+1)*(1-alpha)))
            critical = float(maxima[rank-1])
            for time, fraction in enumerate(fractions, 1):
                rows.append(dict(scenario=scenario,n=int(sample[1:]),scheme=scheme,alpha=alpha,
                    time=time,information_fraction=float(fraction),critical=critical,
                    calibration_reps=len(maxima),order_statistic=rank,source_sha256=digest))
with (args.output/'calibration.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
receipt=dict(scope='Lossless scalar export of frozen information fractions and recalculated order-statistic GS constants; no calibration datasets regenerated.',
    rows=len(rows),source_files=sources,numpy=np.__version__,
    csv_sha256=hashlib.sha256((args.output/'calibration.csv').read_bytes()).hexdigest())
(args.output/'manifest.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
