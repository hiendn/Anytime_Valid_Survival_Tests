#!/usr/bin/env python3
"""Cross-check native R primary selections and outcomes on exported R subjects.

Run the R primary driver with --export-subjects and use a bounded audit run.
No datasets are simulated here and the frozen manuscript results are untouched.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.stats import norm
import guarded_engine61 as eng
from run_tuning_comparison62 import ALPHAS, CAL, GRID, eta_stat, log_paths, prepared, selected_index

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--input',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
meta=json.loads((args.input/'design_and_validation.json').read_text())
ledger=pd.read_csv(args.input/'seed_ledger.csv')
expected_sources={f"subjects_{r.scenario}_n{r.n}_phase{r.phase}_batch{r.batch}.csv.gz" for r in ledger.itertuples()}
actual_sources={p.name for p in args.input.glob('subjects_*.csv.gz')}
assert actual_sources==expected_sources,('Incomplete exported subject batches',expected_sources-actual_sources,actual_sources-expected_sources)
assert len(ledger.seed.unique())==len(ledger)
selected=pd.read_csv(args.input/'selected_eta.csv')
curves=pd.read_csv(args.input/'pilot_curves.csv')
cal_csv=pd.read_csv(Path(__file__).resolve().parent/'r_calibration/calibration.csv')
scenarios={s.name:s for s in eng.SCENARIOS}
pilots={};raw={};checked=0;terminal_error=0.;pilot_error=0.;gs_input_error=0.
for source in sorted(args.input.glob('subjects_*.csv.gz')):
    m=re.fullmatch(r'subjects_(S[12])_n(\d+)_phase([012])_batch(\d+)\.csv\.gz',source.name)
    if not m:raise AssertionError(source)
    name,n,phase,batch=m.group(1),*map(int,m.group(2,3,4))
    sc=scenarios[name]
    subjects=pd.read_csv(source)
    reps=int(subjects.replicate.max())
    expected_batch=ledger[(ledger.scenario==name)&(ledger.n==n)&(ledger.phase==phase)&(ledger.batch==batch)]
    assert len(expected_batch)==1 and reps==int(expected_batch.replicates.iloc[0]) and len(subjects)==reps*n
    dat=tuple(subjects[c].to_numpy().reshape(reps,n) for c in ['group','event','censor'])
    dat=(dat[0].astype(int),dat[1],dat[2].astype(int))
    for scheme in eng.SCHEMES:
        obj=prepared(dat,sc,scheme)
        if phase==0:
            terminal=[];maximum=[]
            for eta in GRID:
                le,_=log_paths(obj,float(eta));terminal.append(le[:,-1]);maximum.append(np.maximum(0,le.max(1)))
            pilots.setdefault((name,n,scheme),[]).append((batch,np.column_stack(terminal),np.column_stack(maximum)))
            continue
        truth='Null' if phase==1 else 'Alternative'
        key=(name,n,truth)
        if key not in raw:raw[key]=pd.read_csv(args.input/f'evaluation_{name}_n{n}_{truth.lower()}.csv.gz')
        first=(batch-1)*meta['batch']+1
        for alpha in ALPHAS:
            ref=raw[key]
            ref=ref[(ref.scheme==scheme)&(ref.alpha==alpha)&ref.replicate.between(first,first+reps-1)].sort_values('replicate')
            assert len(ref)==reps
            specs=dict(E_archived=float(ref.eta_archived.iloc[0]))
            for objective in ('growth','power'):
                chosen=selected[(selected.scenario==name)&(selected.n==n)&(selected.scheme==scheme)&(selected.alpha==alpha)&(selected.objective==objective)]
                assert len(chosen)==1
                chosen_eta=float(chosen.eta.iloc[0])
                assert np.allclose(ref['eta_'+objective],chosen_eta,atol=1e-12,rtol=0),(source,alpha,objective,'evaluation differs from pilot selection')
                specs['E_'+objective]=chosen_eta
            if name=='S1':specs['E_log07']=math.log(.7)
            if name=='S2' and n==100:specs['E_mixed_eta']=-.241836734693878
            for method,eta in specs.items():
                stat=eta_stat(obj,eta)
                methods=[(method,stat[alpha][0])]
                if method in ('E_growth','E_power'):methods.append((method+'_annual',stat[alpha][1]))
                for label,(decision,stop) in methods:
                    assert np.array_equal(ref[label+'_reject'],decision),(source,label,alpha,'reject')
                    assert np.allclose(ref[label+'_stop'],stop,atol=1e-12,rtol=0),(source,label,alpha,'stop')
                    err=float(np.max(abs(ref[label+'_terminal'].to_numpy()-stat['terminal'])))
                    terminal_error=max(terminal_error,err);checked+=reps
            with np.load(CAL/f'calibration_{name}_n{n}_{scheme}.npz') as z:
                fractions=z['information_fraction'];maxima=np.sort(z['max_score'])
            rank=math.ceil((len(maxima)+1)*(1-alpha));critical=float(maxima[rank-1])
            cc=cal_csv[(cal_csv.scenario==name)&(cal_csv.n==n)&(cal_csv.scheme==scheme)&(cal_csv.alpha==alpha)].sort_values('time')
            gs_input_error=max(gs_input_error,float(np.max(abs(cc.information_fraction-fractions))),abs(float(cc.critical.iloc[0])-critical))
            base=obj['base'];hit=(-base['Z']*np.sqrt(fractions)>critical)&(base['V']>1e-12)
            yes=hit.any(1);stop=np.where(yes,1+hit.argmax(1),sc.horizon)
            assert np.array_equal(ref.GS_reject,yes) and np.array_equal(ref.GS_stop,stop),(source,alpha,'GS')
            fixed=(base['Z'][:,-1]<=norm.ppf(alpha))&(base['V'][:,-1]>1e-12)
            assert np.array_equal(ref.Fixed_reject,fixed) and (ref.Fixed_stop==sc.horizon).all()
            checked+=2*reps
for (name,n,scheme),batches in pilots.items():
    batches.sort(key=lambda v:v[0]);terminal=np.concatenate([v[1] for v in batches]);maximum=np.concatenate([v[2] for v in batches])
    growth=terminal.mean(0);gi=selected_index(growth)
    for alpha in ALPHAS:
        power=(maximum>=math.log(1/alpha)).mean(0);pi=selected_index(growth,power)
        cc=curves[(curves.scenario==name)&(curves.n==n)&(curves.scheme==scheme)&(curves.alpha==alpha)].sort_values('eta')
        assert len(cc)==len(GRID)
        pilot_error=max(pilot_error,float(np.max(abs(cc.mean_terminal_loge-growth))),float(np.max(abs(cc.crossing_probability-power))))
        for objective,index in [('growth',gi),('power',pi)]:
            r=selected[(selected.scenario==name)&(selected.n==n)&(selected.scheme==scheme)&(selected.alpha==alpha)&(selected.objective==objective)]
            assert len(r)==1 and abs(float(r.eta.iloc[0])-GRID[index])<1e-12,(name,n,scheme,alpha,objective)
sample_sizes=meta['sample_sizes'] if isinstance(meta['sample_sizes'],list) else [meta['sample_sizes']]
scenario_names=meta['scenarios'] if isinstance(meta['scenarios'],list) else [meta['scenarios']]
assert checked>0 and len(pilots)==2*len(sample_sizes)*len(scenario_names)
assert len(selected)==4*len(pilots)
assert terminal_error<2e-7 and pilot_error<2e-7 and gs_input_error<1e-12
report=dict(status='passed',scope='Independent Python checks on exactly the exported native-R pilot and held-out subject records; no same-seed cross-language RNG assumption.',
    method_replicate_outcomes=checked,pilot_design_cells=len(pilots),selected_rows=len(selected),
    complete_exported_seed_batches=len(ledger),unique_native_phase_batch_seeds=True,
    maximum_terminal_loge_error=terminal_error,maximum_pilot_curve_error=pilot_error,maximum_frozen_gs_scalar_error=gs_input_error,
    all_rejection_and_stop_decisions_identical=True,all_growth_power_selections_identical=True,
    held_out_coefficients_match_independent_pilot_selections=True,
    R_runtime=meta['R'],native_driver_sha256=meta['source_sha256'],checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
