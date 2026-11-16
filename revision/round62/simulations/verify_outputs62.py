#!/usr/bin/env python3
"""Independent aggregation checks from saved replicate files (no rerun)."""
import json
from pathlib import Path
import math
import numpy as np
import pandas as pd
from run_tuning_comparison62 import sha,CAL,GRID

import argparse
_parser = argparse.ArgumentParser(description=__doc__)
_parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "verification_new" / "aggregation_verification.json")
_args = _parser.parse_args()
_args.output.parent.mkdir(parents=True, exist_ok=True)

H=Path(__file__).resolve().parent;R=H/'results'
meta=json.loads((R/'design_and_validation.json').read_text())
s=pd.read_csv(R/'summary.csv');p=pd.read_csv(R/'paired_differences.csv');q=pd.read_csv(R/'paired_exact_interval.csv')
e=pd.read_csv(R/'selected_eta.csv');curves=pd.read_csv(R/'pilot_curves.csv')
raw=pd.concat([pd.read_csv(f) for f in sorted(R.glob('evaluation_*.csv.gz'))],ignore_index=True)
keys=['scenario','n','scheme','truth','alpha','replicate']
assert not raw.duplicated(keys).any()
assert len(raw)==1120000==meta['replicate_rows']
for key,g in raw.groupby(keys[:-1]):
 expected=50000 if key[1]==2000 and key[3]=='Null' else 10000
 assert len(g)==expected
 assert np.array_equal(np.sort(g.replicate.to_numpy()),np.arange(1,expected+1))
 assert g.events.between(0,key[1]).all()
 if key[2]=='interval':
  for method in ['E_growth','E_power']:
   assert np.array_equal(g[method+'_reject'],g[method+'_annual_reject'])
   assert np.array_equal(g[method+'_stop'],g[method+'_annual_stop'])
expected_summary=7*2*5*2*2*2 + 5*2*2*2 + 2*2*2  # Core+archived, S1 log(.7), S2/n100 mixed eta.
assert len(s)==expected_summary and len(e)==80,(len(s),len(e))
maxprob=maxse=maxpair=maxstop=0.
groups={k:g for k,g in raw.groupby(keys[:-1])}
for r in s.itertuples():
 g=groups[(r.scenario,r.n,r.scheme,r.truth,r.alpha)];rej=g[r.procedure+'_reject'].to_numpy();st=g[r.procedure+'_stop'].to_numpy()
 pp=np.count_nonzero(rej)/len(rej);se=math.sqrt(pp*(1-pp)/len(rej))
 maxprob=max(maxprob,abs(pp-r.probability));maxse=max(maxse,abs(se-r.mcse));maxstop=max(maxstop,abs(float(st.mean())-r.mean_capped_stop))
 assert np.count_nonzero(rej)==r.crossings
for r in p.itertuples():
 g=groups[(r.scenario,r.n,r.scheme,r.truth,r.alpha)];a,b=r.contrast.split(' minus ')
 x=g[a+'_reject'].to_numpy(dtype=int);y=g[b+'_reject'].to_numpy(dtype=int)
 diff=np.count_nonzero((x==1)&(y==0))-np.count_nonzero((x==0)&(y==1));delta=diff/len(g)
 disagreement=np.count_nonzero(x!=y)
 se=math.sqrt(max(0.,(disagreement/len(g)-delta*delta)/(len(g)-1)))
 maxpair=max(maxpair,abs(se-r.paired_mcse));assert abs(delta-r.difference)<1e-12
 assert disagreement==r.disagreements
for r in q.itertuples():
 a=groups[(r.scenario,r.n,'exact',r.truth,r.alpha)].sort_values('replicate')
 b=groups[(r.scenario,r.n,'interval',r.truth,r.alpha)].sort_values('replicate')
 method=r.contrast.split(':')[0]
 assert np.array_equal(a.replicate,b.replicate)
 d=a[method+'_reject'].to_numpy(dtype=int)-b[method+'_reject'].to_numpy(dtype=int)
 delta=float(d.mean());se=math.sqrt(max(0.,((d*d).mean()-delta*delta)/(len(d)-1)))
 assert abs(delta-r.difference)<1e-12
 maxpair=max(maxpair,abs(se-r.paired_mcse))
for r in e.itertuples():
 g=curves[(curves.scenario==r.scenario)&(curves.n==r.n)&(curves.scheme==r.scheme)&(curves.alpha==r.alpha)]
 if r.objective=='growth':assert abs(r.pilot_mean_terminal_loge-g.mean_terminal_loge.max())<1e-12
 else:assert abs(r.pilot_crossing_probability-g.crossing_probability.max())<1e-12
 assert np.min(abs(GRID-r.eta))<1e-12
 # Both objectives used identical pilot paths; phases/scenarios have distinct RNG keys.
 pilot=np.load(R/f'pilot_{r.scenario}_n{r.n}_{r.scheme}.npz')
 j=int(np.argmin(abs(pilot['eta']-r.eta)))
 assert abs(pilot['terminal_loge'][:,j].mean()-r.pilot_mean_terminal_loge)<1e-10
 assert abs((pilot['maximum_loge'][:,j]>=math.log(1/r.alpha)).mean()-r.pilot_crossing_probability)<1e-12
assert len({tuple(v['entropy']) for v in meta['seed_ledger']})==30
for name,digest in meta['evaluation_files'].items():assert sha(R/name)==digest
for name,digest in meta['calibration_files'].items():assert sha(CAL/name)==digest
assert max(maxprob,maxse,maxpair,maxstop)<1e-12
out=dict(status='passed',underlying_evaluation_datasets=280000,pilot_datasets=50000,
         scheme_alpha_replicate_rows=len(raw),summary_rows=len(s),selection_rows=len(e),
         paired_within_scheme_rows=len(p),paired_cross_scheme_rows=len(q),
         maximum_probability_error=maxprob,maximum_mcse_error=maxse,
         maximum_paired_mcse_error=maxpair,maximum_mean_stop_error=maxstop,
         complete_replication_ids=True,unique_phase_seed_keys=True,
         grouped_all_annual_identity=True,pilot_selection_agrees_with_saved_pilot_paths=True,
         frozen_calibration_hashes_unchanged=True,
         limitation='This check independently reaggregates saved decisions; it does not rerun every latent path or quantify repeated-pilot selection uncertainty.')
_args.output.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
