#!/usr/bin/env python3
"""Compare archived R/C++ tables and paths with guarded Python on identical data."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import guarded_engine61 as eng
from run_tuning_comparison62 import prepared,log_paths,sha

import argparse
_parser = argparse.ArgumentParser(description=__doc__)
_parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "verification_new" / "path_comparison.json")
_parser.add_argument("--input", type=Path, default=Path(__file__).resolve().parent / "native_r_results")
_args = _parser.parse_args()
_args.output.parent.mkdir(parents=True, exist_ok=True)

HERE=Path(__file__).resolve().parent
OUT=_args.input
maxerr={k:0. for k in ['time','weight','increment','loge','U','V']}
tables=0;paths=0;records=[]
for sc in eng.SCENARIOS:
 for n,reps in [(12,8),(2000,6)]:
  tag=f'{sc.name}_n{n}'
  data=pd.read_csv(OUT/f'subjects_{tag}.csv')
  dat=tuple(data[c].to_numpy().reshape(reps,n) for c in ['group','event','censor'])
  dat=(dat[0].astype(int),dat[1],dat[2].astype(int))
  native=pd.read_csv(OUT/f'paths_{tag}.csv')
  for scheme in eng.SCHEMES:
   obj=prepared(dat,sc,scheme)
   # Expand score at all source columns; annual scores alone do not allow
   # checking the full event path for exact observation.
   a,b,d,y,t,w=(obj[k] for k in ['n1','n0','d','y','t','w'])
   p=np.divide(a,a+b,out=np.zeros_like(w),where=a+b>0)
   correction=np.divide(a+b-d,a+b-1,out=np.zeros_like(w),where=a+b>1)
   u=np.cumsum(w*(y-d*p),axis=1)
   v=np.cumsum(w*w*d*p*(1-p)*correction,axis=1)
   for eta in [-1.25,-.35,-.015]:
    le,_=log_paths(obj,eta);inc=np.diff(le,axis=1,prepend=0.)
    for r in range(reps):
     use=d[r]>0
     ref=native[(native.scheme==scheme)&(native.replicate==r+1)&np.isclose(native.eta,eta,rtol=0,atol=1e-15)]
     assert len(ref)==int(use.sum()),(tag,scheme,r,len(ref),use.sum())
     for k,arr in [('n1',a),('n0',b),('d',d),('y',y)]:
      assert np.array_equal(arr[r,use],ref[k].to_numpy()),(tag,scheme,r,k)
     for k,arr,rk in [('time',t,'time'),('weight',w,'w'),('increment',inc,'increment'),('loge',le,'loge'),('U',u,'U'),('V',v,'V')]:
      error=float(np.max(abs(arr[r,use]-ref[rk].to_numpy()))) if len(ref) else 0.
      maxerr[k]=max(maxerr[k],error)
     for alpha in [.05,.025]:
      py=le[r,use]>=np.log(1/alpha);rr=ref.loge.to_numpy()>=np.log(1/alpha)
      assert np.array_equal(py,rr),(tag,scheme,eta,r,alpha)
     tables+=len(ref);paths+=1
     records.append(dict(tag=tag,scheme=scheme,eta=eta,replicate=r+1,tables=len(ref)))
assert maxerr['loge']<2e-7,maxerr
assert max(maxerr[k] for k in ['time','weight','U','V'])<1e-9,maxerr
report=dict(status='passed',data_paths=paths,table_factor_comparisons=tables,
    maximum_absolute_error=maxerr,integer_margins_identical=True,threshold20_40_path_decisions_identical=True,
    loge_tolerance=2e-7,score_information_tolerance=1e-9,
    scope='Recovered R/C++ engine executed under the runtime recorded in the input runtime.txt; Python applied to exactly the exported native-R subject records. This is a deterministic cross-language path comparison, not a same-seed RNG comparison.',
    runtime_record=(OUT/'runtime.txt').read_text() if (OUT/'runtime.txt').exists() else 'Unavailable',
    script_sha256=sha(__file__),engine_sha256=sha(HERE/'guarded_engine61.py'),
    native_script_sha256=sha(HERE/'run_native_r_audit62.R'),
    fixture_files={p.name:sha(p) for p in sorted(OUT.glob('*_S*_n*.csv'))})
_args.output.write_text(json.dumps(report,indent=2)+'\n')
pd.DataFrame(records).to_csv(_args.output.with_name(_args.output.stem+'_inventory.csv'),index=False)
print(json.dumps({k:v for k,v in report.items() if k!='fixture_files'},indent=2))
