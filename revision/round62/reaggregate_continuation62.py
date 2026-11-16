#!/usr/bin/env python3
"""Correct actual recruitment accounting from the already saved study paths.

No event generation, evidence factor or stopping decision is changed.
"""
from pathlib import Path
import hashlib,json,math
import numpy as np
import pandas as pd
from run_prospective62 import ALPHAS,COHORT_START,RELEASES,wilson
root=Path(__file__).resolve().parent; out=root/'prospective_results'
old=pd.read_csv(out/'continuation_replicates.csv.gz')
frames=[]
for n in (100,500):
 for alternative in (False,True):
  paths=np.load(out/f'continuation_paths_n{n}_{"alt" if alternative else "null"}.npz')['paths'];reps=len(paths)
  for alpha in ALPHAS:
   active=np.ones(reps,dtype=bool);crossed=np.zeros(reps,dtype=bool)
   wealth=np.zeros(reps);studies=np.zeros(reps,dtype=int);duration=np.zeros(reps);enrolled=np.zeros(reps,dtype=int)
   for s in range(3):
    studies+=active;le=wealth[:,None]+paths[:,s,:];hit=le>=math.log(1/alpha);hit_any=hit.any(1)&active
    local_stop=np.where(hit_any,RELEASES[hit.argmax(1)],10.)
    enrolled+=active*(n//5)*(COHORT_START[None,:]<=local_stop[:,None]).sum(1)
    duration=np.where(active,s*10+local_stop,duration);wealth=np.where(active,le[:,-1],wealth)
    crossed|=hit_any;active=active&~crossed&(wealth>=0)
   z=pd.DataFrame(dict(n=n,alternative=alternative,alpha=alpha,replicate=np.arange(reps),cross=crossed,studies=studies,enrolled=enrolled,duration=duration,initial_cross=(paths[:,0,:]>=math.log(1/alpha)).any(1)))
   ref=old[(old.n==n)&(old.alternative==alternative)&(old.alpha==alpha)].sort_values('replicate')
   for c in ['cross','studies','duration','initial_cross']:assert np.array_equal(z[c].to_numpy(),ref[c].to_numpy())
   frames.append(z)
dat=pd.concat(frames,ignore_index=True);dat.to_csv(out/'continuation_replicates.csv.gz',index=False)
rows=[]
for keys,z in dat.groupby(['n','alternative','alpha']):
 p=z.cross.mean();ci=wilson(z.cross.sum(),len(z));delta=z.cross.astype(float)-z.initial_cross.astype(float)
 rows.append(dict(zip(['n','alternative','alpha'],keys),replicates=len(z),initial_crossing=z.initial_cross.mean(),continuation_crossing=p,mcse=np.sqrt(p*(1-p)/len(z)),lower=ci[0],upper=ci[1],gain=delta.mean(),paired_mcse=delta.std(ddof=1)/np.sqrt(len(z)),mean_studies=z.studies.mean(),mean_enrolled=z.enrolled.mean(),mean_calendar_duration=z.duration.mean()))
pd.DataFrame(rows).to_csv(out/'continuation_summary.csv',index=False)
receipt=json.loads((out/'run_receipt.json').read_text());receipt['original_generation_source_sha256']=receipt.pop('source_sha256')
receipt['final_source_sha256']=hashlib.sha256((root/'run_prospective62.py').read_bytes()).hexdigest()
receipt['reaggregation']={'scope':'actual recruitment by first crossing, preserving all saved decisions, study counts and durations','rows_checked':len(dat),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(out/'run_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(pd.DataFrame(rows).to_string(index=False))
