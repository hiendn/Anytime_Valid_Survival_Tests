#!/usr/bin/env python3
"""Independent closure check of actual recruitment, from saved study paths."""
from pathlib import Path
import hashlib,json,math
import numpy as np
import pandas as pd

import argparse
_parser = argparse.ArgumentParser(description=__doc__)
_parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "verification_new" / "actual_entry_closure62.json")
_args = _parser.parse_args()
_args.output.parent.mkdir(parents=True, exist_ok=True)

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'prospective_results'
raw=pd.read_csv(OUT/'continuation_replicates.csv.gz')
summary=pd.read_csv(OUT/'continuation_summary.csv')
cohort_start=[0.,.5,1.,1.5,2.]
checked=0;max_error=0.;summaries=[]
for n in [100,500]:
 for alt in [False,True]:
  source=OUT/f'continuation_paths_n{n}_{"alt" if alt else "null"}.npz'
  z=np.load(source);paths=z['paths'];times=z['times']
  for alpha in [.05,.025]:
   expected=[]
   for i in range(len(paths)):
    wealth=0.;studies=0;cross=False;duration=0.;entered=0
    for study in range(3):
     studies+=1
     hit=[j for j,value in enumerate(paths[i,study]) if wealth+float(value)>=math.log(1/alpha)]
     local_time=float(times[hit[0]]) if hit else 10.
     entered+=(n//5)*sum(start<=local_time for start in cohort_start)
     duration=10.*study+local_time
     if hit:cross=True;break
     wealth+=float(paths[i,study,-1])
     if wealth<0:break
    expected.append((cross,studies,duration,entered))
   expected=np.array(expected)
   got=raw[(raw.n==n)&(raw.alternative==alt)&(raw.alpha==alpha)].sort_values('replicate')
   assert len(got)==len(expected)==10000
   assert np.array_equal(got.cross,expected[:,0].astype(bool))
   assert np.array_equal(got.studies,expected[:,1].astype(int))
   assert np.array_equal(got.duration,expected[:,2])
   assert np.array_equal(got.enrolled,expected[:,3].astype(int))
   # Separate closed-form check: every earlier study completed its 10 years.
   end_in_final=got.duration.to_numpy()-10*(got.studies.to_numpy()-1)
   entrant_identity=n*(got.studies.to_numpy()-1)+(n//5)*np.array([sum(start<=end for start in cohort_start) for end in end_in_final])
   assert np.array_equal(entrant_identity,got.enrolled)
   reported=summary[(summary.n==n)&(summary.alternative==alt)&(summary.alpha==alpha)].iloc[0]
   actual=float(expected[:,3].mean())
   max_error=max(max_error,abs(actual-reported.mean_enrolled))
   summaries.append(dict(n=n,alternative=alt,alpha=alpha,replicates=len(got),mean_actual_entered=actual,
                         previous_nominal_mean=float(n*got.studies.mean()),maximum_replicate_overcount=int(np.max(n*got.studies-expected[:,3]))))
   checked+=len(got)
assert max_error<1e-12
digest=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
report=dict(status='closed: actual-entry correction verified',replicate_alpha_rows_checked=checked,
            crossing_decisions_match_saved_paths=True,study_counts_match_saved_paths=True,
            calendar_durations_match_saved_paths=True,actual_entrants_match_saved_paths=True,
            independent_full_previous_studies_identity=True,maximum_summary_mean_error=max_error,
            simultaneous_time_convention='A recruitment cohort entering at the same calendar time as the first crossing is counted: entry time <= crossing time.',
            source_sha256=digest(ROOT/'run_prospective62.py'),reaggregation_sha256=digest(ROOT/'reaggregate_continuation62.py'),
            replicate_csv_sha256=digest(OUT/'continuation_replicates.csv.gz'),summary_csv_sha256=digest(OUT/'continuation_summary.csv'),
            checker_sha256=digest(__file__),summaries=summaries)
_args.output.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
