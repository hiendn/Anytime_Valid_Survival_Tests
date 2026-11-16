#!/usr/bin/env python3
"""Revision-62 independently piloted growth/power comparison.

The unchanged guarded_engine61.py supplies the S1/S2 generator and table maps.
This script adds separate terminal-log-growth and fixed-horizon crossing-power
selection, thresholds 20/40, saved paired outcomes, and diagnostic fixed tilts.
Neither pilot maxima nor held-out results are called an oracle optimum.
"""
from __future__ import annotations
import argparse
from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import sys
import time
import numpy as np
import pandas as pd
import scipy
from scipy.special import gammaln, logsumexp
from scipy.stats import norm
import guarded_engine61 as old

HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parents[1]
CAL = WORKSPACE/'round61/work/gs_calibration61/final_verified_results'
ALPHAS = (.05, .025)
GRID = np.linspace(-1.25, -.015, 50)
CORE_METHODS = ('E_growth','E_power','E_growth_annual','E_power_annual','GS','Fixed')

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def prepared(data, sc, scheme):
    out = old.process(data, sc, scheme, return_tables=True)
    n1,n0,d,y,t,w = out['tables']
    total = n1+n0
    if scheme == 'exact':
        p = n1/total
        index = np.stack([(t<=j).sum(1)-1 for j in range(1,sc.horizon+1)],axis=1)
        extra = dict(p=p,index=index)
    else:
        cache=[]
        for j in range(sc.horizon):
            a,b,m=n1[:,j],n0[:,j],d[:,j]
            use=(m>0)&(m<a+b)&(a>0)&(b>0)
            aa,bb,mm=(v[use,None] for v in (a,b,m))
            r=np.arange(int(mm.max())+1)[None,:] if len(mm) else np.empty((1,0))
            valid=(r<=aa)&(r<=mm)&(mm-r<=bb)
            lp=(gammaln(aa+1)-gammaln(r+1)-gammaln(aa-r+1)
                +gammaln(bb+1)-gammaln(mm-r+1)-gammaln(bb-mm+r+1)
                -gammaln(aa+bb+1)+gammaln(mm+1)+gammaln(aa+bb-mm+1))
            cache.append((use,r,np.where(valid,lp,-np.inf)))
        extra=dict(cache=cache)
    return dict(base=out,scheme=scheme,sc=sc,n1=n1,n0=n0,d=d,y=y,t=t,w=w,**extra)

def log_paths(obj, eta):
    n1,n0,d,y,t,w=(obj[k] for k in ('n1','n0','d','y','t','w'))
    if obj['scheme']=='exact':
        theta=eta*w
        inc=(theta*y-np.log1p(obj['p']*np.expm1(theta))*d)
        inc[(n1==0)|(n0==0)]=0.
        le=np.cumsum(inc,axis=1)
        ix=obj['index'];rows=np.arange(len(le))[:,None]
        annual=np.where(ix>=0,le[rows,np.maximum(ix,0)],0.)
    else:
        inc=np.zeros_like(w)
        for j,(use,r,lp) in enumerate(obj['cache']):
            theta=eta*w[use,j]
            if len(theta):inc[use,j]=theta*y[use,j]-logsumexp(lp+theta[:,None]*r,axis=1)
        le=annual=np.cumsum(inc,axis=1)
    return le,annual

def hit_stat(le,times,horizon,alpha):
    hit=le>=math.log(1/alpha)
    yes=hit.any(1)
    pos=hit.argmax(1)
    tt=np.broadcast_to(times,hit.shape)
    stop=np.where(yes,tt[np.arange(len(yes)),pos],float(horizon))
    return yes.astype(np.int8),stop

def eta_stat(obj,eta):
    le,annual=log_paths(obj,eta)
    result=dict(terminal=le[:,-1],maximum=np.maximum(0,le.max(1)),annual_maximum=np.maximum(0,annual.max(1)))
    for alpha in ALPHAS:
        result[alpha]=(hit_stat(le,obj['t'],obj['sc'].horizon,alpha),
                       hit_stat(annual,np.arange(1,obj['sc'].horizon+1),obj['sc'].horizon,alpha))
    return result

def selected_index(mean_growth,power=None):
    ix=np.arange(len(GRID))
    if power is not None:ix=ix[power==power.max()]
    ix=ix[mean_growth[ix]==mean_growth[ix].max()]
    return int(ix[np.argmin(abs(GRID[ix]))])

def tilt_range(sc,scheme,eta):
    times=np.array([0. if scheme=='exact' else 1.,float(sc.horizon)])
    th=eta*old.weights(sc,times)
    return dict(theta_lower=float(th.min()),theta_upper=float(th.max()),
                working_odds_lower=float(np.exp(th.min())),working_odds_upper=float(np.exp(th.max())))

def validate():
    # The original complete finite-support and tie-guard checks are reused
    # from its saved receipt. Check only changed calculations here.
    rng=np.random.default_rng(620062)
    cases=0;error=0.;threshold_error=0.
    for sc in old.SCENARIOS:
        for n in (6,25,100):
            data=old.simulate(sc,n,12,rng,True)
            for scheme in old.SCHEMES:
                obj=prepared(data,sc,scheme)
                for eta in (-1.25,-.35,-.015,0.):
                    le,an=log_paths(obj,eta)
                    ref=old.process(data,sc,scheme,eta)
                    error=max(error,float(np.max(abs(an-ref['annual_loge']))))
                    yes,st=hit_stat(le,obj['t'],sc.horizon,.05)
                    assert np.array_equal(yes,ref['E_all'][0])
                    threshold_error=max(threshold_error,float(np.max(abs(st-ref['E_all'][1]))))
                    cases+=1
    assert error<1e-11 and threshold_error<1e-12,(error,threshold_error)
    le=np.array([[0.,math.log(40)-1e-10,math.log(40)],[0.,math.log(20),math.log(20)-1.]])
    assert hit_stat(le,[1,2,3],4,.025)[0].tolist()==[1,0]
    assert hit_stat(le,[1,2,3],4,.025)[1].tolist()==[3.,4.]
    assert selected_index(np.arange(50),np.ones(50))==49
    return dict(new_path_checks=cases,maximum_annual_loge_error=error,maximum_stop_error=threshold_error,
                exact_threshold40_boundary_checked=True,power_tie_rule_checked=True,
                prior_unchanged_engine_receipt=str(CAL/'closure_checks.json'),
                all_passed=True)

def summarize(raw,selected):
    summary=[];pairs=[];cross=[]
    methods=CORE_METHODS+('E_archived','E_log07','E_mixed_eta')
    groupcols=['scenario','n','scheme','truth','alpha']
    for key,g in raw.groupby(groupcols,sort=False):
        base=dict(zip(groupcols,key));nn=len(g)
        for method in methods:
            if method+'_reject' not in g or g[method+'_reject'].isna().all():continue
            r=g[method+'_reject'].to_numpy();s=g[method+'_stop'].to_numpy()
            p=float(r.mean());lo,hi=old.wilson(int(r.sum()),nn)
            summary.append(dict(**base,procedure=method,replicates=nn,crossings=int(r.sum()),
                probability=p,mcse=math.sqrt(p*(1-p)/nn),wilson_lower=lo,wilson_upper=hi,
                mean_capped_stop=float(s.mean()),stop_mcse=float(s.std(ddof=1)/math.sqrt(nn)),
                median_stop_given_reject=float(np.median(s[r.astype(bool)])) if r.any() else np.nan,
                mean_terminal_loge=float(g[method+'_terminal'].mean()) if method+'_terminal' in g else np.nan))
        for a,b in [('E_power','E_growth'),('E_power','GS'),('E_growth','GS'),
                    ('E_power_annual','GS'),('E_growth_annual','GS'),
                    ('E_power','E_power_annual'),('E_growth','E_growth_annual'),
                    ('E_power','Fixed'),('E_growth','Fixed'),('GS','Fixed'),
                    ('E_archived','E_growth'),('E_mixed_eta','E_archived'),('E_log07','E_growth')]:
            if a+'_reject' not in g or g[a+'_reject'].isna().all():continue
            dr=g[a+'_reject'].to_numpy()-g[b+'_reject'].to_numpy()
            ds=g[a+'_stop'].to_numpy()-g[b+'_stop'].to_numpy()
            se=float(dr.std(ddof=1)/math.sqrt(nn));diff=float(dr.mean())
            pairs.append(dict(**base,contrast=f'{a} minus {b}',replicates=nn,difference=diff,
                paired_mcse=se,normal_lower=diff-1.96*se,normal_upper=diff+1.96*se,
                disagreements=int(np.count_nonzero(dr)),mean_stop_difference=float(ds.mean()),
                stop_difference_mcse=float(ds.std(ddof=1)/math.sqrt(nn))))
    keys=['scenario','n','truth','alpha','replicate']
    a=raw[raw.scheme=='exact'];b=raw[raw.scheme=='interval']
    merged=a.merge(b,on=keys,suffixes=('_exact','_interval'),validate='one_to_one')
    for key,g in merged.groupby(keys[:-1],sort=False):
        base=dict(zip(keys[:-1],key));nn=len(g)
        for method in methods:
            c=method+'_reject'
            if c+'_exact' not in g or g[c+'_exact'].isna().all():continue
            dr=g[c+'_exact'].to_numpy()-g[c+'_interval'].to_numpy()
            ds=g[method+'_stop_exact'].to_numpy()-g[method+'_stop_interval'].to_numpy()
            cross.append(dict(**base,contrast=f'{method}: exact minus interval',replicates=nn,
                difference=float(dr.mean()),paired_mcse=float(dr.std(ddof=1)/math.sqrt(nn)),
                mean_stop_difference=float(ds.mean()),stop_difference_mcse=float(ds.std(ddof=1)/math.sqrt(nn))))
    return pd.DataFrame(summary),pd.DataFrame(pairs),pd.DataFrame(cross)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path,default=HERE/'results')
    ap.add_argument('--pilot',type=int,default=5000)
    ap.add_argument('--evaluation',type=int,default=10000)
    ap.add_argument('--large-null',type=int,default=50000)
    ap.add_argument('--batch',type=int,default=250)
    ap.add_argument('--sample-sizes',type=int,nargs='+',default=[100,200,500,1000,2000])
    ap.add_argument('--validate-only',action='store_true')
    args=ap.parse_args();start=time.perf_counter();out=args.output;out.mkdir(parents=True,exist_ok=True)
    check=validate();print('Validation:',check,flush=True)
    if args.validate_only:return
    archive=pd.read_csv(CAL/'archived_eta.csv');selected=[];pilotcurves=[];calibration=[];seedlog=[];rawfiles=[]
    meta=dict(started_utc=datetime.now(timezone.utc).isoformat(),script_sha256=sha(__file__),
        engine_sha256=sha(HERE/'guarded_engine61.py'),python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
        pandas=pd.__version__,platform=platform.platform(),alphas=ALPHAS,grid=GRID.tolist(),
        pilot_reps=args.pilot,held_out_reps=args.evaluation,n2000_null_reps=args.large_null,batch=args.batch,
        scenarios=[asdict(s) for s in old.SCENARIOS],sample_sizes=args.sample_sizes,validation=check,
        pilot_objectives=['maximize mean terminal log evidence','maximize probability of ever crossing 1/alpha by horizon'],
        tie_rule='Maximum pilot crossing count, then maximum pilot mean terminal log evidence, then smallest absolute eta.',
        uncertainty='Evaluation Monte Carlo SEs and Wilson intervals conditional on realized tuning pilots, frozen information fractions and frozen simulated GS constants; repeated selection/calibration variability is excluded.',
        scope='Independent Python simulation, not a replay of the original R random streams. Archived code and results unchanged.',
        calibration_files={p.name:sha(p) for p in sorted(CAL.glob('calibration_*.npz'))})
    (out/'design_start.json').write_text(json.dumps(meta,indent=2)+'\n')
    for n in args.sample_sizes:
      for si,sc in enumerate(old.SCENARIOS):
        print(f'Cell {sc.name} n={n}',flush=True)
        entropy=[20261116,62,n,si,0];rng=np.random.default_rng(np.random.SeedSequence(entropy))
        seedlog.append(dict(scenario=sc.name,n=n,phase='alternative_pilot',entropy=entropy,reps=args.pilot))
        pterm={scheme:[] for scheme in old.SCHEMES};pmax={scheme:[] for scheme in old.SCHEMES}
        pu={scheme:[] for scheme in old.SCHEMES};pv={scheme:[] for scheme in old.SCHEMES}
        for first in range(0,args.pilot,args.batch):
            data=old.simulate(sc,n,min(args.batch,args.pilot-first),rng,True)
            for scheme in old.SCHEMES:
                obj=prepared(data,sc,scheme);term=[];maxima=[]
                pu[scheme].append(obj['base']['U']);pv[scheme].append(obj['base']['V'])
                for eta in GRID:
                    le,_=log_paths(obj,float(eta));term.append(le[:,-1]);maxima.append(np.maximum(0,le.max(1)))
                pterm[scheme].append(np.stack(term,axis=1));pmax[scheme].append(np.stack(maxima,axis=1))
        chosen={};fractions={};cutoffs={};archived={}
        for scheme in old.SCHEMES:
            terminal=np.concatenate(pterm[scheme]);maximum=np.concatenate(pmax[scheme]);growth=terminal.mean(0)
            np.savez_compressed(out/f'pilot_{sc.name}_n{n}_{scheme}.npz',eta=GRID,terminal_loge=terminal,maximum_loge=maximum,
                                annual_U=np.concatenate(pu[scheme]),annual_V=np.concatenate(pv[scheme]))
            gi=selected_index(growth);chosen[scheme]={}
            cal=np.load(CAL/f'calibration_{sc.name}_n{n}_{scheme}.npz')
            fractions[scheme]=cal['information_fraction'];scores=cal['max_score'];cutoffs[scheme]={}
            archived[scheme]=float(archive[(archive.scenario==sc.archive_name)&(archive.n==n)&(archive.scheme==scheme)].eta.iloc[0])
            for alpha in ALPHAS:
                power=(maximum>=math.log(1/alpha)).mean(0);pi=selected_index(growth,power)
                chosen[scheme][alpha]=(float(GRID[gi]),float(GRID[pi]))
                order=math.ceil((len(scores)+1)*(1-alpha));cutoffs[scheme][alpha]=float(np.sort(scores)[order-1])
                calibration.append(dict(scenario=sc.name,n=n,scheme=scheme,alpha=alpha,calibration_reps=len(scores),
                    order_statistic=order,critical=cutoffs[scheme][alpha],calibration_sha256=sha(CAL/f'calibration_{sc.name}_n{n}_{scheme}.npz')))
                for objective,ix in [('growth',gi),('power',pi)]:
                    selected.append(dict(scenario=sc.name,n=n,scheme=scheme,alpha=alpha,objective=objective,
                        eta=float(GRID[ix]),pilot_mean_terminal_loge=float(growth[ix]),pilot_crossing_probability=float(power[ix]),
                        pilot_reps=args.pilot,**tilt_range(sc,scheme,float(GRID[ix]))))
                for ix,eta in enumerate(GRID):
                    pilotcurves.append(dict(scenario=sc.name,n=n,scheme=scheme,alpha=alpha,eta=float(eta),
                        mean_terminal_loge=float(growth[ix]),crossing_probability=float(power[ix]),
                        selected_growth=ix==gi,selected_power=ix==pi))
        print(f'  pilot complete, {time.perf_counter()-start:.1f}s',flush=True)
        for phase,alternative,total in [(1,False,args.large_null if n==2000 else args.evaluation),(2,True,args.evaluation)]:
            truth='Alternative' if alternative else 'Null';entropy=[20261116,62,n,si,phase]
            rng=np.random.default_rng(np.random.SeedSequence(entropy));seedlog.append(dict(scenario=sc.name,n=n,phase=truth,entropy=entropy,reps=total))
            frames=[]
            for first in range(0,total,args.batch):
                size=min(args.batch,total-first);data=old.simulate(sc,n,size,rng,alternative)
                for scheme in old.SCHEMES:
                    obj=prepared(data,sc,scheme);base=obj['base'];etas=set(sum((list(chosen[scheme][a]) for a in ALPHAS),[]))
                    etas.add(archived[scheme])
                    if sc.name=='S1':etas.add(math.log(.7))
                    if sc.name=='S2' and n==100:etas.add(-.241836734693878)
                    stats={eta:eta_stat(obj,eta) for eta in etas}
                    for alpha in ALPHAS:
                        eg,ep=chosen[scheme][alpha]
                        vals={'E_growth':stats[eg][alpha][0],'E_growth_annual':stats[eg][alpha][1],
                              'E_power':stats[ep][alpha][0],'E_power_annual':stats[ep][alpha][1],
                              'E_archived':stats[archived[scheme]][alpha][0]}
                        terminal={'E_growth':stats[eg]['terminal'],'E_growth_annual':stats[eg]['terminal'],
                            'E_power':stats[ep]['terminal'],'E_power_annual':stats[ep]['terminal'],
                            'E_archived':stats[archived[scheme]]['terminal']}
                        if sc.name=='S1':vals['E_log07']=stats[math.log(.7)][alpha][0];terminal['E_log07']=stats[math.log(.7)]['terminal']
                        if sc.name=='S2' and n==100:
                            vals['E_mixed_eta']=stats[-.241836734693878][alpha][0];terminal['E_mixed_eta']=stats[-.241836734693878]['terminal']
                        hit=(-base['Z']*np.sqrt(fractions[scheme])>cutoffs[scheme][alpha])&(base['V']>1e-12)
                        yes=hit.any(1);st=np.where(yes,1+hit.argmax(1),sc.horizon).astype(float)
                        vals['GS']=(yes.astype(np.int8),st)
                        vals['Fixed']=(((base['Z'][:,-1]<=norm.ppf(alpha))&(base['V'][:,-1]>1e-12)).astype(np.int8),np.full(size,float(sc.horizon)))
                        frame=pd.DataFrame(dict(scenario=sc.name,n=n,scheme=scheme,truth=truth,alpha=alpha,
                            replicate=np.arange(first+1,first+size+1),eta_growth=eg,eta_power=ep,
                            eta_archived=archived[scheme],terminal_z=base['Z'][:,-1],events=base['events']))
                        for name,(yes,st) in vals.items():frame[name+'_reject']=yes;frame[name+'_stop']=st
                        for name,value in terminal.items():frame[name+'_terminal']=value
                        frames.append(frame)
            frame=pd.concat(frames,ignore_index=True)
            path=out/f'evaluation_{sc.name}_n{n}_{truth.lower()}.csv.gz'
            frame.to_csv(path,index=False,compression='gzip');rawfiles.append(path)
            print(f'  {truth} {total} complete, {time.perf_counter()-start:.1f}s',flush=True)
        pd.DataFrame(selected).to_csv(out/'selected_eta.csv',index=False)
        pd.DataFrame(pilotcurves).to_csv(out/'pilot_curves.csv',index=False)
        pd.DataFrame(calibration).to_csv(out/'calibration.csv',index=False)
    raw=pd.concat([pd.read_csv(p) for p in rawfiles],ignore_index=True)
    summ,pairs,cross=summarize(raw,pd.DataFrame(selected))
    summ.to_csv(out/'summary.csv',index=False);pairs.to_csv(out/'paired_differences.csv',index=False);cross.to_csv(out/'paired_exact_interval.csv',index=False)
    meta.update(finished_utc=datetime.now(timezone.utc).isoformat(),elapsed_seconds=time.perf_counter()-start,
        seed_ledger=seedlog,replicate_rows=len(raw),evaluation_files={p.name:sha(p) for p in rawfiles},
        result_hashes={f:sha(out/f) for f in ['summary.csv','paired_differences.csv','paired_exact_interval.csv','selected_eta.csv','pilot_curves.csv','calibration.csv']})
    (out/'design_and_validation.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(f'Complete: {len(raw)} raw rows; {meta["elapsed_seconds"]:.1f}s',flush=True)

if __name__=='__main__':main()
