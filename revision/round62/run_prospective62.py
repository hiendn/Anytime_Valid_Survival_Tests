#!/usr/bin/env python3
"""Prospective staggered recruitment, intermittent visits, continuation and binning stress.

Design is frozen in prospective_design62.json. Uses an exact finite-support
hypergeometric kernel independently checked against integer combinations below.
All data are synthetic. No clinical records or archived outputs are modified.
"""
from pathlib import Path
import argparse, hashlib, json, math, sys, time
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'simulations'))
from guarded_engine61 import log_factor

SEED = 620261116
ETA = math.log(.7)
ALPHAS = (.05, .025)
COHORT_START = np.arange(5) / 2
RELEASES = np.unique([c+k for c in COHORT_START for k in range(1,9)])

def wilson(k,n):
    p=k/n; z=norm.ppf(.975); den=1+z*z/n
    mid=(p+z*z/(2*n))/den
    half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return mid-half,mid+half

def generate(n,b,rng,alternative):
    shape=(b,5,n//5)
    g=(rng.random(shape)<.5).astype(np.int64)
    t=rng.exponential(1/(.21*np.where(g==1,.65 if alternative else 1.,1.)))
    t[rng.random(shape)<.15]=np.inf
    attend=rng.random(shape+(8,))
    return g,t,attend

def prospective(data,miss,keep_tables=False):
    g,t,u=data; b=g.shape[0]
    last=np.zeros_like(g)
    positive=np.zeros_like(g,dtype=bool)
    le=np.zeros(b); paths=[]; total=np.zeros(b,dtype=int)
    informative=np.zeros(b,dtype=int); all_tables=np.zeros(b,dtype=int)
    info_tables=np.zeros(b,dtype=int); rows=[]
    for calendar in RELEASES:
        for c,start in enumerate(COHORT_START):
            k=calendar-start
            if k != int(k) or not 1<=k<=8: continue
            k=int(k); observed=(u[:,c,:,k-1]>=miss)&~positive[:,c,:]
            for ell in range(k):
                risk=observed&(last[:,c,:]==ell)
                ev=risk&(t[:,c,:]<=k)
                n1=(risk*g[:,c,:]).sum(1); n0=risk.sum(1)-n1
                d=ev.sum(1); y=(ev*g[:,c,:]).sum(1)
                le+=log_factor(n1,n0,d,y,ETA)
                total+=d; all_tables+=(n0+n1>0)
                ok=(n0>0)&(n1>0)&(d>0)&(d<n0+n1)
                informative+=d*ok; info_tables+=ok
                if keep_tables:
                    for j in range(b):
                        if n0[j]+n1[j]: rows.append((j,float(calendar),c,ell,k,int(n1[j]),int(n0[j]),int(d[j]),int(y[j])))
            positive[:,c,:]|=observed&(t[:,c,:]<=k)
            last[:,c,:]=np.where(observed&~positive[:,c,:],k,last[:,c,:])
        paths.append(le.copy())
    return dict(path=np.column_stack(paths),events=total,informative_events=informative,
                comparisons=all_tables,informative_comparisons=info_tables,tables=rows)

def naive_prospective(data,miss):
    g,t,u=(a[0] for a in data); last=np.zeros(g.shape,dtype=int)
    removed=np.zeros(g.shape,dtype=bool); le=0.; path=[]; rows=[]
    for calendar in RELEASES:
        for c,start in enumerate(COHORT_START):
            k=calendar-start
            if k!=int(k) or not 1<=k<=8:continue
            k=int(k); cells={}
            for i in range(g.shape[1]):
                if not removed[c,i] and u[c,i,k-1]>=miss:
                    ell=int(last[c,i]); ev=int(t[c,i]<=k)
                    cells.setdefault(ell,[]).append((int(g[c,i]),ev))
                    if ev:removed[c,i]=True
                    else:last[c,i]=k
            for ell,z in sorted(cells.items()):
                a=sum(v[0] for v in z); b=len(z)-a
                d=sum(v[1] for v in z); y=sum(v[0]*v[1] for v in z)
                p=[math.comb(a,x)*math.comb(b,d-x)/math.comb(a+b,d) for x in range(max(0,d-b),min(a,d)+1)]
                den=sum(pp*math.exp(ETA*x) for pp,x in zip(p,range(max(0,d-b),min(a,d)+1)))
                le+=ETA*y-math.log(den)
                rows.append((0,float(calendar),c,ell,k,a,b,d,y))
        path.append(le)
    return np.array(path),rows

def bin_paths(n,b,rng,return_inputs=False):
    n0=round(n*120/185); g=np.r_[np.zeros(n0,dtype=int),np.ones(n-n0,dtype=int)]
    event=rng.exponential(1/.025,(b,n))
    uniforms=rng.random((b,n,4,2))
    etas=np.log([.5,.67,.8]); out={}
    for name in ('common','independent','differential'):
        if name=='common':right=np.broadcast_to(np.arange(1,5)*6,(b,n,4)).copy()
        elif name=='independent':right=np.arange(4)*6+.2+5.6*uniforms.max(3)
        else:right=np.arange(4)*6+.2+2.6*uniforms.max(3)+3*(1-g[None,:,None])
        active=np.ones((b,n),dtype=bool); comp=np.zeros((b,3)); path=[]
        for k in range(4):
            ev=active&(event<=right[:,:,k]); n1=(active*g).sum(1); n0_=active.sum(1)-n1
            d=ev.sum(1); y=(ev*g).sum(1)
            comp+=np.column_stack([log_factor(n1,n0_,d,y,e) for e in etas])
            path.append(logsumexp(comp,axis=1)-math.log(3))
            active&=~ev
        out[name]=np.column_stack(path)
    if return_inputs:out['inputs']=(g,event,uniforms)
    return out

def validate(outdir):
    rng=np.random.default_rng(SEED+999)
    err=0.; checks=0
    for alternative in (False,True):
        for n in (10,25):
            for trial in range(12):
                data=generate(n,1,rng,alternative)
                for miss in (0.,.2,.4):
                    got=prospective(data,miss,True); path,rows=naive_prospective(data,miss)
                    assert got['tables']==rows
                    err=max(err,float(np.max(np.abs(got['path'][0]-path))))
                    assert np.allclose(got['path'][0],path,atol=1e-11,rtol=0)
                    assert got['events'][0] <= n
                    checks+=1
    # A deterministic subject-level oracle independently reconstructs bin visits.
    berr=0.; bin_checks=0
    for n in (12,30):
        z=bin_paths(n,4,rng,True); g,event,uniforms=z['inputs']
        for name in ('common','independent','differential'):
            for j in range(4):
                records=[]
                for i in range(n):
                    visits=[]
                    for k in range(4):
                        for v in range(2):
                            off=(5+v if name=='common' else .2+5.6*uniforms[j,i,k,v] if name=='independent' else .2+2.6*uniforms[j,i,k,v]+3*(1-g[i]))
                            visits.append((k,6*k+off))
                    for k in range(4):
                        right=max(tt for kk,tt in visits if kk==k)
                        ev=int(event[j,i]<=right); records.append((k,int(g[i]),ev))
                        if ev:break
                comp=np.zeros(3); ref=[]
                for k in range(4):
                    cell=[r for r in records if r[0]==k];a=sum(r[1] for r in cell);b=len(cell)-a
                    d=sum(r[2] for r in cell);y=sum(r[1]*r[2] for r in cell)
                    for h,eta in enumerate(np.log([.5,.67,.8])):
                        if a+b:
                            den=sum(math.comb(a,x)*math.comb(b,d-x)*math.exp(eta*x) for x in range(max(0,d-b),min(a,d)+1))/math.comb(a+b,d)
                            comp[h]+=eta*y-math.log(den)
                    ref.append(logsumexp(comp)-math.log(3))
                berr=max(berr,float(np.max(np.abs(z[name][j]-ref))))
                assert np.allclose(z[name][j],ref,atol=1e-11,rtol=0);bin_checks+=1
    record=dict(prospective_subject_oracle_paths=checks,max_abs_path_error=err,
                binning_subject_oracle_paths=bin_checks,binning_max_abs_path_error=berr)
    (outdir/'validation.json').write_text(json.dumps(record,indent=2)+'\n')
    return record

def metrics(path,times,horizon):
    for alpha in ALPHAS:
        hit=path>=math.log(1/alpha);cross=hit.any(1)
        first=hit.argmax(1)
        yield alpha,cross,np.where(cross,np.asarray(times)[first],horizon)

def run(reps,outdir):
    outdir.mkdir(parents=True,exist_ok=True); validation=validate(outdir)
    print('validation',validation,flush=True); started=time.monotonic()
    frames=[]; continuation=[]
    for n in (100,500):
        for alternative in (False,True):
            rng=np.random.default_rng(np.random.SeedSequence([SEED,n,int(alternative),0]))
            secondary=[np.random.default_rng(np.random.SeedSequence([SEED,n,int(alternative),s])) for s in (1,2)]
            stored=[[],[],[]]
            for start in range(0,reps,200):
                count=min(200,reps-start); data=generate(n,count,rng,alternative)
                for miss in (0.,.2,.4):
                    p=prospective(data,miss)
                    if miss==.2:stored[0].append(p['path'])
                    for alpha,cross,stop in metrics(p['path'],RELEASES,10.):
                        frames.append(pd.DataFrame(dict(n=n,alternative=alternative,miss=miss,alpha=alpha,
                          replicate=np.arange(start,start+count),cross=cross,stop=stop,
                          terminal_log_e=p['path'][:,-1],max_log_e=np.maximum(0,p['path'].max(1)),
                          events=p['events'],informative_events=p['informative_events'],
                          comparisons=p['comparisons'],informative_comparisons=p['informative_comparisons'])))
                for s,rr in enumerate(secondary,1):stored[s].append(prospective(generate(n,count,rr,alternative),.2)['path'])
            paths=np.stack([np.concatenate(z) for z in stored],axis=1)
            np.savez_compressed(outdir/f'continuation_paths_n{n}_{"alt" if alternative else "null"}.npz',paths=paths,times=RELEASES)
            for alpha in ALPHAS:
                active=np.ones(reps,dtype=bool);crossed=np.zeros(reps,dtype=bool)
                wealth=np.zeros(reps);studies=np.zeros(reps,dtype=int);duration=np.zeros(reps)
                enrolled=np.zeros(reps,dtype=int)
                for s in range(3):
                    studies+=active
                    le=wealth[:,None]+paths[:,s,:]
                    hit=le>=math.log(1/alpha); hit_any=hit.any(1)&active
                    local_stop=np.where(hit_any,RELEASES[hit.argmax(1)],10.)
                    enrolled+=active*(n//5)*(COHORT_START[None,:]<=local_stop[:,None]).sum(1)
                    duration=np.where(active,s*10+local_stop,duration)
                    wealth=np.where(active,le[:,-1],wealth)
                    crossed|=hit_any
                    active=active&~crossed&(wealth>=0)
                continuation.append(pd.DataFrame(dict(n=n,alternative=alternative,alpha=alpha,
                    replicate=np.arange(reps),cross=crossed,studies=studies,enrolled=enrolled,duration=duration,
                    initial_cross=(paths[:,0,:]>=math.log(1/alpha)).any(1))))
            print('prospective completed',n,alternative,'seconds',round(time.monotonic()-started),flush=True)
    dat=pd.concat(frames,ignore_index=True);dat.to_csv(outdir/'prospective_replicates.csv.gz',index=False)
    cont=pd.concat(continuation,ignore_index=True);cont.to_csv(outdir/'continuation_replicates.csv.gz',index=False)
    summaries=[]
    for keys,z in dat.groupby(['n','alternative','miss','alpha']):
        p=z.cross.mean();ci=wilson(z.cross.sum(),len(z))
        summaries.append(dict(zip(['n','alternative','miss','alpha'],keys),replicates=len(z),crossing=p,mcse=np.sqrt(p*(1-p)/len(z)),lower=ci[0],upper=ci[1],mean_stop=z.stop.mean(),mean_events=z.events.mean(),mean_informative_events=z.informative_events.mean(),mean_informative_tables=z.informative_comparisons.mean()))
    pd.DataFrame(summaries).to_csv(outdir/'prospective_summary.csv',index=False)
    summaries=[]
    for keys,z in cont.groupby(['n','alternative','alpha']):
        p=z.cross.mean();ci=wilson(z.cross.sum(),len(z));delta=z.cross.astype(float)-z.initial_cross.astype(float)
        summaries.append(dict(zip(['n','alternative','alpha'],keys),replicates=len(z),initial_crossing=z.initial_cross.mean(),continuation_crossing=p,mcse=np.sqrt(p*(1-p)/len(z)),lower=ci[0],upper=ci[1],gain=delta.mean(),paired_mcse=delta.std(ddof=1)/np.sqrt(len(z)),mean_studies=z.studies.mean(),mean_enrolled=z.enrolled.mean(),mean_calendar_duration=z.duration.mean()))
    pd.DataFrame(summaries).to_csv(outdir/'continuation_summary.csv',index=False)
    stress=[]
    for n in (185,500,1000,2000):
        rng=np.random.default_rng(np.random.SeedSequence([SEED,n,800]))
        for start in range(0,reps,200):
            count=min(200,reps-start)
            for name,path in bin_paths(n,count,rng).items():
                for alpha,cross,stop in metrics(path,6*np.arange(1,5),24.):
                    stress.append(pd.DataFrame(dict(n=n,mechanism=name,alpha=alpha,replicate=np.arange(start,start+count),cross=cross,terminal_log_e=path[:,-1],max_log_e=np.maximum(0,path.max(1)))))
        print('binning completed',n,'seconds',round(time.monotonic()-started),flush=True)
    dat=pd.concat(stress,ignore_index=True);dat.to_csv(outdir/'binning_replicates.csv.gz',index=False)
    summaries=[]
    for keys,z in dat.groupby(['n','mechanism','alpha']):
        p=z.cross.mean();ci=wilson(z.cross.sum(),len(z))
        summaries.append(dict(zip(['n','mechanism','alpha'],keys),replicates=len(z),crossing=p,mcse=np.sqrt(p*(1-p)/len(z)),lower=ci[0],upper=ci[1]))
    pd.DataFrame(summaries).to_csv(outdir/'binning_summary.csv',index=False)
    receipt=dict(seed=SEED,replications=reps,elapsed_seconds=time.monotonic()-started,
                 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                 design_sha256=hashlib.sha256((ROOT/'prospective_design62.json').read_bytes()).hexdigest(),
                 numpy=np.__version__,validation=validation)
    (outdir/'run_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print('completed',receipt,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--reps',type=int,default=10000);p.add_argument('--output',type=Path,default=ROOT/'prospective_results');a=p.parse_args()
    run(a.reps,a.output)
