"""Descriptive CAV replay with endpoint-based pre-release KM and bounded profiles.

No prospective availability claim is made: the final-negative indicator is
retrospectively assigned from the public longitudinal object. The fixed replay
declares its endpoint record disclosed in its rounded time bin. Weights read
only disclosed endpoint records, plus baseline stratum membership. A secondary
replay delays final-negative disclosure for decedents until the death record.

All profile choices are fixed constants in this file, without path optimisation.
"""
from pathlib import Path
import hashlib
import json
import platform
import time
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from clinical_audit62 import (ROOT, RESULTS, load_data, cav_records, cav_cells,
                             old_weights, table_log_factor, km_value, paths,
                             save_json)

ETA=np.array([-np.log(2),-np.log(1.5),np.log(1.5),np.log(2)])
PRIMARY_FLOOR=.5
FLOORS=(.5,.25)
WIDTHS=(.1,.25,.5)


def endpoint_records(cav, subjects, q, delay_death=False):
    endpoints=subjects[['id','weight_band','time','event','outcome']].copy()
    endpoints['disclosure_time']=endpoints.time
    if delay_death:
        deaths=cav[cav.state==4].set_index('PTNUM').years.to_dict()
        mask=endpoints.outcome=='death_before_CAV'
        endpoints.loc[mask,'disclosure_time']=endpoints.loc[mask,'id'].map(deaths)
    endpoints['release_bin']=np.rint(endpoints.disclosure_time/q).astype(int)
    endpoints['release_time']=q*(endpoints.release_bin+.5)
    assert (endpoints.release_time>=endpoints.disclosure_time-1e-10).all()
    assert not endpoints.id.duplicated().any()
    return endpoints


def released_km(baseline, disclosed, frontier):
    """Only the already disclosed records enter this interface.

    Every baseline member without a disclosed endpoint is administratively
    censored at the frontier. No subsequent endpoint values are inspected.
    """
    assert not disclosed.id.duplicated().any()
    assert set(disclosed.id)<=set(baseline.PTNUM)
    frame=baseline[['PTNUM','weight_band']].merge(
        disclosed[['id','time','event']],left_on='PTNUM',right_on='id',how='left',validate='one_to_one')
    frame['time']=frame.time.fillna(frontier)
    frame['event']=frame.event.fillna(0).astype(int)
    assert (frame.time<=frontier+1e-10).all()
    rows=[]
    for b,g in frame.groupby('weight_band',sort=True):
        vals=disclosed[disclosed.weight_band==b]
        rows.append(dict(weight_band=b,survival_before=km_value(g.time,g.event,frontier),
            baseline_n=len(g),disclosed_endpoints=len(vals),
            disclosed_events=int(vals.event.sum()),
            disclosed_censors=int((vals.event==0).sum()),
            admin_censored=int(len(g)-len(vals)),frontier=frontier))
    return pd.DataFrame(rows)


def add_km_weights(cells,baseline,endpoints,q,floor):
    history=[]
    for t,cc in cells.groupby('look_time',sort=True):
        bins=cc.right_bin.unique();assert len(bins)==1
        current_bin=int(bins[0]);frontier=q*(current_bin-.5)
        disclosed=endpoints[endpoints.release_bin<current_bin]
        assert (disclosed.release_time<t-1e-10).all()
        s=released_km(baseline,disclosed,frontier)
        s['look_time']=t;s['right_bin']=current_bin
        s['latest_disclosure_time']=float(disclosed.release_time.max()) if len(disclosed) else -1.
        history.append(s)
    history=pd.concat(history,ignore_index=True)
    out=cells.merge(history[['weight_band','look_time','survival_before']],
                    on=['weight_band','look_time'],validate='many_to_one').sort_values('update_id')
    out['w_LR']=1.
    out['w_GB']=out.n/out.baseline_n
    out['w_PP']=out.survival_before
    out['w_FH']=1-out.survival_before
    out['w_GT']=floor/np.maximum(out.survival_before,floor)
    assert (out.filter(regex='^w_').to_numpy()>=0).all()
    assert (out.filter(regex='^w_').to_numpy()<=1+1e-12).all()
    return out,history


def finite_checks(cells, baseline, endpoints, q, floor, history):
    from scipy.stats import hypergeom
    factor_error=0.; mass_error=0.; degenerate_error=0.; cases=0
    scale_error=0.
    for r in cells.itertuples():
        ys=np.arange(max(0,int(r.d-r.n0)),min(int(r.d),int(r.n1))+1)
        p=hypergeom.pmf(ys,int(r.n),int(r.n1),int(r.d))
        mass_error=max(mass_error,abs(float(p.sum())-1))
        for code in ('LR','GB','PP','FH','GT'):
            w=getattr(r,'w_'+code)
            for eta in ETA:
                u=eta*w
                factors=np.exp([table_log_factor(r.n1,r.n0,r.d,int(y),u) for y in ys])
                factor_error=max(factor_error,abs(float(np.dot(p,factors))-1))
                if len(ys)==1:
                    degenerate_error=max(degenerate_error,abs(float(factors[0])-1))
                alternate=table_log_factor(r.n1,r.n0,r.d,r.x,(eta/2)*(2*w))
                normal=table_log_factor(r.n1,r.n0,r.d,r.x,u)
                scale_error=max(scale_error,abs(alternate-normal));cases+=1
    assert factor_error<3e-12 and mass_error<3e-12
    assert degenerate_error==0 and scale_error==0
    future_error=0.;ties_error=0.;km_independent_error=0.
    for t,cc in cells.groupby('look_time',sort=True):
        b=int(cc.right_bin.iloc[0]);frontier=q*(b-.5)
        prefix=endpoints[endpoints.release_bin<b].copy()
        expected=released_km(baseline,prefix,frontier).sort_values('weight_band')
        # Completely change all unknown endpoints, keeping them unknown; weights
        # must not depend on their event status or future endpoint times.
        altered=endpoints.copy();mask=altered.release_bin>=b
        altered.loc[mask,'time']=frontier+1000+np.arange(mask.sum())
        altered.loc[mask,'event']=1-altered.loc[mask,'event']
        altered.loc[mask,'release_bin']=b+100000+np.arange(mask.sum())
        observed=released_km(baseline,altered[altered.release_bin<b],frontier).sort_values('weight_band')
        future_error=max(future_error,float(np.max(np.abs(expected.survival_before.to_numpy()-observed.survival_before.to_numpy()))))
        h=history[history.look_time==t].sort_values('weight_band')
        ties_error=max(ties_error,float(np.max(np.abs(h.survival_before.to_numpy()-expected.survival_before.to_numpy()))))
        # Independent risk-set formula, using only disclosed endpoints; each
        # unseen subject contributes to every earlier event-time risk set.
        for row in expected.itertuples():
            known=prefix[prefix.weight_band==row.weight_band]
            n0=int((baseline.weight_band==row.weight_band).sum());s=1.
            for u in sorted(known.loc[known.event==1,'time'].unique()):
                risk=n0-int((known.time<u).sum())
                d=int(((known.time==u)&(known.event==1)).sum())
                s*=1-d/risk
            km_independent_error=max(km_independent_error,abs(s-row.survival_before))
    assert future_error==0 and ties_error==0 and km_independent_error<1e-14
    # Membership integrity is checked before aggregation, independent of weights.
    return dict(factor_support_checks=cases,max_conditional_mean_error=factor_error,
                max_hypergeometric_mass_error=mass_error,zero_variance_factor_error=degenerate_error,
                compensating_weight_eta_scale_error=scale_error,
                unreleased_endpoint_perturbation_error=future_error,
                within_release_KM_error=ties_error,independent_risk_set_KM_error=km_independent_error,
                km_estimator_scope='First recorded detection with retrospectively assigned final-negative endpoints; declared fixed release replay, not verified prospective availability',
                normalization='LR=1, GB=N/Nbaseline, PP=S, FH=1-S, GT=a/max(S,a), deterministic a',
                floor=floor,q=q)


def plot_paths(allpaths):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    p=allpaths[(allpaths.q==.25)&(allpaths.floor==PRIMARY_FLOOR)&(~allpaths.delay_death)]
    codes=['LR','GB','PP','FH','GT','LR--GT']
    colors=['#185778','#bb6631','#368578','#9263a2','#ae3d47','#666666']
    fig,ax=plt.subplots(figsize=(7.6,4.65))
    for code,color in zip(codes,colors):
        z=p[p.weight==code]
        ax.step(np.r_[0,z.look_time],np.r_[1,z.e],where='post',label=code.replace('--','–'),lw=1.8,color=color)
    ax.set_yscale('log');ax.axhline(20,color='#333333',ls='--',lw=1)
    ax.text(18,23,'Reference 20',ha='right',va='bottom',fontsize=9)
    ax.set(xlabel='Aligned follow-up since transplantation (years)',ylabel='Descriptive accumulated evidence',xlim=(0,18.5))
    ax.set_xticks(np.arange(0,19,3));ax.set_yticks([.1,1,10,100,1000]);ax.set_yticklabels(['0.1','1','10','100','1000'])
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.2)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,1.17),ncol=6,frameon=False,handlelength=1.5,columnspacing=1)
    fig.tight_layout()
    for ext in ['pdf','png']:
        fig.savefig(ROOT/f'figures/cav_evidence62.{ext}',dpi=200,bbox_inches='tight')
    plt.close(fig)


def main():
    begin=time.time();cav,_=load_data();baseline,subjects,intervals=cav_records(cav)
    allsummary=[];allpaths=[];ranges=[];checks=[];metadata=[];kmcompare=[]
    for q in WIDTHS:
        orig,members,omitted=cav_cells(intervals,baseline,q)
        original,_=old_weights(orig)
        for delay in [False,True]:
            endpoints=endpoint_records(cav,subjects,q,delay_death=delay)
            suffix='death_delayed' if delay else 'endpoint_replay'
            endpoints.to_csv(RESULTS/f'cav_endpoint_releases_q{q:g}_{suffix}.csv',index=False)
            for floor in FLOORS:
                cells,history=add_km_weights(orig,baseline,endpoints,q,floor)
                out,summary,factors=paths(cells,ETA)
                check=finite_checks(cells,baseline,endpoints,q,floor,history);check['delay_death']=delay;checks.append(check)
                for d in [out,summary,factors]:
                    d['q']=q;d['floor']=floor;d['delay_death']=delay
                allsummary.append(summary);allpaths.append(out)
                for code in ['LR','GB','PP','FH','GT']:
                    for scope,mask in [('all',np.ones(len(cells),dtype=bool)),('informative',cells.informative)]:
                        w=cells.loc[mask,'w_'+code]
                        ranges.append(dict(q=q,floor=floor,delay_death=delay,weight=code,scope=scope,
                            min_weight=float(w.min()),max_weight=float(w.max()),
                            min_eta_weight=float(ETA.min()*w.max()),max_eta_weight=float(ETA.max()*w.max()),
                            min_odds_ratio=float(np.exp(ETA.min()*w.max())),max_odds_ratio=float(np.exp(ETA.max()*w.max())),
                            min_abs_nonzero_eta_weight=float(np.min(np.abs(ETA[:,None]*w.to_numpy()[None,:])[np.abs(ETA[:,None]*w.to_numpy()[None,:])>0])) if (w>0).any() else 0))
                if floor==PRIMARY_FLOOR:
                    cells.to_csv(RESULTS/f'cav_revised_cells_q{q:g}_{suffix}.csv',index=False)
                    history.to_csv(RESULTS/f'cav_km_history_q{q:g}_{suffix}.csv',index=False)
                    factors.to_csv(RESULTS/f'cav_revised_factors_q{q:g}_{suffix}.csv',index=False)
                    metadata.append(dict(q=q,delay_death=delay,informative_GT_at_bound=int((cells.informative&(cells.survival_before<=floor)).sum()),
                        informative_PP_zero=int((cells.informative&(cells.survival_before==0)).sum()),
                        min_informative_survival=float(cells.loc[cells.informative,'survival_before'].min()),
                        max_informative_survival=float(cells.loc[cells.informative,'survival_before'].max())))
                    cmp=cells[['update_id','weight_band','look_time','informative','survival_before']].merge(
                        original[['update_id','old_survival']],on='update_id',validate='one_to_one')
                    cmp['q']=q;cmp['delay_death']=delay;kmcompare.append(cmp)
                old_lr=pd.read_csv(RESULTS/f'cav_original_paths_q{q:g}.csv')
                old_lr=old_lr[old_lr.weight=='LR'].sort_values('look_time')
                new_lr=out[out.weight=='LR'].sort_values('look_time')
                assert np.max(np.abs(old_lr.log_e.to_numpy()-new_lr.log_e.to_numpy()))<1e-12
    summaries=pd.concat(allsummary,ignore_index=True);pathsall=pd.concat(allpaths,ignore_index=True)
    summaries.to_csv(RESULTS/'cav_revised_summaries62.csv',index=False)
    pathsall.to_csv(RESULTS/'cav_revised_paths62.csv',index=False)
    pd.DataFrame(ranges).to_csv(RESULTS/'cav_revised_tilt_ranges62.csv',index=False)
    pd.DataFrame(metadata).to_csv(RESULTS/'cav_revised_weight_diagnostics62.csv',index=False)
    pd.concat(kmcompare,ignore_index=True).to_csv(RESULTS/'cav_old_new_survival_comparison62.csv',index=False)
    save_json(checks,'cav_finite_checks62.json')
    plot_paths(pathsall)
    summary=dict(seconds=time.time()-begin,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
                 q_values=WIDTHS,gt_floor_values=FLOORS,primary_floor=PRIMARY_FLOOR,
                 primary_replay='endpoint_replay',alternate_replay='death_delayed',
                 alternative_eta=ETA.tolist(),all_effective_odds_within=[.5,2.],
                 manuscript_source_edited=False,
                 final_negative_availability='Retrospectively assigned; not established by the source data as prospectively known at its endpoint.',
                 end_of_followup_replay='Endpoint record disclosed at q*(round(disclosure_time/q)+1/2). In the secondary replay only, death-before-CAV status is delayed until recorded death.')
    save_json(summary,'cav_recompute_manifest62.json')
    print(summaries[(summaries.q==.25)&(summaries.floor==PRIMARY_FLOOR)].to_string(index=False))


if __name__=='__main__':
    main()
