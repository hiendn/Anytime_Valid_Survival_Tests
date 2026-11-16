"""Deterministic audit of msm 1.8.2 records and the prior clinical construction.

This script reproduces table membership; it does not assert that retrospective
table construction satisfies a prospective conditional allocation model.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / 'results'
RESULTS.mkdir(exist_ok=True)


def save_json(obj, name):
    def cast(x):
        if isinstance(x, np.generic):
            return x.item()
        raise TypeError(type(x))
    (RESULTS / name).write_text(json.dumps(obj, indent=2, default=cast) + '\n')


def qsummary(x):
    a = np.asarray(x, dtype=float)
    return dict(n=len(a), min=float(a.min()), q25=float(np.quantile(a, .25)),
                median=float(np.median(a)), q75=float(np.quantile(a, .75)),
                max=float(a.max()), mean=float(a.mean()))


def load_data():
    cav = pd.read_csv(ROOT / 'data/cav_msm_1.8.2.csv').sort_values(['PTNUM', 'years'], kind='stable')
    psor = pd.read_csv(ROOT / 'data/psor_msm_1.8.2.csv').sort_values(['ptnum', 'months'], kind='stable')
    return cav, psor


def band(row):
    sex = 'female' if row.sex == 1 else 'male'
    age = '<45' if row.age < 45 else '45--54' if row.age < 55 else '55+'
    donor = '<30' if row.dage < 30 else '30+'
    return ' | '.join((sex, age, donor))


def cav_records(cav):
    baseline = cav.groupby('PTNUM', sort=True).head(1).copy()
    eligible = baseline.loc[baseline.pdiag.isin(['IDC', 'IHD'])].copy()
    assert (eligible.state == 1).all() and (eligible.years == 0).all()
    assert eligible[['age', 'dage', 'sex', 'pdiag']].notna().all().all()
    eligible['weight_band'] = [band(r) for r in eligible.itertuples()]
    eligible['group'] = (eligible.pdiag == 'IHD').astype(int)
    intervals, subjects = [], []
    for b in eligible.itertuples():
        r = cav[cav.PTNUM == b.PTNUM].reset_index(drop=True)
        last_time = 0.0
        outcome = 'censored'
        completed = 0
        for k in range(1, len(r)):
            current = r.iloc[k]
            if current.state == 4:
                outcome = 'death_before_CAV'
                break
            assert current.state in (1, 2, 3)
            event = int(current.state in (2, 3))
            intervals.append(dict(id=b.PTNUM, group=b.group, left=float(r.iloc[k-1].years),
                                  right=float(current.years), event=event, weight_band=b.weight_band))
            completed += 1
            last_time = float(current.years)
            if event:
                outcome = 'CAV'
                break
        subjects.append(dict(id=b.PTNUM, group=b.group, weight_band=b.weight_band,
                             outcome=outcome, time=last_time, event=int(outcome == 'CAV'),
                             completed_intervals=completed))
    intervals, subjects = pd.DataFrame(intervals), pd.DataFrame(subjects)
    assert (intervals.right > intervals.left).all()
    assert not intervals.loc[intervals.event == 1, 'id'].duplicated().any()
    return eligible, subjects, intervals


def variance(cells):
    n = cells.n0 + cells.n1
    return np.where(n > 1, cells.d * cells.n0 * cells.n1 * (n-cells.d) /
                    (n*n*np.maximum(n-1, 1)), 0.)


def cav_cells(intervals, eligible, q, unstratified=False):
    x = intervals.copy()
    # np.rint implements IEEE nearest-even rounding; all checks also use integer bins.
    x['left_bin'] = np.rint(x.left/q).astype(int)
    x['right_bin'] = np.rint(x.right/q).astype(int)
    omitted = x[x.right_bin <= x.left_bin].copy()
    assert not omitted.event.any()
    x = x[x.right_bin > x.left_bin].copy()
    if unstratified:
        x['weight_band'] = 'all'
    assert not x.duplicated(['id', 'right_bin']).any()
    x['group_event'] = x.group*x.event
    keys = ['right_bin', 'left_bin', 'weight_band']
    cells = x.groupby(keys, sort=True).agg(n=('id', 'size'), n1=('group','sum'),
                d=('event','sum'), x=('group_event','sum'),
                actual_right_max=('right','max'), actual_left_min=('left','min'),
                actual_left_max=('left','max'), actual_right_min=('right','min')).reset_index()
    cells['n0'] = cells.n-cells.n1
    cells['rounded_left'] = q*cells.left_bin
    cells['rounded_right'] = q*cells.right_bin
    cells['look_time'] = q*(cells.right_bin+.5)
    assert (cells.look_time+1e-10 >= cells.actual_right_max).all()
    counts = eligible.groupby('weight_band').size().to_dict() if not unstratified else {'all':len(eligible)}
    cells['baseline_n'] = cells.weight_band.map(counts)
    cells['variance'] = variance(cells)
    cells['informative'] = cells.variance > 0
    cells['update_id'] = np.arange(1, len(cells)+1)
    cells['q'] = q
    x = x.merge(cells[keys+['update_id']], on=keys, validate='many_to_one')
    x['look_time'] = q*(x.right_bin+.5)
    return cells, x, omitted


def old_weights(cells, smin=.12):
    cells = cells.copy()
    grouped = cells.groupby(['weight_band','look_time'],sort=True).agg(n=('n','sum'),d=('d','sum')).reset_index()
    grouped['release_nonevent_fraction'] = 1-grouped.d/grouped.n
    grouped['survival_after'] = grouped.groupby('weight_band',sort=False).release_nonevent_fraction.cumprod()
    grouped['old_survival'] = grouped.groupby('weight_band').survival_after.shift(fill_value=1.)
    cells = cells.merge(grouped[['weight_band','look_time','old_survival']],
                        on=['weight_band','look_time'],validate='many_to_one').sort_values('update_id')
    cells['w_LR']=1.
    cells['w_GB']=cells.n/cells.baseline_n
    cells['w_PP']=cells.old_survival
    cells['w_FH']=1-cells.old_survival
    cells['w_GT']=1/np.maximum(cells.old_survival,smin)
    return cells, grouped


def table_log_factor(n1,n0,d,x,u):
    n1,n0,d,x=map(int,(n1,n0,d,x))
    ys = np.arange(max(0,d-n0), min(d,n1)+1)
    if len(ys) == 1 or u == 0:
        return 0.
    def lc(n,k):
        return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
    lp=lc(n1,ys)+lc(n0,d-ys)-lc(n1+n0,d)
    # Normalising lp removes floating-point mass errors only.
    lp-=logsumexp(lp)
    return float(u*x-logsumexp(lp+u*ys))


def paths(cells, eta, codes=('LR','GB','PP','FH','GT')):
    rows, factors=[] , []
    for code in codes:
        components=np.zeros(len(eta))
        for t, cc in cells.groupby('look_time',sort=True):
            for r in cc.itertuples():
                w=getattr(r,'w_'+code)
                increments=np.array([table_log_factor(r.n1,r.n0,r.d,r.x,e*w) for e in eta])
                components+=increments
                for k,(e, inc) in enumerate(zip(eta,increments)):
                    factors.append(dict(q=float(r.q),weight=code,update_id=r.update_id,look_time=t,
                                        component=k,eta=float(e),weight_value=w,
                                        eta_weight=float(e*w),odds_ratio=float(np.exp(e*w)),
                                        log_factor=float(inc),factor=float(np.exp(inc))))
            le=float(logsumexp(components)-np.log(len(eta)))
            rows.append(dict(weight=code,look_time=t,log_e=le,e=float(np.exp(le))))
    out=pd.DataFrame(rows)
    if {'LR','GT'}<=set(codes):
        a=out[out.weight=='LR'].copy();b=out[out.weight=='GT']
        a['weight']='LR--GT'
        a['log_e']=np.logaddexp(a.log_e.to_numpy(),b.log_e.to_numpy())-np.log(2)
        a['e']=np.exp(a.log_e)
        out=pd.concat([out,a],ignore_index=True)
    summaries=[]
    for w,g in out.groupby('weight',sort=False):
        p=g.loc[g.e.idxmax()];cross=g.loc[g.e>=20,'look_time']
        summaries.append(dict(weight=w,max_e=max(1.,p.e),max_time=float(p.look_time) if p.e>=1 else 0.,
                        terminal_e=float(g.e.iloc[-1]),terminal_time=float(g.look_time.iloc[-1]),
                        first_crossing_20=float(cross.iloc[0]) if len(cross) else None))
    return out,pd.DataFrame(summaries),pd.DataFrame(factors)


def km_value(times,events,t=np.inf):
    times=np.asarray(times,dtype=float);events=np.asarray(events,dtype=int)
    s=1.
    for u in np.unique(times[(events==1)&(times<=t)]):
        n=int((times>=u).sum());d=int(((times==u)&(events==1)).sum())
        assert 0<d<=n
        s*=1-d/n
    return float(s)


def psor_audit(psor):
    baseline=psor.groupby('ptnum',sort=True).head(1).copy()
    eligible=baseline[(baseline.state==1)&baseline.ollwsdrt.notna()].copy()
    eids=set(eligible.ptnum)
    person_rows=[]; gaps=[];runlens=[];records=[]
    for pid,g in psor.groupby('ptnum',sort=True):
        g=g.reset_index(drop=True)
        assert np.all(np.diff(g.months)>0) and np.all(np.diff(g.state)>=0)
        runs=g.groupby((g.state!=g.state.shift()).cumsum(),sort=False).size().tolist()
        runlens.extend(runs)
        diff_state=np.diff(g.state)>0
        gaps.extend(np.diff(g.months)[diff_state])
        if pid in eids:
            positive=np.flatnonzero(g.state.to_numpy()>1)
            end=int(positive[0]) if len(positive) else len(g)-1
            out=g.iloc[1:end+1].copy()
            out['aligned_time']=out.months-float(g.months.iloc[0])
            out['left_actual']=np.r_[0.,out.aligned_time.to_numpy()[:-1]]
            out['event']=0
            if len(positive):
                out.iloc[-1,out.columns.get_loc('event')]=1
            out['group']=int(g.ollwsdrt.iloc[0]==1)
            out['baseline_effusion']=int(g.hieffusn.iloc[0]==1)
            records.append(out)
        person_rows.append(dict(id=int(pid),records=len(g),changed=bool(diff_state.any()),
                        max_run=max(runs),eligible=pid in eids,first_state=int(g.state.iloc[0]),
                        ever_progressed_from_baseline=bool(diff_state.any()),
                        state1_followups=int((g.state.iloc[1:]==1).sum())))
    people=pd.DataFrame(person_rows); raw=pd.concat(records,ignore_index=True)
    eg=people[people.eligible];censored=eg[~eg.ever_progressed_from_baseline]
    assert len(censored)==113
    result=dict(rows=len(psor),patients=len(baseline),duplicate_patient_time_rows=int(psor.duplicated(['ptnum','months']).sum()),
            max_consecutive_same_state_records=int(max(runlens)),
            same_state_run_lengths=pd.Series(runlens).value_counts().sort_index().to_dict(),
            unchanged_patients=int((~people.changed).sum()),
            unchanged_patient_record_counts=people.loc[~people.changed,'records'].value_counts().to_dict(),
            eligible_patients=len(eligible),excluded_initial_damage=int((baseline.state!=1).sum()),
            excluded_missing_esr=int(((baseline.state==1)&baseline.ollwsdrt.isna()).sum()),
            eligible_groups=eligible.ollwsdrt.value_counts().to_dict(),
            eligible_censored_patients=len(censored),censored_record_counts=censored.records.value_counts().to_dict(),
            eligible_progressors=len(eg)-len(censored),max_damage_free_followup_records=int(eg.state1_followups.max()),
            transition_bracket_gap=qsummary(gaps),fraction_transition_brackets_between_point25_and_point75=float(np.mean((np.array(gaps)>=.25)&(np.array(gaps)<=.75))),
            raw_preprogression_interval_records=len(raw),raw_events=int(raw.event.sum()),
            positive_left_endpoint_intervals=int((raw.left_actual>0).sum()),
            positive_left_endpoint_nonevent_intervals=int(((raw.left_actual>0)&(raw.event==0)).sum()),
            units_status='Official help calls months; no verified correction to years. Raw values alone do not establish units.',
            compression_status='At most two records per state is verified; historical first/last selection mechanism not documented in accessible official help.')
    tables=[]
    for q in [3.,6.,12.]:
        xx=psor[psor.ptnum.isin(eids)].merge(eligible[['ptnum','months','ollwsdrt','hieffusn']],on='ptnum',suffixes=('','_baseline'))
        xx['aligned_time']=xx.months-xx.months_baseline
        xx=xx[xx.aligned_time>0].copy()
        xx['right_bin']=np.maximum(1,np.ceil(xx.aligned_time/q).astype(int))
        xx=xx.sort_values(['ptnum','right_bin','aligned_time']).groupby(['ptnum','right_bin'],sort=True).tail(1)
        rr=[]
        for pid,gg in xx.groupby('ptnum',sort=True):
            gg=gg.sort_values('right_bin').copy();pos=np.flatnonzero(gg.state.to_numpy()>1)
            gg=gg.iloc[:int(pos[0])+1] if len(pos) else gg
            gg['event']=0
            if len(pos):gg.iloc[-1,gg.columns.get_loc('event')]=1
            gg['left_bin']=np.r_[0,gg.right_bin.to_numpy()[:-1]]
            rr.append(gg)
        xx=pd.concat(rr,ignore_index=True)
        xx['group']=(xx.ollwsdrt_baseline==1).astype(int)
        xx['x']=xx.event*xx.group
        cc=xx.groupby(['right_bin','left_bin','hieffusn_baseline'],sort=True).agg(n=('ptnum','size'),n1=('group','sum'),d=('event','sum'),x=('x','sum')).reset_index()
        cc['n0']=cc.n-cc.n1;cc['variance']=variance(cc)
        cc['q_native_units']=q
        cc['left']=q*cc.left_bin;cc['right']=q*cc.right_bin
        tables.append(cc)
        xx.to_csv(RESULTS/f'psor_membership_q{q:g}_native_units.csv',index=False)
    people.to_csv(RESULTS/'psor_patient_record_audit62.csv',index=False)
    raw.to_csv(RESULTS/'psor_preprogression_intervals62.csv',index=False)
    pd.concat(tables,ignore_index=True).to_csv(RESULTS/'psor_tables_native_units62.csv',index=False)
    save_json(result,'psor_raw_audit62.json')
    return result


def main():
    cav,psor=load_data();eligible,subjects,intervals=cav_records(cav)
    eligible.to_csv(RESULTS/'cav_eligible_baseline62.csv',index=False)
    subjects.to_csv(RESULTS/'cav_subject_endpoints62.csv',index=False)
    intervals.to_csv(RESULTS/'cav_raw_intervals62.csv',index=False)
    all_gaps=[];nonbaseline_gaps=[]
    for pid,g in cav.groupby('PTNUM',sort=True):
        ang=g[(g.state!=4)&(g.firstobs==0)]
        nonbaseline_gaps.extend(np.diff(ang.years))
        all_gaps.extend(np.diff(g[g.state!=4].years))
    audit=dict(rows=len(cav),patients=int(cav.PTNUM.nunique()),eligible=len(eligible),
            excluded_other_diagnosis=int(cav.PTNUM.nunique()-len(eligible)),
            duplicate_patient_time_rows=int(cav.duplicated(['PTNUM','years']).sum()),
            baseline_groups=eligible.pdiag.value_counts().to_dict(),
            outcome_by_group=subjects.groupby(['group','outcome']).size().unstack(fill_value=0).to_dict(),
            raw_interval_records=len(intervals),events=int(intervals.event.sum()),
            between_observed_angiograms_years=qsummary(nonbaseline_gaps),
            including_transplant_to_first_angiogram_years=qsummary(all_gaps),
            included_pre_detection_intervals_years=qsummary(intervals.right-intervals.left),
            no_post_baseline_nonfatal_assessment=int((subjects.completed_intervals==0).sum()))
    counts=[];summaries=[];diag=[];range_rows=[];unstratified_references=[]
    eta=np.array([-np.log(2),-np.log(1.5),np.log(1.5),np.log(2)])
    for q in [.1,.25,.5]:
        cells,members,omitted=cav_cells(intervals,eligible,q)
        cells,old=old_weights(cells)
        out,summary,factors=paths(cells,eta)
        summary['q']=q;summaries.append(summary)
        counts.append(dict(q=q,retained_intervals=len(members),omitted_zero_width_negative=len(omitted),
            comparisons=len(cells),looks=int(cells.look_time.nunique()),
            informative_comparisons=int(cells.informative.sum()),events=int(cells.d.sum()),
            informative_events=int(cells.loc[cells.informative,'d'].sum()),
            uninformative_events=int(cells.loc[~cells.informative,'d'].sum()),
            informative_GT_capped=int((cells.informative&(cells.old_survival<=.12)).sum()),
            informative_PP_zero=int((cells.informative&(cells.old_survival==0)).sum())))
        for b,gg in old.groupby('weight_band',sort=True):
            bsub=subjects[subjects.weight_band==b]
            low=gg[gg.survival_after<.12]
            if len(low):
                r=low.iloc[0]
                diag.append(dict(q=q,weight_band=b,n=len(bsub),first_after_below_floor_release=float(r.look_time),
                                 product_after=float(r.survival_after),
                                 offline_detection_KM=km_value(bsub.time,bsub.event,r.look_time)))
        for w in ['LR','GB','PP','FH','GT']:
            ww=cells.loc[cells.informative,'w_'+w]
            range_rows.append(dict(q=q,weight=w,min_weight=float(ww.min()),max_weight=float(ww.max()),
                                   min_odds=float(np.exp(eta.min()*ww.max())),max_odds=float(np.exp(eta.max()*ww.max()))))
        cells.to_csv(RESULTS/f'cav_original_cells_q{q:g}.csv',index=False)
        members.to_csv(RESULTS/f'cav_membership_q{q:g}.csv',index=False)
        out.to_csv(RESULTS/f'cav_original_paths_q{q:g}.csv',index=False)
        unstrat,_,_=cav_cells(intervals,eligible,q,unstratified=True)
        _,uu=old_weights(unstrat)
        for t in [2.,3.,5.,10.]:
            included=uu[uu.look_time<=t+q/2+1e-10]
            unstratified_references.append(dict(q=q,rounded_endpoint=t,release=t+q/2,
                old_product=float(included.survival_after.iloc[-1]),
                offline_detection_KM=km_value(subjects.time,subjects.event,t)))
        for t in [2.,3.]:
            prev=uu[uu.look_time<=t]
            diag.append(dict(q=q,weight_band='all',n=len(subjects),first_after_below_floor_release=t,
                             product_after=float(prev.survival_after.iloc[-1]) if len(prev) else 1.,
                             offline_detection_KM=km_value(subjects.time,subjects.event,t)))
    pd.DataFrame(counts).to_csv(RESULTS/'cav_information62.csv',index=False)
    pd.concat(summaries).to_csv(RESULTS/'cav_original_summaries62.csv',index=False)
    pd.DataFrame(diag).to_csv(RESULTS/'cav_old_survival_diagnostics62.csv',index=False)
    pd.DataFrame(range_rows).to_csv(RESULTS/'cav_original_tilt_ranges62.csv',index=False)
    pd.DataFrame(unstratified_references).to_csv(RESULTS/'cav_unstratified_survival_reference62.csv',index=False)
    save_json(audit,'cav_raw_audit62.json')
    ps=psor_audit(psor)
    print(json.dumps({'cav':audit,'cav_information':counts,'psor':ps},indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))


if __name__=='__main__':
    main()
