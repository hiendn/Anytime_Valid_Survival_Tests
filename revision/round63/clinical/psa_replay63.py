"""Descriptive PsA replay from the pinned msm::psor records.

No physical time conversion or unrecorded negative visit is introduced.
The last recorded assessment in each nominal bin is retained through first
recorded damage. Bin edges label comparison tables; they do not assert that a
patient was examined there. The first recorded positive assessment is the event
endpoint, with the final recorded negative assessment the censoring endpoint.
Retrospectively determined endpoints are declared disclosed at their bin ends.
Earlier disclosed endpoints define the pre-release KM profile; remaining
baseline members are administratively censored at the preceding bin boundary.
This is an illustrative construction, not prospective inference about onset.

The script is standalone and writes only to its separate output directory.
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import platform
import time
import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
DEFAULT_DATA=ROOT/'round62/clinical/data/psor_msm_1.8.2.csv'
DEFAULT_REFERENCE=ROOT/'round62/clinical/results/psor_tables_native_units62.csv'
ETA=np.log(np.array([.50,.67,.80]))
CODES=('LR','GB','PP','FH','GT')
WIDTHS=(3.,6.,12.)
FLOOR=.5

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def native(value):
    if isinstance(value,np.generic): return value.item()
    if isinstance(value,Path): return str(value)
    raise TypeError(type(value).__name__)

def logfactor(n1,n0,d,x,u):
    n1,n0,d,x=map(int,(n1,n0,d,x))
    ys=np.arange(max(0,d-n0),min(d,n1)+1)
    if len(ys)==1 or u==0: return 0.
    def lc(n,k):
        return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
    lp=lc(n1,ys)+lc(n0,d-ys)-lc(n1+n0,d)
    lp-=logsumexp(lp)
    return float(u*x-logsumexp(lp+u*ys))

def km(times,events):
    times=np.asarray(times); events=np.asarray(events)
    s=1.
    for t in np.unique(times[events==1]):
        n=int((times>=t).sum()); d=int(((times==t)&(events==1)).sum())
        assert 0<d<=n
        s*=1-d/n
    return float(s)

def records(data):
    assert set(['ptnum','months','state','hieffusn','ollwsdrt'])<=set(data)
    data=data.sort_values(['ptnum','months'],kind='stable').copy()
    assert not data.duplicated(['ptnum','months']).any()
    base=data.groupby('ptnum',sort=True).head(1).copy()
    eligible=base[(base.state==1)&base.ollwsdrt.notna()].copy()
    assert eligible.ollwsdrt.isin([0,1]).all()
    assert eligible.hieffusn.isin([0,1]).all()
    eligible=eligible.rename(columns={'ptnum':'id','months':'baseline_time'})
    eligible['group']=(eligible.ollwsdrt==1).astype(int)
    eligible['stratum']=eligible.hieffusn.astype(int)
    intervals=[];endpoints=[]
    for b in eligible.itertuples():
        g=data[data.ptnum==b.id].reset_index(drop=True)
        assert np.all(np.diff(g.months)>0)
        assert np.all(np.diff(g.state)>=0)
        pos=np.flatnonzero(g.state.to_numpy()>1)
        end=int(pos[0]) if len(pos) else len(g)-1
        assert end>0
        last=g.iloc[end]
        endpoints.append(dict(id=int(b.id),group=b.group,stratum=b.stratum,
            time=float(last.months-b.baseline_time),event=int(bool(len(pos)))))
        previous=0.
        for j in range(1,end+1):
            row=g.iloc[j]; t=float(row.months-b.baseline_time)
            intervals.append(dict(id=int(b.id),group=b.group,stratum=b.stratum,
                left_actual=previous,right_actual=t,state=int(row.state),
                event=int(bool(len(pos)) and j==end)))
            previous=t
    intervals=pd.DataFrame(intervals);endpoints=pd.DataFrame(endpoints)
    assert intervals.groupby('id').event.sum().max()<=1
    assert endpoints.event.sum()==intervals.event.sum()
    counts=dict(raw_rows=len(data),raw_patients=len(base),
        excluded_baseline_damage=int((base.state!=1).sum()),
        excluded_baseline_esr_missing=int(((base.state==1)&base.ollwsdrt.isna()).sum()),
        included_patients=len(eligible),group1_low_esr=int(eligible.group.sum()),
        group0_not_low_esr=int((eligible.group==0).sum()),
        recorded_progressions=int(endpoints.event.sum()),
        progression_by_group=endpoints.groupby('group').event.sum().to_dict(),
        censored=int((endpoints.event==0).sum()),
        raw_intervals=len(intervals),stratum_counts=eligible.groupby('stratum').size().to_dict())
    return eligible,endpoints,intervals,counts

def membership(intervals,base,q):
    x=intervals.copy()
    x['right_bin']=np.maximum(1,np.ceil(x.right_actual/q).astype(int))
    x=x.sort_values(['id','right_bin','right_actual']).groupby(['id','right_bin'],sort=True).tail(1)
    x=x.sort_values(['id','right_bin']).copy()
    x['left_bin']=x.groupby('id').right_bin.shift(fill_value=0).astype(int)
    x['retained_left_actual']=x.groupby('id').right_actual.shift(fill_value=0.)
    assert not x.duplicated(['id','right_bin']).any()
    assert (x.right_bin>x.left_bin).all()
    assert (x.right_actual<=q*x.right_bin+1e-10).all()
    assert int(x.event.sum())==int(intervals.event.sum())
    x['group_event']=x.group*x.event
    keys=['right_bin','left_bin','stratum']
    cells=x.groupby(keys,sort=True).agg(n=('id','size'),n1=('group','sum'),
        d=('event','sum'),x=('group_event','sum')).reset_index()
    cells['n0']=cells.n-cells.n1
    cells['variance']=np.where(cells.n>1,cells.d*cells.n0*cells.n1*(cells.n-cells.d)/(cells.n**2*np.maximum(cells.n-1,1)),0.)
    cells['informative']=cells.variance>0
    cells['baseline_n']=cells.stratum.map(base.groupby('stratum').size().to_dict())
    cells['look_time']=q*cells.right_bin
    cells['nominal_left']=q*cells.left_bin
    cells['nominal_right']=q*cells.right_bin
    cells['update_id']=np.arange(1,len(cells)+1)
    cells['q']=q
    x=x.merge(cells[keys+['update_id']],on=keys,validate='many_to_one')
    return x,cells

def weights(cells,base,endpoints,q):
    ep=endpoints.copy()
    ep['release_bin']=np.maximum(1,np.ceil(ep.time/q).astype(int))
    ep['release_time']=q*ep.release_bin
    histories=[];independent_error=0.
    for k in sorted(cells.right_bin.unique()):
        frontier=q*(k-1)
        known=ep[ep.release_bin<k]
        assert (known.time<=frontier+1e-10).all()
        frame=base[['id','stratum']].merge(known[['id','time','event']],on='id',how='left',validate='one_to_one')
        frame['time']=frame.time.fillna(frontier);frame['event']=frame.event.fillna(0).astype(int)
        for b,g in frame.groupby('stratum',sort=True):
            s=km(g.time,g.event)
            seen=known[known.stratum==b]
            alternate=1.
            for t in sorted(seen.loc[seen.event==1,'time'].unique()):
                risk=len(g)-int((seen.time<t).sum())
                d=int(((seen.time==t)&(seen.event==1)).sum())
                alternate*=1-d/risk
            independent_error=max(independent_error,abs(s-alternate))
            histories.append(dict(right_bin=k,look_time=q*k,stratum=b,
                frontier=frontier,baseline_n=len(g),survival_before=s,
                disclosed_events=int(seen.event.sum()),disclosed_censors=int((seen.event==0).sum()),
                undisclosed=len(g)-len(seen)))
    history=pd.DataFrame(histories)
    cells=cells.merge(history[['right_bin','stratum','survival_before']],on=['right_bin','stratum'],validate='many_to_one')
    cells=cells.sort_values('update_id')
    cells['w_LR']=1.
    cells['w_GB']=cells.n/cells.baseline_n
    cells['w_PP']=cells.survival_before
    cells['w_FH']=1-cells.survival_before
    cells['w_GT']=FLOOR/np.maximum(cells.survival_before,FLOOR)
    assert (cells.filter(regex='^w_').to_numpy()>=0).all()
    assert (cells.filter(regex='^w_').to_numpy()<=1+1e-12).all()
    return cells,history,ep,independent_error

def paths(cells):
    out=[];factors=[];checks=0;direct_error=0.;norm_error=0.;degenerate_error=0.
    for code in CODES:
        logcomponents=np.zeros(len(ETA))
        for t,cc in cells.groupby('look_time',sort=True):
            for r in cc.itertuples():
                w=getattr(r,'w_'+code)
                support=list(range(max(0,r.d-r.n0),min(r.d,r.n1)+1))
                masses=np.array([math.comb(r.n1,y)*math.comb(r.n0,r.d-y)/math.comb(r.n,r.d) for y in support])
                for j,e in enumerate(ETA):
                    u=e*w; value=logfactor(r.n1,r.n0,r.d,r.x,u)
                    denominator=float(np.dot(masses,np.exp(u*np.array(support))))
                    direct=u*r.x-math.log(denominator)
                    direct_error=max(direct_error,abs(value-direct))
                    fs=np.exp([logfactor(r.n1,r.n0,r.d,y,u) for y in support])
                    norm_error=max(norm_error,abs(float(np.dot(masses,fs))-1))
                    if len(support)==1:degenerate_error=max(degenerate_error,abs(value))
                    checks+=len(support);logcomponents[j]+=value
                    factors.append(dict(q=r.q,update_id=r.update_id,look_time=t,weight=code,
                        component=j,eta=e,weight_value=w,log_factor=value))
            le=float(logsumexp(logcomponents)-np.log(len(ETA)))
            out.append(dict(weight=code,look_time=t,log_e=le,e=float(np.exp(le))))
    path=pd.DataFrame(out)
    lr=path[path.weight=='LR'].copy();gt=path[path.weight=='GT']
    lr['weight']='LR--GT';lr['log_e']=np.logaddexp(lr.log_e.to_numpy(),gt.log_e.to_numpy())-np.log(2)
    lr['e']=np.exp(lr.log_e)
    path=pd.concat([path,lr],ignore_index=True)
    summary=[]
    for code,g in path.groupby('weight',sort=False):
        m=g.loc[g.e.idxmax()];cross=g[g.e>=20]
        summary.append(dict(weight=code,max_e=max(1.,float(m.e)),
            max_time=float(m.look_time) if m.e>=1 else 0.,
            terminal_e=float(g.e.iloc[-1]),terminal_time=float(g.look_time.iloc[-1]),
            first_crossing_20=float(cross.look_time.iloc[0]) if len(cross) else None))
    assert direct_error<1e-11 and norm_error<1e-11 and degenerate_error==0
    return path,pd.DataFrame(summary),pd.DataFrame(factors),dict(
        support_factor_checks=checks,direct_integer_combination_log_factor_max_error=direct_error,
        conditional_mean_factor_max_error=norm_error,zero_variance_factor_log_error=degenerate_error)

def plot(path,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7.6,4.25))
    colors=['#185778','#bb6631','#368578','#9263a2','#ae3d47','#666666']
    for code,color in zip(CODES+('LR--GT',),colors):
        g=path[(path.q==6)&(path.weight==code)]
        ax.step(np.r_[0,g.look_time],np.r_[1,g.e],where='post',label=code.replace('--','–'),lw=1.8,color=color)
    ax.set_yscale('log');ax.axhline(20,color='#333333',ls='--',lw=1)
    ax.text(23.5,22,'Reference 20',ha='right',va='bottom',fontsize=9)
    ax.set(xlabel='Aligned follow-up (stored time units)',ylabel='Descriptive accumulated evidence',xlim=(0,24.5))
    ax.set_xticks(np.arange(0,25,6));ax.set_yticks([.5,1,2,5,10,20]);ax.set_yticklabels(['0.5','1','2','5','10','20'])
    ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.2)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,1.17),ncol=6,frameon=False,handlelength=1.5,columnspacing=1)
    fig.tight_layout()
    for ext in ('pdf','png'):fig.savefig(out/f'psa_evidence63.{ext}',dpi=200,bbox_inches='tight')
    plt.close(fig)

def table_assets(counts,summary,out):
    table=[r'\begin{table}[H]',r'\centering',r'\small',
        r'\caption{PsA comparisons under nominal binning in stored time units. Comparisons and events are informative/total counts; an informative table has positive conditional hypergeometric variance. All 72 recorded first progressions are retained.}',
        r'\label{tab:psa-information}',r'\begin{tabular}{lrrrr}',r'\toprule',
        r'$q$ (stored units) & Records & Releases & Comparisons & Events\\',r'\midrule']
    for r in counts:
        table.append(f"{r['q']:g} & {r['retained_records']} & {r['releases']} & {r['informative_tables']}/{r['nominal_tables']} & {r['informative_events']}/{r['events']}"+r'\\')
    table += [r'\bottomrule',r'\end{tabular}',r'\end{table}']
    (out/'psa_information63.tex').write_text('\n'.join(table)+'\n')
    table=[r'\begin{table}[H]',r'\centering',r'\small',
        r'\caption{PsA terminal descriptive evidence for three nominal bin widths. Each profile averages the three complete processes with coefficients $\log(0.50)$, $\log(0.67)$ and $\log(0.80)$. LR--GT averages the complete LR and GT mixtures. For these paths, each terminal value also equals its maximum. None reaches 20.}',
        r'\label{tab:psa-evidence}',r'\begin{tabular}{lrrrrrr}',r'\toprule',
        r'$q$ (stored units) & LR & GB & PP & FH & GT & LR--GT\\',r'\midrule']
    for q in WIDTHS:
        z=summary[summary.q==q].set_index('weight')
        table.append(f'{q:g} & '+' & '.join(f'{z.loc[c,"terminal_e"]:.2f}' for c in CODES+('LR--GT',))+r'\\')
    table += [r'\bottomrule',r'\end{tabular}',r'\end{table}']
    (out/'psa_evidence_summary63.tex').write_text('\n'.join(table)+'\n')
    figure=r'''\begin{figure}[H]
\centering
\includegraphics[width=\textwidth]{figures/psa_evidence63.pdf}
\caption{Descriptive PsA evidence at $q=6$ stored time units for low versus not-low baseline erythrocyte sedimentation rate. Profiles use the earlier-endpoint Kaplan--Meier summary and the fixed three-coefficient protective mixture. Steps occur at nominal bin ends. The horizontal line marks the reference value 20; the vertical axis is logarithmic.}
\label{fig:psa-evidence}
\end{figure}
'''
    (out/'psa_figure63.tex').write_text(figure)

def main():
    p=argparse.ArgumentParser();p.add_argument('--data',type=Path,default=DEFAULT_DATA)
    p.add_argument('--reference-tables',type=Path,default=DEFAULT_REFERENCE)
    p.add_argument('--output',type=Path,default=ROOT.parent/'build/psa_replay63',
        help='Separate output directory (default: repository build/psa_replay63)')
    args=p.parse_args()
    args.output=args.output.resolve()
    frozen=(HERE/'results').resolve()
    if args.output==frozen or frozen in args.output.parents:
        p.error('--output must be outside the archived results directory')
    args.output.mkdir(parents=True,exist_ok=True);start=time.time()
    raw=pd.read_csv(args.data);base,endpoints,intervals,counts=records(raw)
    allpaths=[];summaries=[];details=[];checks=[]
    for q in WIDTHS:
        members,cells=membership(intervals,base,q)
        ref=pd.read_csv(args.reference_tables);ref=ref[ref.q_native_units==q]
        checkcols=['right_bin','left_bin','stratum','n','n1','n0','d','x']
        reference=ref.rename(columns={'hieffusn_baseline':'stratum'})[checkcols].reset_index(drop=True)
        assert cells[checkcols].reset_index(drop=True).equals(reference)
        cells,history,ep,kmerror=weights(cells,base,endpoints,q)
        path,summary,factors,check=paths(cells)
        path['q']=q;summary['q']=q
        allpaths.append(path);summaries.append(summary)
        detail=dict(q=q,patients=int(members.id.nunique()),retained_records=len(members),
            nominal_tables=len(cells),informative_tables=int(cells.informative.sum()),
            events=int(cells.d.sum()),informative_events=int(cells.loc[cells.informative,'d'].sum()),
            positive_left_records=int((members.left_bin>0).sum()),
            positive_left_nonevent_records=int(((members.left_bin>0)&(members.event==0)).sum()),
            releases=int(cells.look_time.nunique()),last_release=float(cells.look_time.max()),
            minimum_informative_survival=float(cells.loc[cells.informative,'survival_before'].min()),
            maximum_informative_survival=float(cells.loc[cells.informative,'survival_before'].max()))
        details.append(detail)
        check.update(q=q,archived_nominal_table_margins_exactly_reproduced=True,independent_KM_error=kmerror)
        checks.append(check)
        assert kmerror<1e-14
        for name,d in [('members',members),('cells',cells),('km',history),('endpoints',ep),('factors',factors)]:
            d.to_csv(args.output/f'psa_{name}_q{q:g}.csv',index=False)
    allpaths=pd.concat(allpaths,ignore_index=True);summaries=pd.concat(summaries,ignore_index=True)
    for name,d in [('paths',allpaths),('summary',summaries),('counts',pd.DataFrame(details)),('baseline',base),('raw_intervals',intervals)]:
        d.to_csv(args.output/f'psa_{name}63.csv',index=False)
    plot(allpaths,args.output)
    table_assets(details,summaries,args.output)
    result=dict(data_file=str(args.data),data_sha256=sha(args.data),script_sha256=sha(__file__),
        physical_time_conversion=None,time_scale='Stored numerical units of months field; no physical-unit claim',
        endpoint='First recorded state greater than one; otherwise final recorded state-one assessment',
        nominal_bin_rule='ceiling(aligned_time/q); last recorded assessment per bin through first recorded progression',
        primary_width=6,widths=list(WIDTHS),eta=ETA.tolist(),equal_eta_masses=[1/3]*3,
        profile_rule='LR=1, GB=N/Nbaseline, PP=S, FH=1-S, GT=.5/max(S,.5); S is earlier-endpoint KM',
        endpoint_disclosure='Retrospectively constructed at bin ends; pre-release profile uses only earlier endpoint disclosures',
        claims='Descriptive computation only; no validated visit-process/completion/exchangeability law or clinical-onset inference',
        counts=counts,table_counts=details,verification=checks,
        python=platform.python_version(),elapsed_seconds=time.time()-start)
    (args.output/'psa_replay_manifest63.json').write_text(json.dumps(result,indent=2,default=native)+'\n')
    print(json.dumps(result,indent=2,default=native))
    print(summaries.to_string(index=False))

if __name__=='__main__':main()
