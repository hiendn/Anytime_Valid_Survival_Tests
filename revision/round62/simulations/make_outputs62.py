#!/usr/bin/env python3
"""Create exact-data tables, plots and heuristic Brownian comparisons."""
from pathlib import Path
import math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import log_ndtr
from scipy.stats import norm

HERE=Path(__file__).resolve().parent
import argparse
_parser=argparse.ArgumentParser(description=__doc__)
_parser.add_argument('--input',type=Path,default=HERE/'results')
_parser.add_argument('--output',type=Path,default=HERE/'manuscript_outputs_new')
_args=_parser.parse_args()
R=_args.input;O=_args.output;O.mkdir(parents=True,exist_ok=True)
s=pd.read_csv(R/'summary.csv');e=pd.read_csv(R/'selected_eta.csv');p=pd.read_csv(R/'paired_differences.csv')
methods=['E_growth','E_power','GS','Fixed']
styles={'E_growth':('#2166ac','o','Growth-selected E'),'E_power':('#b2182b','s','Power-selected E'),
        'GS':('#1b7837','^','Calibrated GS'),'Fixed':('#6a3d9a','D','Terminal score')}
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.labelsize':9,'legend.fontsize':9,
                     'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
for alpha in [.05,.025]:
 for metric in ['Alternative','Null']:
  fig,axes=plt.subplots(2,2,figsize=(7.0,5.35),sharex=True,sharey=True)
  for i,sc in enumerate(['S1','S2']):
   for j,scheme in enumerate(['exact','interval']):
    ax=axes[i,j]
    for method in methods:
     if metric=='Null' and method not in ['E_growth','E_power','GS']:continue
     z=s[(s.scenario==sc)&(s.scheme==scheme)&(s.alpha==alpha)&(s.truth==metric)&(s.procedure==method)].sort_values('n')
     col,mark,label=styles[method]
     ax.errorbar(z.n,z.probability,yerr=z.mcse,color=col,marker=mark,label=label,lw=1.35,ms=4,capsize=2)
    ax.set_title(f'{sc}: {"exact failures" if scheme=="exact" else "annual intervals"}')
    ax.set_xscale('log');ax.set_xlim(80,2500);ax.set_xticks([100,200,500,1000,2000]);ax.set_xticklabels(['100','200','500','1000','2000'])
    ax.grid(axis='y',alpha=.2)
    ax.set_ylim((-.015,1.02) if metric=='Alternative' else (0,.065 if alpha==.05 else .035))
    if metric=='Null':ax.axhline(alpha,ls=':',color='.35',lw=.9)
    if j==0:ax.set_ylabel('Power' if metric=='Alternative' else 'Null crossing probability')
    if i==1:ax.set_xlabel('Total sample size')
  handles,labels=axes[0,0].get_legend_handles_labels()
  fig.legend(handles,labels,loc='lower center',ncol=2,bbox_to_anchor=(.5,-.005),frameon=False)
  fig.tight_layout(rect=(0,.105,1,1))
  name=f'{"power" if metric=="Alternative" else "null"}_comparison_alpha{str(alpha).replace(".","")}'
  fig.savefig(O/(name+'.pdf'),bbox_inches='tight');fig.savefig(O/(name+'.png'),dpi=180,bbox_inches='tight');plt.close(fig)

# Compact main table at n=100/500; complete grid remains in CSV and supplement.
for ns,suffix in [([100,500],'main'),([100,200,500,1000,2000],'full')]:
 lines=[r'\begin{tabular}{rllrrrrr}',r'\toprule',
        r'$n$ & Scenario & Observation & $E_{\rm growth}$ & $E_{\rm power}$ & GS & Fixed & $E_{\rm power}-E_{\rm growth}$ \\',r'\midrule']
 for alpha in [.05,.025]:
  lines.append(r'\multicolumn{8}{l}{One-sided $\alpha='+f'{alpha:g}'+r'$} \\')
  for n in ns:
   for sc in ['S1','S2']:
    for scheme in ['exact','interval']:
     z=s[(s.n==n)&(s.scenario==sc)&(s.scheme==scheme)&(s.alpha==alpha)&(s.truth=='Alternative')].set_index('procedure')
     diff=p[(p.n==n)&(p.scenario==sc)&(p.scheme==scheme)&(p.alpha==alpha)&(p.truth=='Alternative')&(p.contrast=='E_power minus E_growth')].iloc[0]
     vals=' & '.join(f'{z.loc[m,"probability"]:.3f}' for m in methods)
     lines.append(f'{n} & {sc} & {scheme.capitalize()} & '+vals+f' & {diff.difference:+.3f} ({diff.paired_mcse:.3f})'+r' \\')
  lines.append(r'\midrule')
 lines[-1]=r'\bottomrule';lines.append(r'\end{tabular}')
 (O/f'{suffix}_power_table62.tex').write_text('\n'.join(lines)+'\n')

# Conditional pilot first-passage approximation, exact observation only.
# Moment matching does not assert linear drift or constant information rate.
brown=[]
for sc in ['S1','S2']:
 for n in [100,200,500,1000,2000]:
  a=np.load(R/f'pilot_{sc}_n{n}_exact.npz');u=a['annual_U'];v=a['annual_V']
  I=float(v[:,-1].mean());drift=float(-u[:,-1].mean()/I)
  for alpha in [.05,.025]:
   for objective in ['growth','power']:
    eta=float(e[(e.scenario==sc)&(e.n==n)&(e.scheme=='exact')&(e.alpha==alpha)&(e.objective==objective)].eta.iloc[0])
    h=-eta;b=math.log(1/alpha);m=h*drift-h*h/2
    term1=norm.cdf((m*I-b)/(h*math.sqrt(I)))
    term2=math.exp(2*m*b/(h*h)+float(log_ndtr((-m*I-b)/(h*math.sqrt(I)))))
    pred=float(term1+term2)
    row=s[(s.scenario==sc)&(s.n==n)&(s.scheme=='exact')&(s.alpha==alpha)&(s.truth=='Alternative')&(s.procedure==f'E_{objective}')].iloc[0]
    brown.append(dict(scenario=sc,n=n,alpha=alpha,objective=objective,eta=eta,
      pilot_mean_U=float(u[:,-1].mean()),pilot_mean_V=I,moment_matched_drift=drift,
      continuous_brownian_prediction=pred,held_out_power=row.probability,held_out_mcse=row.mcse,
      prediction_minus_power=pred-row.probability))
pd.DataFrame(brown).to_csv(O/'brownian_moment_comparison62.csv',index=False)

# Pilot objective curve visualization at n100/200, explicitly pilot estimates.
curves=pd.read_csv(R/'pilot_curves.csv')
fig,axes=plt.subplots(2,2,figsize=(7,5.3),sharex=True,sharey=True)
for i,sc in enumerate(['S1','S2']):
 for j,n in enumerate([100,200]):
  ax=axes[i,j]
  for scheme,ls in [('exact','-'),('interval','--')]:
   z=curves[(curves.scenario==sc)&(curves.n==n)&(curves.scheme==scheme)&(curves.alpha==.05)].sort_values('eta')
   ax.plot(-z.eta,z.crossing_probability,ls=ls,color='#333333',lw=1.2,label=scheme.capitalize())
   for col,name in [('#2166ac','growth'),('#b2182b','power')]:
    r=z[z['selected_'+name]].iloc[0]
    ax.scatter(-r.eta,r.crossing_probability,c=col,marker='o' if name=='growth' else 's',s=27,zorder=4,label=name.capitalize()+' selection' if scheme=='exact' else None)
  ax.set_title(f'{sc}, n={n}');ax.grid(axis='y',alpha=.2)
  if i==1:ax.set_xlabel(r'Tilt magnitude $|\eta|$')
  if j==0:ax.set_ylabel('Pilot crossing probability')
handles,labels=axes[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',ncol=2,frameon=False)
fig.tight_layout(rect=(0,.12,1,1));fig.savefig(O/'pilot_power_vs_eta62.pdf',bbox_inches='tight');fig.savefig(O/'pilot_power_vs_eta62.png',dpi=180,bbox_inches='tight');plt.close(fig)
print('Generated',len(list(O.iterdir())),'output files.')
