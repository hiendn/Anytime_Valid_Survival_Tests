#!/usr/bin/env python3
"""New model-specific GS calibration experiment for manuscript revision 61.

Implements the archived S1/S2 generators and table definitions independently in
Python. This is not a replay of R random-number streams or of the original runs.
No archived files are modified. Run with Python 3, numpy, scipy and pandas.
"""
from __future__ import annotations
import argparse
from dataclasses import dataclass, asdict
from datetime import datetime, timezone
import gzip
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

ALPHA = 0.05
LOG20 = math.log(20)
Z_FIXED = float(norm.ppf(ALPHA))
OLD_C = float(norm.ppf(1 - ALPHA / 2))
SCHEMES = ('interval', 'exact')
METHODS = ('E_all', 'E_annual', 'GS_calibrated', 'OBF_1.96', 'Fixed')
SOURCE_COMMIT = '2aa38bfb0a500e6ee98f1c9b426803b5dec6725a'

@dataclass(frozen=True)
class Scenario:
    name: str
    archive_name: str
    horizon: int
    rate: float
    cure0: float
    cure1: float
    hr: float
    dropout: float

SCENARIOS = (
    Scenario('S1', 'Latency proportional hazards', 8, .21, .15, .15, .65, .14),
    Scenario('S2', 'Pure cure-rate difference', 10, .25, .15, .34, 1., .12),
)

def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def simulate(sc, n, count, rng, alternative):
    g = (rng.random((count, n)) < .5).astype(np.int64)
    c1 = sc.cure1 if alternative else sc.cure0
    cure = rng.random((count, n)) < np.where(g == 1, c1, sc.cure0)
    rates = sc.rate * np.where(g == 1, sc.hr if alternative else 1., 1.)
    event = rng.exponential(scale=1 / rates)
    event[cure] = np.inf
    censor = np.minimum(1 + rng.geometric(sc.dropout, size=(count, n)), sc.horizon)
    return g, event, censor

def weights(sc, times):
    if sc.name == 'S1':
        return np.ones_like(times, dtype=float)
    return 1 / np.maximum(sc.cure0 + (1 - sc.cure0) * np.exp(-sc.rate * times), .10)

def log_factor(n1, n0, d, y, theta):
    """Exact finite-support hypergeometric normalizer, no asymptotic expansion."""
    n1, n0, d, y, theta = np.broadcast_arrays(n1, n0, d, y, theta)
    shape = n1.shape
    n1, n0, d, y, theta = (x.ravel() for x in (n1, n0, d, y, theta))
    out = np.zeros(len(n1))
    use = (d > 0) & (d < n1 + n0) & (n1 > 0) & (n0 > 0) & (theta != 0)
    a, b, m, x, u = (z[use] for z in (n1, n0, d, y, theta))
    if len(a):
        r = np.arange(int(m.max()) + 1)[None, :]
        a, b, m = a[:, None], b[:, None], m[:, None]
        valid = (r <= a) & (r <= m) & (m - r <= b)
        lp = (gammaln(a + 1) - gammaln(r + 1) - gammaln(a - r + 1)
              + gammaln(b + 1) - gammaln(m - r + 1) - gammaln(b - m + r + 1)
              - gammaln(a + b + 1) + gammaln(m + 1) + gammaln(a + b - m + 1))
        lp = np.where(valid, lp, -np.inf)
        out[use] = u * x - logsumexp(lp + u[:, None] * r, axis=1)
    return out.reshape(shape)

def crossing(loge, times, horizon, valid=None):
    hit = loge >= LOG20
    if valid is not None:
        hit &= valid
    yes = hit.any(axis=1)
    pos = hit.argmax(axis=1)
    times = np.broadcast_to(times, hit.shape)
    stop = np.where(yes, times[np.arange(len(yes)), pos], float(horizon))
    return yes, stop

def process(data, sc, scheme, eta=None, return_tables=False):
    g, event, censor = data
    b, n = g.shape
    annual = np.arange(1, sc.horizon + 1, dtype=float)
    if scheme == 'exact':
        exit_time = np.minimum(event, censor)
        order = np.argsort(exit_time, axis=1, kind='stable')
        times = np.take_along_axis(exit_time, order, axis=1)
        gg = np.take_along_axis(g, order, axis=1)
        is_event = np.take_along_axis(event <= censor, order, axis=1)
        # This supplementary exact-event implementation is scoped to the
        # continuous S1/S2 generators. It supplies no tied-failure model and
        # must not resolve an event/event or event/censor tie by input order.
        tied_exit = times[:, 1:] == times[:, :-1]
        if np.any(tied_exit & (is_event[:, 1:] | is_event[:, :-1])):
            raise ValueError('Exact-event analysis requires distinct exit times whenever an event is involved; tied exact records need a separately justified grouped comparison.')
        n1 = np.cumsum(gg[:, ::-1], axis=1)[:, ::-1]
        total = np.broadcast_to(np.arange(n, 0, -1), g.shape)
        n0 = total - n1
        d = is_event.astype(np.int64)
        y = gg * d
        w = weights(sc, times)
        p = n1 / total
        u = np.cumsum(w * (y - d * p), axis=1)
        v = np.cumsum(w * w * d * p * (1 - p), axis=1)
        index = np.stack([(times <= t).sum(axis=1) - 1 for t in annual], axis=1)
        rows = np.arange(b)[:, None]
        uc = np.where(index >= 0, u[rows, np.maximum(index, 0)], 0.)
        vc = np.where(index >= 0, v[rows, np.maximum(index, 0)], 0.)
        if eta is not None:
            theta = eta * w
            inc = (theta * gg - np.log1p(p * np.expm1(theta))) * d
            inc[(n1 == 0) | (n0 == 0)] = 0.
            loge = np.cumsum(inc, axis=1)
            ec = np.where(index >= 0, loge[rows, np.maximum(index, 0)], 0.)
    else:
        n1 = np.zeros((b, sc.horizon), dtype=np.int64)
        n0, d, y = (np.zeros_like(n1) for _ in range(3))
        for j, t in enumerate(annual):
            eligible = (censor >= t) & (event > t - 1)
            occurred = eligible & (event <= t)
            n1[:, j] = (eligible * g).sum(axis=1)
            n0[:, j] = (eligible * (1 - g)).sum(axis=1)
            d[:, j] = occurred.sum(axis=1)
            y[:, j] = (occurred * g).sum(axis=1)
        total = n1 + n0
        p = np.divide(n1, total, out=np.zeros_like(n1, dtype=float), where=total > 0)
        finite_pop = np.divide(total - d, total - 1, out=np.zeros_like(p), where=total > 1)
        variance = d * p * (1 - p) * finite_pop
        w = np.broadcast_to(weights(sc, annual), n1.shape)
        uc = np.cumsum(w * (y - d * p), axis=1)
        vc = np.cumsum(w * w * variance, axis=1)
        times = np.broadcast_to(annual, n1.shape)
        is_event = d > 0
        if eta is not None:
            inc = np.column_stack([log_factor(n1[:, j], n0[:, j], d[:, j], y[:, j], eta * w[:, j])
                                   for j in range(sc.horizon)])
            loge = ec = np.cumsum(inc, axis=1)
    zc = np.divide(uc, np.sqrt(vc), out=np.zeros_like(uc), where=vc > 1e-12)
    result = dict(U=uc, V=vc, Z=zc, events=d.sum(axis=1),
                  rc=(event > censor).mean(axis=1))
    if eta is not None:
        result['E_all'] = crossing(loge, times, sc.horizon, is_event)
        result['E_annual'] = crossing(ec, annual, sc.horizon, vc > 1e-12)
        result['terminal_loge'] = ec[:, -1]
        result['annual_loge'] = ec
    if return_tables:
        result['tables'] = (n1, n0, d, y, times, w)
    return result

def naive_reference(data, sc, scheme, eta):
    """Slow independent subject-wise counting, and integer-combination factors."""
    g, t, c = (a[0] for a in data)
    times = sorted(t[t <= c]) if scheme == 'exact' else range(1, sc.horizon + 1)
    rows, u, v, le = [], 0., 0., 0.
    for time_ in times:
        if scheme == 'exact':
            eligible = (t >= time_) & (c >= time_)
            events = eligible & (t == time_)
        else:
            eligible = (t > time_ - 1) & (c >= time_)
            events = eligible & (t <= time_)
        a = int(sum(eligible & (g == 1)))
        b = int(sum(eligible & (g == 0)))
        d = int(sum(events))
        y = int(sum(events & (g == 1)))
        if a + b == 0:
            continue
        w = float(weights(sc, np.array(time_)))
        p = a / (a + b)
        u += w * (y - d * p)
        if a + b > 1:
            v += w*w*d*p*(1-p)*(a+b-d)/(a+b-1)
        den = sum(math.comb(a, x)*math.comb(b, d-x)*math.exp(eta*w*x)
                  for x in range(max(0, d-b), min(a, d)+1)) / math.comb(a+b, d)
        le += eta*w*y - math.log(den)
        rows.append((time_, a, b, d, y, u, v, le))
    annual = []
    for time_ in range(1, sc.horizon+1):
        past = [r for r in rows if r[0] <= time_]
        annual.append(past[-1][5:] if past else (0., 0., 0.))
    return np.array(annual), rows

def validate():
    rng = np.random.default_rng(996103)
    error = 0.
    normalization_error = 0.
    count = 0
    for a in range(0, 9):
        for b in range(0, 9):
            if a+b == 0:
                continue
            for d in range(a+b+1):
                support = range(max(0, d-b), min(a, d)+1)
                for theta in (-1.2, -.35, 0., .7):
                    x = np.array(list(support), dtype=int)
                    got = log_factor(a, b, d, x, theta)
                    prob = np.array([math.comb(a,int(k))*math.comb(b,d-int(k))/math.comb(a+b,d) for k in x])
                    den = sum(prob*np.exp(theta*x))
                    expected = theta*x-math.log(den)
                    error = max(error, float(np.max(abs(got-expected))))
                    normalization_error = max(normalization_error, abs(float(sum(prob*np.exp(got)))-1))
                    count += len(x)
    assert error < 5e-12, error
    assert normalization_error < 5e-12, normalization_error
    table_error = 0.
    fixture = (np.array([[0,1,0,1,0,1]]),
               np.array([[.4,.7,2.2,np.inf,np.inf,3.2]]),
               np.array([[4,4,3,2,4,4]]))
    checked = 0
    for sc in SCENARIOS:
        cases = [fixture] + [simulate(sc, 12, 1, rng, bool(i % 2)) for i in range(100)]
        for data in cases:
            for scheme in SCHEMES:
                got = process(data, sc, scheme, -.35)
                ref, _ = naive_reference(data, sc, scheme, -.35)
                arr = np.column_stack([got['U'][0],got['V'][0],got['annual_loge'][0]])
                table_error = max(table_error, float(np.max(abs(arr-ref))))
                assert np.allclose(arr,ref,rtol=0,atol=5e-12), (sc.name,scheme,arr,ref)
                checked += 1
    tie_cases = [
        (np.array([[0,1,0]]),np.array([[1.,1.,np.inf]]),np.array([[2,2,2]])),
        (np.array([[0,1,0]]),np.array([[1.,np.inf,np.inf]]),np.array([[2,1,2]])),
    ]
    for data in tie_cases:
        try:
            process(data,SCENARIOS[0],'exact',-.35)
        except ValueError as exc:
            assert 'distinct exit times' in str(exc)
        else:
            raise AssertionError('An exact event tie was silently accepted')
    # Censoring-only ties remain valid for the stated risk-set calculation.
    process((np.array([[0,1,0]]),np.array([[.5,np.inf,np.inf]]),np.array([[2,2,2]])),SCENARIOS[0],'exact',-.35)
    return dict(factor_comparisons=count, factor_max_abs_error=error,
                conditional_normalization_max_abs_error=normalization_error,
                independent_table_path_cases=checked, table_path_max_abs_error=table_error,
                rejected_exact_tie_fixtures=len(tie_cases),censoring_only_tie_fixture_passed=True,
                all_passed=True)

def evaluate(result, sc, fraction, critical):
    output = {m: result[m] for m in ('E_all','E_annual')}
    score = -result['Z'] * np.sqrt(fraction)
    times = np.arange(1, sc.horizon+1)
    for method, cutoff, strict in [('GS_calibrated',critical,True),('OBF_1.96',OLD_C,False)]:
        hit = ((score > cutoff) if strict else (score >= cutoff)) & (result['V'] > 1e-12)
        yes = hit.any(axis=1)
        stop = np.where(yes,times[hit.argmax(axis=1)],sc.horizon).astype(float)
        output[method] = (yes,stop)
    yes = (result['Z'][:,-1] <= Z_FIXED) & (result['V'][:,-1] > 1e-12)
    output['Fixed'] = (yes,np.full(len(yes),float(sc.horizon)))
    return output

def wilson(k,n):
    z = float(norm.ppf(.975)); p = k/n; den = 1+z*z/n
    centre = (p+z*z/(2*n))/den
    half = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return centre-half,centre+half

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, default=Path(__file__).resolve().parent/'results')
    ap.add_argument('--archive', type=Path, default=Path(__file__).resolve().parents[2]/'recovered_code')
    ap.add_argument('--validate-only', action='store_true')
    ap.add_argument('--info',type=int,default=1000)
    ap.add_argument('--calibration',type=int,default=20000)
    ap.add_argument('--evaluation',type=int,default=5000)
    ap.add_argument('--batch',type=int,default=250)
    ap.add_argument('--sample-sizes',type=int,nargs='+',default=[100,500])
    args = ap.parse_args()
    started = time.perf_counter()
    started_at = datetime.now(timezone.utc).isoformat()
    validation = validate()
    print('Independent validation:',json.dumps(validation),flush=True)
    if args.validate_only:
        return
    args.output.mkdir(parents=True, exist_ok=True)
    archive_path = args.archive/'simulations/results/expanded_primary.csv'
    archive = pd.read_csv(archive_path)
    eta_rows = archive[(archive.procedure=='Anytime e-process') & (archive.truth=='Null') & archive.n.isin(args.sample_sizes)]
    eta_rows[['scenario','scheme','n','eta']].to_csv(args.output/'archived_eta.csv',index=False)
    summaries, paired, calibrations, seed_ledger, raw_frames = [],[],[],[],[]
    information = {}
    for n in args.sample_sizes:
        for si,sc in enumerate(SCENARIOS):
            print(f'Running {sc.name}, n={n}',flush=True)
            eta = {scheme:float(eta_rows[(eta_rows.scenario==sc.archive_name)&(eta_rows.scheme==scheme)&(eta_rows.n==n)].eta.iloc[0]) for scheme in SCHEMES}
            fraction, critical = {},{}
            for phase,total,alternative in [('information',args.info,False),('calibration',args.calibration,False),('null_evaluation',args.evaluation,False),('alternative_evaluation',args.evaluation,True)]:
                phase_id = ['information','calibration','null_evaluation','alternative_evaluation'].index(phase)
                entropy = [20261116,61,n,si,phase_id]
                seed_ledger.append(dict(scenario=sc.name,n=n,phase=phase,seed_sequence_entropy=entropy,replicates=total,batch_size=args.batch))
                rng = np.random.default_rng(np.random.SeedSequence(entropy))
                accum = {scheme:[] for scheme in SCHEMES}
                for first in range(0,total,args.batch):
                    b = min(args.batch,total-first)
                    data = simulate(sc,n,b,rng,alternative)
                    for scheme in SCHEMES:
                        result = process(data,sc,scheme,eta[scheme] if phase_id>=2 else None)
                        if phase_id==0:
                            accum[scheme].append(result['V'])
                        elif phase_id==1:
                            m = np.max(np.where(result['V']>1e-12,-result['Z']*np.sqrt(fraction[scheme]),-np.inf),axis=1)
                            accum[scheme].append(m)
                        else:
                            values = evaluate(result,sc,fraction[scheme],critical[scheme])
                            frame = pd.DataFrame(dict(scenario=sc.name,n=n,scheme=scheme,truth='Alternative' if alternative else 'Null',replicate=np.arange(first,first+b)+1,events=result['events'],right_censored_fraction=result['rc'],terminal_loge=result['terminal_loge']))
                            for method,(yes,stop) in values.items():
                                frame[method+'_reject'] = yes.astype(int)
                                frame[method+'_stop'] = stop
                            accum[scheme].append(frame)
                for scheme in SCHEMES:
                    if phase_id==0:
                        vv = np.concatenate(accum[scheme])
                        means = vv.mean(axis=0)
                        fraction[scheme] = np.maximum.accumulate(np.clip(means/means[-1],0,1))
                        information[f'{sc.name}_n{n}_{scheme}'] = dict(mean_information=means.tolist(),information_fractions=fraction[scheme].tolist())
                    elif phase_id==1:
                        scores = np.concatenate(accum[scheme])
                        order = math.ceil((total+1)*(1-ALPHA))
                        if order > total:
                            raise ValueError('Insufficient calibration replicates')
                        cutoff = float(np.sort(scores)[order-1])
                        critical[scheme] = cutoff
                        np.savez_compressed(args.output/f'calibration_{sc.name}_n{n}_{scheme}.npz',max_score=scores,information_fraction=fraction[scheme])
                        calibrations.append(dict(scenario=sc.name,n=n,scheme=scheme,eta=eta[scheme],calibration_replicates=total,order_statistic=order,critical_constant=cutoff,calibration_crossings=int(sum(scores>cutoff)),calibration_rejection_probability=float(np.mean(scores>cutoff))))
                    else:
                        frame = pd.concat(accum[scheme],ignore_index=True)
                        raw_frames.append(frame)
                        base = dict(scenario=sc.name,n=n,scheme=scheme,truth='Alternative' if alternative else 'Null',replicates=total,eta=eta[scheme],critical_constant=critical[scheme])
                        for method in METHODS:
                            reject = frame[method+'_reject'].to_numpy()
                            stop = frame[method+'_stop'].to_numpy()
                            p = float(reject.mean());lo,hi=wilson(int(reject.sum()),total)
                            summaries.append(dict(**base,procedure=method,crossings=int(reject.sum()),rejection_probability=p,mcse=math.sqrt(p*(1-p)/total),wilson_lower=lo,wilson_upper=hi,mean_capped_stop=float(stop.mean()),mean_capped_stop_mcse=float(stop.std(ddof=1)/math.sqrt(total)),median_stop_given_reject=float(np.median(stop[reject.astype(bool)])) if reject.any() else np.nan,mean_total_events=float(frame.events.mean()),right_censored_fraction=float(frame.right_censored_fraction.mean()),mean_terminal_loge=float(frame.terminal_loge.mean())))
                        for left,right in [('E_all','GS_calibrated'),('E_annual','GS_calibrated'),('E_all','E_annual'),('E_all','Fixed'),('GS_calibrated','Fixed'),('GS_calibrated','OBF_1.96')]:
                            dr = frame[left+'_reject'].to_numpy()-frame[right+'_reject'].to_numpy()
                            ds = frame[left+'_stop'].to_numpy()-frame[right+'_stop'].to_numpy()
                            paired.append(dict(**base,contrast=left+' minus '+right,rejection_difference=float(dr.mean()),rejection_difference_mcse=float(dr.std(ddof=1)/math.sqrt(total)),mean_capped_stop_difference=float(ds.mean()),mean_capped_stop_difference_mcse=float(ds.std(ddof=1)/math.sqrt(total))))
                print(f'  {phase}: {total}; cumulative seconds={time.perf_counter()-started:.1f}',flush=True)
    summary = pd.DataFrame(summaries)
    summary.to_csv(args.output/'summary.csv',index=False)
    pd.DataFrame(paired).to_csv(args.output/'paired_differences.csv',index=False)
    pd.DataFrame(calibrations).to_csv(args.output/'calibration.csv',index=False)
    pd.concat(raw_frames,ignore_index=True).to_csv(args.output/'evaluation_replicates.csv.gz',index=False,compression='gzip')
    mappings = {'E_all':'Anytime e-process','OBF_1.96':"O'Brien--Fleming-type monitoring",'Fixed':'Single terminal score test'}
    archive_checks = []
    for _,r in summary[summary.procedure.isin(mappings)].iterrows():
        name = next(s.archive_name for s in SCENARIOS if s.name==r.scenario)
        old = archive[(archive.scenario==name)&(archive.n==r.n)&(archive.scheme==r.scheme)&(archive.truth==r.truth)&(archive.procedure==mappings[r.procedure])].iloc[0]
        se = math.sqrt(r.mcse**2+old.mc_se**2)
        archive_checks.append(dict(scenario=r.scenario,n=int(r.n),scheme=r.scheme,truth=r.truth,procedure=r.procedure,new_probability=r.rejection_probability,archived_probability=old.rejection_probability,difference=r.rejection_probability-old.rejection_probability,combined_mcse=se,standardized_difference=(r.rejection_probability-old.rejection_probability)/se if se else 0.,new_mean_total_events=r.mean_total_events,archived_mean_total_events=old.mean_total_events))
    pd.DataFrame(archive_checks).to_csv(args.output/'archive_comparison.csv',index=False)
    metadata = dict(started_at_utc=started_at,finished_at_utc=datetime.now(timezone.utc).isoformat(),elapsed_seconds=time.perf_counter()-started,source_commit=SOURCE_COMMIT,python=sys.version,numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,platform=platform.platform(),script_sha256=sha256(__file__),archived_primary_sha256=sha256(archive_path),archived_source_hashes={p:sha256(args.archive/p) for p in ['simulations/code/simulation_core.R','simulations/code/simulation_kernels.cpp','simulations/code/run_practical_battery.R']},scenarios=[asdict(s) for s in SCENARIOS],sample_sizes=args.sample_sizes,alpha=ALPHA,info_reps=args.info,calibration_reps=args.calibration,evaluation_reps_per_truth=args.evaluation,batch_size=args.batch,rng='numpy.random.PCG64 with independent SeedSequence entropy by phase/scenario/sample size',seed_ledger=seed_ledger,information=information,validation=validation,calibration_rule='Ascending order statistic ceil((B+1)*0.95) of max_k(-Z_k*sqrt(t_k)); reject strictly above. Model-specific Monte Carlo calibration, no claimed exact finite-sample conditional guarantee.',uncertainty='Evaluation MCSE conditional on realized information pilots, simulated critical constants and archived oracle-selected eta; calibration variability omitted.',scope='New independent Python implementation of published S1/S2 generator and comparison formulas; not an exact replication of original R random streams. Existing results remain unchanged.')
    (args.output/'design_and_validation.json').write_text(json.dumps(metadata,indent=2)+'\n')
    print('Complete. Elapsed seconds:',metadata['elapsed_seconds'],flush=True)
    print(summary[summary.truth=='Alternative'][['scenario','n','scheme','procedure','rejection_probability','mean_capped_stop']].to_string(index=False),flush=True)

if __name__ == '__main__':
    main()
