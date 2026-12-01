"""Extra read-only screens for GA_run01_stage3_gen018 (2026-11-26), beside check_GA_results.py:
1. slurm logs (last run per case): timesteps, run time, end time per hour, group-rate swaps between consecutive
   timestep rows (a value pair exchanged and differing by more than 1%; smaller ones are rounding flicker)
2. GA progress over all generations: 40-set means (stage2 sets) for every layout that has them, 100-set means for the
   stage3 layouts, fronts by non-dominated sorting on (mean NPV max, mean dFST area min)
Usage (Anaconda python, from this folder): python extra_screens_gen018.py > extra_screens_gen018.log"""
import collections
import datetime as dt
import glob
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
G = here.parents[1] / '01_data' / 'geothermal_Vienna'
S = G / 'processed' / 'pre_sim_dat_files'
P = 'GA_run01_stage3_gen018'
B = S / f'{P}_dat_files'

print('=' * 30, '1 slurm logs')
ROW = re.compile(r'^ +(\d+) +([0-9.e+-]+) +\d+ +([0-9.]+) +\d{4}/\d\d/\d\d +([0-9.e+-]+) +([0-9.e+-]+)', re.M)
logs = collections.defaultdict(list)
for f in os.listdir(B):
    m = re.fullmatch(r'slurm-(\d+)_(\d+)\.out', f)
    if m:
        logs[int(m[2])].append((int(m[1]), f))
rows, ends = [], collections.Counter()
for c, runs in sorted(logs.items()):
    j, f = max(runs)
    p = B / f
    t = p.read_text(errors='replace')
    r = ROW.findall(t)
    sw = [(a, b) for a, b in zip(r, r[1:]) if a[3] == b[4] and a[4] == b[3]
          and abs(float(a[3]) - float(a[4])) > 0.01 * max(abs(float(a[3])), abs(float(a[4])), 1e-30)]
    el = re.findall(r'Elapsed Time[^\n]*?([0-9.]+)\s*\(s', t) or re.findall(r'[Ee]lapsed[^\n]*?([0-9.]+)', t)
    days = f'{sw[0][0][2]}..{sw[-1][1][2]}' if sw else ''
    rows.append(dict(case=c, job=j, n_steps=len(r), n_swaps=len(sw), swap_days=days, elapsed_s=float(el[-1]) if el else np.nan))
    ends[dt.datetime.fromtimestamp(p.stat().st_mtime).strftime('%m-%d %H')] += 1
L = pd.DataFrame(rows)
cl = pd.read_csv(B / f'0_{P}_case_list.csv')
L = L.merge(cl[['case', 'case_id', 'realization']], on='case')
print(f'cases {len(L)}; jobs {L.job.value_counts().to_dict()}')
print(f'timesteps median {L.n_steps.median():.0f}, max {L.nlargest(3, "n_steps")[["case", "n_steps"]].values.tolist()}')
print(f'run time s: median {L.elapsed_s.median():.0f}, max {L.nlargest(3, "elapsed_s")[["case", "elapsed_s"]].values.tolist()}')
print('cases with rate swaps (>1%):')
print(L[L.n_swaps > 0].sort_values('n_swaps', ascending=False).to_string(index=False))
print(f'swap realizations: {L[L.n_swaps > 0].realization.value_counts().to_dict()}')
print(f'ends per hour: {sorted(ends.items())}')

print('\n' + '=' * 30, '2 GA progress')
parts = []
for d in sorted(glob.glob(str(S / 'GA_run01_stage*_gen*_dat_files'))):
    Q = os.path.basename(d).removesuffix('_dat_files')
    sr = pd.read_csv(f'{d}/0_{Q}_sim_results.csv')
    c = pd.read_csv(f'{d}/0_{Q}_case_list.csv')[['case_id', 'layout_id', 'param_set_id']]
    m = sr.merge(c, on='case_id')
    assert len(m) == len(sr)
    parts.append(m.assign(gen=Q[-6:]))
A = pd.concat(parts, ignore_index=True)
print(f'{len(A)} cases over {A.gen.nunique()} generations, {A.layout_id.nunique()} layouts')
first_gen = A.groupby('layout_id').gen.min()
s40 = set(pd.read_csv(G / 'raw' / 'to_simulate' / 'to_simulate_run01_stage2_gen013.csv').param_set_id)
s100 = set(pd.read_csv(G / 'raw' / 'to_simulate' / f"to_simulate_{P.removeprefix('GA_')}.csv").param_set_id)


def means(sets):
    x = A[A.param_set_id.isin(sets)]
    g = x.groupby('layout_id').agg(npv=('npv_MMusd', 'mean'), npv_min=('npv_MMusd', 'min'),
                                   dfst=('dFST_area_sum_km2', 'mean'), maxfst=('max_FST', 'max'),
                                   k=('param_set_id', 'nunique'))
    g = g[g.k == len(sets)].copy()
    g['gen'] = first_gen[g.index]
    rem, f, front = g, 1, {}
    while len(rem):
        nd = [i for i in rem.index if not ((rem.npv >= rem.npv[i]) & (rem.dfst <= rem.dfst[i])
                                           & ((rem.npv > rem.npv[i]) | (rem.dfst < rem.dfst[i]))).any()]
        front.update({i: f for i in nd})
        rem, f = rem.drop(nd), f + 1
    g['front'] = pd.Series(front)
    return g.sort_values('npv', ascending=False)


g40, g100 = means(s40), means(s100)
print(f'\n40-set means: {len(g40)} layouts; top 8:')
print(g40.head(8).round(4).to_string())
new14 = g40[g40.gen == 'gen014']
print('new layouts per generation, 40-set mean NPV best / median / upper quartile:')
for gg in ('gen011', 'gen012', 'gen013', 'gen014', 'gen015', 'gen016', 'gen017', 'gen018'):
    x = g40[g40.gen == gg].npv
    print(f'  {gg}: {x.max():.1f} / {x.median():.1f} / {x.quantile(0.75):.1f}  (n {len(x)}, on front 1: '
          f'{sorted(g40.index[(g40.gen == gg) & (g40.front == 1)])})')
print(f'front 1 (40 sets): {int((g40.front == 1).sum())} layouts')

print(f'\n100-set means: {len(g100)} layouts; top 10:')
print(g100.head(10).round(4).to_string())
print(f'front 1 (100 sets): {g100[g100.front == 1].round(4).to_string()}')
both = g100.join(g40[['npv', 'dfst']], rsuffix='_40')
print(f'\n100-set vs 40-set mean over the {len(both)} layouts: NPV corr {both.npv.corr(both.npv_40):.4f}, '
      f'Spearman {both.npv.corr(both.npv_40, method="spearman"):.4f}; dFST corr {both.dfst.corr(both.dfst_40):.4f}; '
      f'mean NPV shift (100 - 40) {(both.npv - both.npv_40).mean():.2f} MM$ '
      f'(range {(both.npv - both.npv_40).min():.2f} .. {(both.npv - both.npv_40).max():.2f})')
x60 = A[A.param_set_id.isin(s100 - s40)]
x40 = A[A.param_set_id.isin(s40) & A.layout_id.isin(g100.index)]
print(f'cases of the 60 new sets: NPV {x60.npv_MMusd.min():.1f} .. {x60.npv_MMusd.max():.1f} MM$ (mean {x60.npv_MMusd.mean():.1f}), '
      f'max_FST up to {x60.max_FST.max():.4f}; the 40 sets on the same layouts: mean {x40.npv_MMusd.mean():.1f}')
# gen015 addition: new layouts of gen014 and gen015 on the 100-set means (mean, P10 and minimum NPV over the 100 sets)
q = A[A.param_set_id.isin(s100)].groupby('layout_id').npv_MMusd.agg(p10=lambda v: v.quantile(0.1), mn='min')
g100 = g100.join(q)
print('\nnew layouts per generation, 100-set means: best mean / median mean / best P10 / layouts on front 1')
for gg in ('gen014', 'gen015', 'gen016', 'gen017', 'gen018'):
    x = g100[g100.gen == gg]
    print(f'  {gg}: {x.npv.max():.1f} / {x.npv.median():.1f} / {x.p10.max():.1f} (n {len(x)}, on front 1: '
          f'{sorted(x.index[x.front == 1])})')
print(f'front 1 (100 sets): {int((g100.front == 1).sum())} of {len(g100)} layouts')
print('top 10 by 100-set mean NPV, with P10 and min:')
print(g100.sort_values('npv', ascending=False).head(10)[['npv', 'p10', 'mn', 'dfst', 'maxfst', 'gen', 'front']].round(4).to_string())
print('top 10 by 100-set P10 NPV:')
print(g100.sort_values('p10', ascending=False).head(10)[['npv', 'p10', 'mn', 'dfst', 'maxfst', 'gen', 'front']].round(4).to_string())
