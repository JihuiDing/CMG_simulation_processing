"""Regular DGSA (one layout at a time, no layout parameter) on the maximum fault stress ratio of DGSA_select_params3:
which parameters put each fault closest to failure. Responses per layout and fault: FST_fault<f>_L<S> (max FST of
any cell, layers 2-22, 2030/2060) and, as the single-cell check, FST_p99_fault<f>_L<S> (area-weighted 99th
percentile). One response per run, so the response scaling is irrelevant.

Human's package settings (Stanford-Mineral-X DGSA, raw/DGSA-main): k-medoids on the Euclidean response distance,
k = 3, n_rep 5, seed 100; L1 distance between the quantiles of each cluster and the prior, standardized by the
bootstrap quantile at alpha 0.95 (0.91 / 0.99 as the CI), mean over the clusters, 3000 draws. Sensitive if > 1.
Writes regular_dgsa_fst_sensitivity.csv (one row per parameter, response, layout) and two figures
(pareto_FST_fault0.png, pareto_FST_fault1.png: the four layouts side by side, max FST and P99).
Usage (Anaconda python): python run_regular_dgsa_fst.py [n_draws]
"""
import contextlib
import io
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np
import pandas as pd
from sklearn.metrics.pairwise import euclidean_distances

root = Path(__file__).resolve().parents[2]
G = root / '01_data' / 'geothermal_Vienna'
sys.path.insert(0, str(G / 'raw' / 'DGSA-main' / 'src'))
sys.path.insert(0, str(root / '02_code' / 'src'))
from dgsa.computation.kmedoids import kmedoids                                         # noqa: E402
from dgsa.computation.single_parameter_sensitivity import single_parameter_sensitivity  # noqa: E402
from post_dgsa_inputs import DGSA_PARAMETERS                                           # noqa: E402

n_draws = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
LABELS = {'Temp_grad': 'temperature gradient', 'P_std': 'porosity std', 'P_mean': 'porosity mean',
          'AC': 'minor range/major range', 'PV': 'vertical range', 'PMax': 'major range', 'AZ': 'major azimuth',
          'KVKH': 'KvKh', 'PRES_init_kPa': 'initial pressure', 'FTM0': 'FTM fault0', 'FTM1': 'FTM fault1',
          'HCAP_res_J/m3-C': 'heat capacity', 'THCOND_res_J/m-day-C': 'thermal conductivity',
          'THEXPCOEF_1/C': 'thermal expansion coefficient', 'E_kPa': "Young's modulus", 'PR': "Poisson's ratio",
          'SH_MPa/km': 'max horizontal stress gradient', 'Sh_MPa/km': 'min horizontal stress gradient',
          'Sv_MPa/km': 'vertical stress gradient', 'SH_azi_deg': 'azimuth of max horizontal stress'}
F = G / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
d = pd.read_csv(F / '0_DGSA_select_params3_DGSA_params_responses.csv')
P = [p for p in DGSA_PARAMETERS if p in d.columns]
layouts = sorted({c.rsplit('_L', 1)[1] for c in d.columns if c.startswith('FST_fault')})
here = Path(__file__).parent


def dgsa(y, X):
    with contextlib.redirect_stdout(io.StringIO()):
        cl = kmedoids(distance_matrix=euclidean_distances(y), n_clusters=3, n_rep=5, max_iterations=50, random_seed=100)
        s = {a: single_parameter_sensitivity(X, cl, alpha=a, n_draws=n_draws, random_seed=100, method='l1norm')['single_l1norm']['standardized']
             for a in (0.91, 0.95, 0.99)}
    return pd.DataFrame({'sensitivity': s[0.95], 'ci_alpha_0.91': s[0.91], 'ci_alpha_0.99': s[0.99]}, index=P), cl['n_points'].tolist()


rows = []
for resp in ('FST', 'FST_p99'):
    for f in (0, 1):
        for lay in layouts:
            col = f'{resp}_fault{f}_L{lay}'
            ok = d[col].notna()
            t, sizes = dgsa(d.loc[ok, [col]].to_numpy(float), d.loc[ok, P].to_numpy(float))
            t = t.sort_values('sensitivity', ascending=False)
            print(f"{col}: n {ok.sum()}, clusters {sizes}, range {d[col].min():.3f}-{d[col].max():.3f} | "
                  + ', '.join(f'{p} {v:.2f}' for p, v in t['sensitivity'].head(6).items()))
            rows.append(t.assign(response=resp, fault=f, layout=lay, n=int(ok.sum()), clusters=str(sizes)).rename_axis('parameter').reset_index())
out = pd.concat(rows)
out.to_csv(here / 'regular_dgsa_fst_sensitivity.csv', index=False)

# summary table: sensitivity per parameter and layout, max FST and P99, per fault
for f in (0, 1):
    print(f'\n===== fault{f}: standardized sensitivity (alpha 0.95; > 1 sensitive); columns max FST per layout, then P99')
    w = out[out.fault == f].pivot_table(index='parameter', columns=['response', 'layout'], values='sensitivity')
    w = w.loc[w[('FST',)].mean(axis=1).sort_values(ascending=False).index]
    print(w.round(2).to_string())

# figures: one per fault, 4 layouts side by side, max FST bars with CI, P99 as markers
for f in (0, 1):
    fig, axes = plt.subplots(1, 4, figsize=(16, 7), sharey=True)
    order = (out[(out.fault == f) & (out.response == 'FST')].groupby('parameter')['sensitivity'].mean()
             .sort_values(ascending=True).index.tolist())
    for ax, lay in zip(axes, layouts):
        a = out[(out.fault == f) & (out.response == 'FST') & (out.layout == lay)].set_index('parameter').loc[order]
        b = out[(out.fault == f) & (out.response == 'FST_p99') & (out.layout == lay)].set_index('parameter').loc[order]
        y = np.arange(len(order))
        colors = ['#c0392b' if v > 1 else '#7f8c8d' for v in a['sensitivity']]
        ax.barh(y, a['sensitivity'], color=colors, height=0.6, label='max FST')
        ax.errorbar(a['sensitivity'], y, xerr=[a['sensitivity'] - a['ci_alpha_0.99'], a['ci_alpha_0.91'] - a['sensitivity']],
                    fmt='none', ecolor='k', elinewidth=0.8, capsize=2)
        ax.plot(b['sensitivity'], y, 'o', mfc='none', mec='#2c3e50', ms=5, label='P99 FST')
        ax.axvline(1, color='k', ls='--', lw=0.8)
        ax.set_title(f'fault{f}, layout {lay}')
        ax.set_xlabel('standardized sensitivity')
        ax.grid(axis='x', alpha=0.3)
    axes[0].set_yticks(np.arange(len(order)))
    axes[0].set_yticklabels([LABELS.get(p, p) for p in order])
    axes[0].legend(loc='lower right')
    fig.suptitle(f'Regular DGSA on the maximum fault stress ratio, fault{f} (DGSA_select_params3, 200 sets per layout; '
                 f'bars max FST with the 0.91/0.99 CI, circles P99)', fontsize=11)
    fig.tight_layout()
    fig.savefig(here / f'pareto_FST_fault{f}.png', dpi=150)
print('\nwritten: regular_dgsa_fst_sensitivity.csv, pareto_FST_fault0.png, pareto_FST_fault1.png')
