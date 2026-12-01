"""Joint NPV + I_dFST stacked DGSA (z-scores, block permutation, one layout score) for 3-8 clusters.
Same inputs and settings as run_stacked_dgsa.py; the silhouette of each clustering is printed to
help choose k. Writes joint_n_clusters_sensitivity.csv and pareto_npv_and_I_dFST_k<k>.png.
Usage: python run_joint_n_clusters.py [n_draws]"""
import contextlib
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import silhouette_score
from sklearn.metrics.pairwise import euclidean_distances
from sklearn.preprocessing import StandardScaler

here = Path(__file__).resolve().parent
root = here.parents[1]
G = root / '01_data' / 'geothermal_Vienna'
sys.path.insert(0, str(G / 'raw' / 'DGSA-main' / 'src'))
sys.path.insert(0, str(root / '02_code' / 'src'))
from dgsa.computation.kmedoids import kmedoids                           # noqa: E402
from dgsa.visualization.single_pareto import single_pareto_standardized   # noqa: E402
from dgsa_block_permutation import block_permutation_sensitivity, combine_columns, infer_groups, one_hot  # noqa: E402

n_draws = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
F = G / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
df_parameters = pd.read_csv(F / '0_DGSA_select_params3_DGSA_stacked_parameters.csv')
df_responses = pd.read_csv(F / '0_DGSA_select_params3_DGSA_stacked_responses.csv')
keep = df_responses.notna().all(axis=1).to_numpy()
df_parameters, df_responses = df_parameters[keep].reset_index(drop=True), df_responses[keep].reset_index(drop=True)
lay = one_hot(df_parameters.pop('layout').map({1: 'S01', 2: 'S02', 3: 'S03', 4: 'S04'}))
df_parameters = pd.concat([df_parameters, lay], axis=1)
parameter_names = df_parameters.columns.tolist()
X = df_parameters.to_numpy(float)
within = [parameter_names.index(c) for c in lay.columns]
groups = infer_groups(X, within_cols=within)

# plot labels, as in run_stacked_dgsa.py
LABELS = {'Temp_grad': 'temperature gradient', 'P_std': 'porosity std', 'P_mean': 'porosity mean',
          'AC': 'minor range/major range', 'Zmin': 'fractal map Zmin', 'Zmax': 'fractal map Zmax',
          'PV': 'vertical range', 'PMax': 'major range', 'AZ': 'major azimuth', 'KVKH': 'KvKh',
          'PRES_init_kPa': 'initial pressure', 'FTM0': 'FTM fault0', 'FTM1': 'FTM fault1',
          'HCAP_res_J/m3-C': 'heat capacity', 'THCOND_res_J/m-day-C': 'thermal conductivity',
          'THEXPCOEF_1/C': 'thermal expansion coefficient', 'E_kPa': "Young's modulus", 'PR': "Poisson's ratio",
          'SH_MPa/km': 'max horizontal stress gradient', 'Sh_MPa/km': 'min horizontal stress gradient',
          'Sv_MPa/km': 'vertical stress gradient', 'SH_azi_deg': 'azimuth of max horizontal stress',
          'layout': 'well layout'}

y = StandardScaler().fit_transform(df_responses[['npv_MMusd', 'dFST_area_sum_km2']].to_numpy(float))
D = euclidean_distances(y)
cols, summary = {}, []
for k in range(3, 9):
    with contextlib.redirect_stdout(io.StringIO()):
        cl = kmedoids(distance_matrix=D, n_clusters=k, n_rep=5, max_iterations=50, random_seed=100)
    res = block_permutation_sensitivity(X, cl, groups, within_cols=within, alpha=0.95, n_draws=n_draws, random_seed=100)
    res, names = combine_columns(res, parameter_names, {'layout': lay.columns.tolist()})
    cols[f'k{k}'] = pd.Series(res['standardized'], index=names)
    sil = silhouette_score(D, cl['cluster_assignments'], metric='precomputed')
    summary.append({'k': k, 'silhouette': sil, 'cluster sizes': sorted(cl['n_points'].tolist())})
    fig = single_pareto_standardized(res, [LABELS[c] for c in names], fig_size=(7.5, 7.5), title=f'NPV + I_ΔFST (z-score), {k} clusters')
    fig.savefig(here / f'pareto_npv_and_I_dFST_k{k}.png', dpi=150)
t = pd.DataFrame(cols)
t = t.loc[t.max(axis=1).sort_values(ascending=False).index]
t.rename_axis('parameter').to_csv(here / 'joint_n_clusters_sensitivity.csv')
print(pd.DataFrame(summary).round(3).to_string(index=False))
print(t.head(10).round(2).to_string())
