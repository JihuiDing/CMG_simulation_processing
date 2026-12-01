"""Stacked DGSA (one row per simulation, layout as a parameter) on the params2 files from
02_code/scripts/post_dgsa_stacked_layout_inputs.py, with the layout one-hot coded and the
block-permutation null of 02_code/src/dgsa_block_permutation.py; the four layout columns are
combined into one layout score. NPV alone and I_dFST alone: raw responses; NPV + I_dFST: z-scores.
The sampled parameters are compared with the package's row-wise null. Usage: python run_stacked_dgsa.py [n_draws]"""
import contextlib
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics.pairwise import euclidean_distances
from sklearn.preprocessing import StandardScaler

root = Path(__file__).resolve().parents[2]
G = root / '01_data' / 'geothermal_Vienna'
sys.path.insert(0, str(G / 'raw' / 'DGSA-main' / 'src'))
sys.path.insert(0, str(root / '02_code' / 'src'))
from dgsa.computation.kmedoids import kmedoids                                         # noqa: E402
from dgsa.computation.single_parameter_sensitivity import single_parameter_sensitivity  # noqa: E402
from dgsa.visualization.single_pareto import single_pareto_standardized                 # noqa: E402
from dgsa_block_permutation import block_permutation_sensitivity, combine_columns, infer_groups, one_hot, sensitivity_at_alphas  # noqa: E402

n_draws = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
# plot labels, as in the human's I_dFST DGSA chart (2026-10-26)
LABELS = {'Temp_grad': 'temperature gradient', 'P_std': 'porosity std', 'P_mean': 'porosity mean',
          'AC': 'minor range/major range', 'Zmin': 'fractal map Zmin', 'Zmax': 'fractal map Zmax',
          'PV': 'vertical range', 'PMax': 'major range', 'AZ': 'major azimuth', 'KVKH': 'KvKh',
          'PRES_init_kPa': 'initial pressure', 'FTM0': 'FTM fault0', 'FTM1': 'FTM fault1',
          'HCAP_res_J/m3-C': 'heat capacity', 'THCOND_res_J/m-day-C': 'thermal conductivity',
          'THEXPCOEF_1/C': 'thermal expansion coefficient', 'E_kPa': "Young's modulus", 'PR': "Poisson's ratio",
          'SH_MPa/km': 'max horizontal stress gradient', 'Sh_MPa/km': 'min horizontal stress gradient',
          'Sv_MPa/km': 'vertical stress gradient', 'SH_azi_deg': 'azimuth of max horizontal stress',
          'layout': 'well layout'}
F = G / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params2_dat_files'
df_parameters = pd.read_csv(F / '0_DGSA_select_params2_DGSA_stacked_parameters.csv')
df_responses = pd.read_csv(F / '0_DGSA_select_params2_DGSA_stacked_responses.csv')

# 1. drop the unfinished runs from both files
keep = df_responses.notna().all(axis=1).to_numpy()
df_parameters, df_responses = df_parameters[keep].reset_index(drop=True), df_responses[keep].reset_index(drop=True)
# 2. layout code 1-4 -> four 0/1 columns
lay = one_hot(df_parameters.pop('layout').map({1: 'S01', 2: 'S02', 3: 'S03', 4: 'S04'}))
df_parameters = pd.concat([df_parameters, lay], axis=1)
parameter_names = df_parameters.columns.tolist()
parameter_values = df_parameters.to_numpy(float)
within = [parameter_names.index(c) for c in lay.columns]
# 3. parameter-set id of each row (rows with identical sampled parameters)
groups = infer_groups(parameter_values, within_cols=within)
print(f"{len(parameter_values)} simulations, {len(np.unique(groups))} parameter sets, parameters {len(parameter_names)}")

out = []
for name, cols, scale, png in [('NPV', ['npv_MMusd'], False, 'pareto_npv.png'),
                               ('I_dFST', ['dFST_area_sum_km2'], False, 'pareto_I_dFST.png'),
                               ('NPV + I_dFST (z-score)', ['npv_MMusd', 'dFST_area_sum_km2'], True, 'pareto_npv_and_I_dFST.png')]:
    y = df_responses[cols].to_numpy(float)
    y = StandardScaler().fit_transform(y) if scale else y
    with contextlib.redirect_stdout(io.StringIO()):
        clustering = kmedoids(distance_matrix=euclidean_distances(y), n_clusters=3, n_rep=5, max_iterations=50, random_seed=100)
        rowwise = single_parameter_sensitivity(parameter_values, clustering, alpha=0.95, n_draws=n_draws,
                                               random_seed=100, method='l1norm')['single_l1norm']['standardized']
    block = block_permutation_sensitivity(parameter_values, clustering, groups, within_cols=within,
                                          alpha=0.95, n_draws=n_draws, random_seed=100)
    block, names = combine_columns(block, parameter_names, {'layout': lay.columns.tolist()})
    lo, _, hi = sensitivity_at_alphas(block)          # 0.91 / 0.99, for single_pareto_ci
    t = pd.DataFrame({'block_permutation': block['standardized'], 'ci_alpha_0.99': hi, 'ci_alpha_0.91': lo,
                      'package_rowwise': pd.Series(rowwise, index=parameter_names).reindex(names).values}, index=names)
    t = t.sort_values('block_permutation', ascending=False)
    print(f"\n===== {name}: clusters {clustering['n_points'].tolist()}")
    print(t.head(10).round(2).to_string())
    out.append(t.assign(response=name))
    fig = single_pareto_standardized(block, [LABELS[c] for c in names], fig_size=(7.5, 7.5))
    fig.savefig(Path(__file__).with_name(png), dpi=150)
pd.concat(out).rename_axis('parameter').to_csv(Path(__file__).with_name('stacked_dgsa_sensitivity.csv'))
