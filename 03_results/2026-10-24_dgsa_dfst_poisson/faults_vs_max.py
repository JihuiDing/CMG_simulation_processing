"""dFST responses for DGSA: per fault (fault0 + fault1 of each layout) vs the maximum of the two faults, with the human's DGSA package."""
import sys, io, contextlib
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics.pairwise import euclidean_distances
from sklearn.preprocessing import MinMaxScaler
G = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
sys.path.insert(0, G + 'raw/DGSA-main/src')
from dgsa.computation.kmedoids import kmedoids
from dgsa.computation.single_parameter_sensitivity import compute_single_l1norm_distance_observed_and_bootstrapped
d = pd.read_csv(G + 'processed/pre_sim_dat_files/DGSA_select_params2_dat_files/0_DGSA_select_params2_DGSA_params_responses.csv')
P = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'Zmin', 'Zmax', 'PV', 'PMax', 'AZ', 'KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C',
     'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C', 'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
L = ['S01', 'S02', 'S03', 'S04']
R_max = [f'dFST_max_L{l}' for l in L]; R_flt = [f'dFST_fault{f}_L{l}' for l in L for f in (0, 1)]
d = d[d[R_flt].notna().all(1)].reset_index(drop=True); X = d[P].to_numpy(float)

print('1. which fault holds the maximum, and how the two faults compare')
for l in L:
    f0, f1 = d[f'dFST_fault0_L{l}'], d[f'dFST_fault1_L{l}']
    print(f'  {l}: fault1 is the max in {(f1 >= f0).mean() * 100:.0f} % of sets; median fault0 {f0.median():.4f}, fault1 {f1.median():.4f};',
          f'Spearman fault0-fault1 {spearmanr(f0, f1)[0]:+.2f}; top parameters fault0: ',
          ', '.join(f'{p} {spearmanr(d[p], f0)[0]:+.2f}' for p in sorted(P, key=lambda p: -abs(spearmanr(d[p], f0)[0]))[:3]),
          '| fault1: ', ', '.join(f'{p} {spearmanr(d[p], f1)[0]:+.2f}' for p in sorted(P, key=lambda p: -abs(spearmanr(d[p], f1)[0]))[:3]))


def dgsa(Y):
    with contextlib.redirect_stdout(io.StringIO()):
        cl = kmedoids(euclidean_distances(Y), 3, 5, 50, 100)
    obs, _, q = compute_single_l1norm_distance_observed_and_bootstrapped(X, cl, 3000, 0.95, 100)
    return pd.Series((obs / q).mean(1), index=P)


scal = {'min-max': lambda Y: MinMaxScaler().fit_transform(Y), 'raw': lambda Y: Y, 'z': lambda Y: (Y - Y.mean(0)) / Y.std(0)}
res = {f'{rn} / {sn}': dgsa(sf(d[R].to_numpy(float))) for rn, R in [('max (4)', R_max), ('faults (8)', R_flt)] for sn, sf in scal.items()}
t = pd.DataFrame(res); rk = t.rank(ascending=False).astype(int)
print('\n2. DGSA (human settings except the scaling); value (rank), parameters in the top 8 of any variant:')
top = sorted(set(sum([list(t[c].nlargest(8).index) for c in t], [])), key=lambda p: -t.loc[p].mean())
print(pd.DataFrame({c: t.loc[top, c].round(2).astype(str) + ' (' + rk.loc[top, c].astype(str) + ')' for c in t}).to_string())
t.to_csv(sys.argv[1])
