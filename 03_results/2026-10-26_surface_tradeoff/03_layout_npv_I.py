import sys, numpy as np, pandas as pd, glob
sys.path.insert(0, 'Z:/jding/GitHub_Oak/CMG_simulation_processing/02_code/src')
from pre_CMG_format_decompress import CMG_format_decompress
D = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
d = pd.read_csv(D + 'processed/pre_sim_dat_files/DGSA_select_params2_dat_files/0_DGSA_select_params2_DGSA_params_responses.csv')
print([c for c in d.columns if '_L' in c][:40])
for L in ['S01', 'S02', 'S03', 'S04']:
    cols = [c for c in d.columns if c.endswith(f'_L{L}') and (c.startswith('npv') or c.startswith('dFST_area_sum') or c.startswith('dFST_max'))]
    print(L, {c.replace(f'_L{L}', ''): round(d[c].mean(), 3) for c in cols}, 'n', d[cols[0]].notna().sum())
# mean-over-sets Pareto: rank
pass
pass
# per set: how often is the best-NPV layout also the lowest-I layout?
npv = d[[f'npv_MMusd_L{L}' for L in ['S01','S02','S03','S04']]].values; I = d[[f'dFST_area_sum_km2_L{L}' for L in ['S01','S02','S03','S04']]].values
ok = np.isfinite(npv).all(1) & np.isfinite(I).all(1)
print('sets complete', ok.sum(), 'best-NPV layout == min-I layout in', (npv[ok].argmax(1) == I[ok].argmin(1)).mean())
print('best NPV layout counts', np.bincount(npv[ok].argmax(1), minlength=4), 'min I layout counts', np.bincount(I[ok].argmin(1), minlength=4))
# poro-perm relation in one realization
ni, nj, nk = 139, 248, 23
f = sorted(glob.glob(D + 'processed/pre_properties/*_PORO.dat'))[0]
po = CMG_format_decompress(f); pe = CMG_format_decompress(f.replace('PORO', 'PERMX'))
m2 = po > 0.002
print('poro-perm corr (log perm)', np.corrcoef(po[m2], np.log10(pe[m2]))[0, 1], 'perm range', pe[m2].min(), pe[m2].max(), 'poro range', po[m2].min(), po[m2].max())
# fit log10 k = a + b*phi
b, a = np.polyfit(po[m2], np.log10(pe[m2]), 1); print('log10 k = %.2f + %.2f phi' % (a, b))
# per-realization sampled parameters: which realization corresponds and its P_mean
sp = pd.read_csv(D + 'raw/from_Petrel/261020_realization_sampled_parameters.csv'); print(sp.columns.tolist()[:20]); print(sp.head(3).T)
