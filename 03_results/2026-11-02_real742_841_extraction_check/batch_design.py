"""What varies across 742-841: implied P_mean (mean active porosity / 0.692, the 542-741 relation), porosity std,
temperature gradient; their spread (Latin-hypercube-like?), correlation, and the same numbers for 642-741."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
n = pd.read_csv('verify_742_841.csv'); o = pd.read_csv('../2026-10-27_real542_641_extraction_check/verify_642_741.csv')
for name, d in (('742-841', n), ('642-741', o)):
    pm, tg = d.PORO_mean_active / 0.692, d.Temp_grad_C_per_km
    print(f'{name}: implied P_mean {pm.min():.4f}-{pm.max():.4f}, Temp_grad {tg.min():.2f}-{tg.max():.2f} C/km, '
          f'Spearman(P_mean, Temp_grad) {spearmanr(pm, tg)[0]:+.3f}')
    for v, lab in ((pm, 'P_mean'), (tg, 'Temp_grad')):
        h = np.histogram(v, bins=10, range=(v.min(), v.max() + 1e-12))[0]
        print(f'   {lab} per tenth of its range: {h.tolist()}')
    print(f'   corr_V4 {d.corr_V4.min():.4f}-{d.corr_V4.max():.4f}; logk slope {d.logk_slope.min():.1f}-{d.logk_slope.max():.1f}, '
          f'Spearman(slope, mean poro) {spearmanr(d.logk_slope, d.PORO_mean_active)[0]:+.3f}')
