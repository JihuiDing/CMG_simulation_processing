"""LHS seed for the GA batch (realizations 742-841; only PR and THEXPCOEF sampled, 2026-11-02).
As in pre3_generate_sim_files_Vienna_GA.ipynb: qmc.LatinHypercube(d=2, seed).random(100), columns (THEXPCOEF, PR) in the notebook's order,
row i paired with the i-th realization of 261028_realization_property_filenames.csv in sorted order (742-841).
Petrel side: Temp_grad and mean active porosity of each realization from the extracted files
(../2026-11-02_real742_841_extraction_check/verify_742_841.csv). The porosity is one field rescaled, so its mean is a
monotone function of P_mean and has the same ranks; Spearman only needs ranks. Criterion: smallest maximum |Spearman| over
PR-THEXPCOEF, PR/THEXPCOEF x P_mean, PR/THEXPCOEF x Temp_grad. Seeds 1-20000; writes seed_scan_GA.csv."""
import numpy as np, pandas as pd
from scipy.stats import qmc, rankdata
v = pd.read_csv('../2026-11-02_real742_841_extraction_check/verify_742_841.csv').sort_values('real')
assert v.real.tolist() == list(range(742, 842))
Pm, Tg = rankdata(v.PORO_mean_active), rankdata(v.Temp_grad_C_per_km)
def rho(a, b):
    return np.corrcoef(a, b)[0, 1]   # Pearson of ranks = Spearman (no ties)
rows = []
for s in range(1, 20001):
    x = qmc.LatinHypercube(d=2, seed=s).random(100)
    tx, pr = rankdata(x[:, 0]), rankdata(x[:, 1])  # notebook order: THEXPCOEF_1/C, PR
    r = dict(seed=s, PR_THEX=rho(pr, tx), PR_Pmean=rho(pr, Pm), PR_Tgrad=rho(pr, Tg), THEX_Pmean=rho(tx, Pm), THEX_Tgrad=rho(tx, Tg))
    r['max_abs'] = max(abs(r[k]) for k in ('PR_THEX', 'PR_Pmean', 'PR_Tgrad', 'THEX_Pmean', 'THEX_Tgrad'))
    rows.append(r)
d = pd.DataFrame(rows); d.to_csv('seed_scan_GA.csv', index=False, float_format='%.5f')
print(f'Petrel side (fixed by the ensemble): Spearman(P_mean, Temp_grad) {rho(Pm, Tg):+.3f}')
print('max |rho| over seeds: median {:.3f}, 1st-99th pct {:.3f}-{:.3f}; one coefficient std ~ 1/sqrt(99) = {:.3f}'.format(
    d.max_abs.median(), d.max_abs.quantile(.01), d.max_abs.quantile(.99), 1 / np.sqrt(99)))
print(d.nsmallest(5, 'max_abs').round(4).to_string(index=False))
print('seed 3369 (params3):'); print(d[d.seed == 3369].round(4).to_string(index=False))
