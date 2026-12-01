"""Scan LHS seeds for DGSA_select_params3 (ensemble 261027, realizations 542-741): minimise the Spearman correlation
between the 13 CMG parameters and the 7 continuous Petrel parameters. Reproduces pre3's draw:
qmc.LatinHypercube(d=13, seed).random(200), row i paired with the i-th realization in sorted order.
Usage: python seed_scan.py <n_seeds>"""
import io, sys
import numpy as np, pandas as pd
from scipy.stats import qmc, rankdata
from pathlib import Path

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing'); out = Path(__file__).parent
n_seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
D = repo / '01_data/geothermal_Vienna'
CMG = ['KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C', 'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C',
       'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
PET = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'PV', 'PMax', 'AZ']  # Zmin/Zmax not sampled in 261027

# Petrel parameters in row order (sorted realization number, as the sampler pairs them)
names = np.loadtxt(D / 'processed/pre_property_file_names/261027_realization_property_filenames.csv', delimiter=',', dtype=str)
poro = sorted([n for n in names if 'PORO' in n.upper()], key=lambda s: int(''.join(ch for ch in s if ch.isdigit())))
lines = (D / 'raw/from_Petrel/261027_realization_sampled_parameters.csv').read_text().splitlines()
h = next(i for i, l in enumerate(lines) if l.startswith('Parameter,'))
pet = pd.read_csv(io.StringIO('\n'.join([lines[h]] + [l for l in lines[h + 1:] if l.startswith('JD_')])), keep_default_na=False)
pet['PORO_file'] = 'JD_GEOTHERMAL_' + pet.Parameter.str.extract(r'_(\d+)$')[0] + '_PORO.dat'
pet = pet.set_index('PORO_file').loc[poro, PET].astype(float).reset_index(drop=True)
n = len(pet); assert n == 200


def zrank(A):
    R = np.column_stack([rankdata(A[:, j]) for j in range(A.shape[1])]); return (R - R.mean(0)) / R.std(0)


R_pet = zrank(pet.to_numpy())
ip, it = PET.index('P_mean'), PET.index('Temp_grad')
Cpp = R_pet.T @ R_pet / n; np.fill_diagonal(Cpp, 0)
print(f'Petrel-internal max |Spearman| (fixed by the ensemble): {np.abs(Cpp).max():.3f}', flush=True)

# seed 968 as drawn by pre3: check that the params3 file is this draw, then its correlations
s968 = pd.read_csv(D / 'processed/pre_parameter_sampling/DGSA_select_params3_sampled_params_seed968.csv')
assert list(s968.PORO_file) == poro, 'params3 file is not paired in sorted order'
X968 = qmc.LatinHypercube(d=len(CMG), seed=968).random(n=n)
assert np.allclose(zrank(X968), zrank(s968[CMG].to_numpy())), 'ranks differ from the seed-968 draw'  # scaling is monotone
C968 = pd.DataFrame(zrank(s968[CMG].to_numpy()).T @ R_pet / n, index=CMG, columns=PET)
C968.round(3).to_csv(out / 'seed968_spearman_cmg_x_petrel.csv')
print('\nseed 968 (current params3 file), Spearman CMG x Petrel:'); print(C968.round(2).to_string())

rows = []
for seed in range(1, n_seeds + 1):
    R = zrank(qmc.LatinHypercube(d=len(CMG), seed=seed).random(n=n))  # ranks are scale-free
    C = R.T @ R_pet / n
    Ccc = R.T @ R / n; np.fill_diagonal(Ccc, 0)
    rows.append(dict(seed=seed, max_abs_rho_any_petrel=np.abs(C).max(), rms_rho_petrel=np.sqrt((C ** 2).mean()),
                     max_abs_rho_Pmean=np.abs(C[:, ip]).max(), max_abs_rho_Tempgrad=np.abs(C[:, it]).max(),
                     max_abs_rho_cmg_cmg=np.abs(Ccc).max(),
                     max_abs_rho_all=max(np.abs(C).max(), np.abs(Ccc).max())))
    if seed % 5000 == 0:
        print(seed, flush=True)
df = pd.DataFrame(rows); df.to_csv(out / 'seed_scan.csv', index=False)
print('\nseed 968:', df.loc[df.seed == 968].round(3).to_dict('records')[0])
print('\npercentiles of max |rho| CMG x Petrel over seeds:', np.percentile(df.max_abs_rho_any_petrel, [1, 50, 99]).round(3))
print('\nbest 10 by max |rho| CMG x Petrel:'); print(df.sort_values('max_abs_rho_any_petrel').head(10).round(3).to_string(index=False))
print('\nbest 10 by max |rho| over all pairs (CMG x Petrel and CMG x CMG):'); print(df.sort_values('max_abs_rho_all').head(10).round(3).to_string(index=False))
best = int(df.sort_values(['max_abs_rho_all', 'rms_rho_petrel']).seed.iloc[0])
Rb = zrank(qmc.LatinHypercube(d=len(CMG), seed=best).random(n=n))
Cb = pd.DataFrame(Rb.T @ R_pet / n, index=CMG, columns=PET); Cb.round(3).to_csv(out / f'seed{best}_spearman_cmg_x_petrel.csv')
print(f'\nrecommended seed {best}, Spearman CMG x Petrel:'); print(Cb.round(2).to_string())
