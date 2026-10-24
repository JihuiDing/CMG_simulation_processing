"""Scan LHS seeds for the DGSA design: minimise the correlation of every CMG parameter with P_mean.
Reproduces pre3's draw: qmc.LatinHypercube(d=13, seed).random(200), rows paired with realizations
242..441 in sorted order (so the Petrel parameters of row i are fixed)."""
import io, sys
import numpy as np, pandas as pd
from scipy.stats import qmc, rankdata
from pathlib import Path

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing'); out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
n_seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 5000
CMG = ['KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C', 'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C',
       'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
PET = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'Zmin', 'Zmax', 'PV', 'PMax', 'AZ']

# Petrel parameters in row order (sorted realization number, as the sampler pairs them)
names = np.loadtxt(repo / '01_data/geothermal_Vienna/processed/pre_property_file_names/261020_realization_property_filenames.csv', delimiter=',', dtype=str)
poro = sorted([n for n in names if 'PORO' in n.upper()], key=lambda s: int(''.join(ch for ch in s if ch.isdigit())))
lines = (repo / '01_data/geothermal_Vienna/raw/from_Petrel/261020_realization_sampled_parameters.csv').read_text().splitlines()
h = next(i for i, l in enumerate(lines) if l.startswith('Parameter,'))
pet = pd.read_csv(io.StringIO('\n'.join([lines[h]] + [l for l in lines[h + 1:] if l.startswith('JD_')])))
pet['PORO_file'] = 'JD_GEOTHERMAL_' + pet.Parameter.str.extract(r'_(\d+)$')[0] + '_PORO.dat'
pet = pet.set_index('PORO_file').loc[poro, PET].astype(float).reset_index(drop=True)
n = len(pet); assert n == 200
R_pet = np.column_stack([rankdata(pet[c]) for c in PET]); R_pet = (R_pet - R_pet.mean(0)) / R_pet.std(0)
ip = PET.index('P_mean'); it = PET.index('Temp_grad')
print('Petrel-internal Spearman with P_mean (fixed by the ensemble, independent of the seed):',
      {c: round(float((R_pet[:, ip] * R_pet[:, PET.index(c)]).mean()), 3) for c in PET if c != 'P_mean'}, flush=True)

rows = []
for seed in range(1, n_seeds + 1):
    X = qmc.LatinHypercube(d=len(CMG), seed=seed).random(n=n)       # ranks are scale-free: no need to scale
    R = np.column_stack([rankdata(X[:, j]) for j in range(X.shape[1])]); R = (R - R.mean(0)) / R.std(0)
    C = R.T @ R_pet / n                                               # Spearman CMG x Petrel (13 x 9)
    Ccc = R.T @ R / n; np.fill_diagonal(Ccc, 0)
    rows.append(dict(seed=seed, max_abs_rho_Pmean=np.abs(C[:, ip]).max(), max_abs_rho_Tempgrad=np.abs(C[:, it]).max(),
                     max_abs_rho_any_petrel=np.abs(C).max(), max_abs_rho_cmg_cmg=np.abs(Ccc).max(),
                     rms_rho_Pmean=np.sqrt((C[:, ip] ** 2).mean())))
    if seed % 1000 == 0:
        print(seed, flush=True)
df = pd.DataFrame(rows); df.to_csv(out / 'seed_scan.csv', index=False)
for s in (11, 12):
    print(f"seed {s}: ", df.loc[df.seed == s].round(3).to_dict('records')[0])
print('\nbest 10 by max |rho| with P_mean:'); print(df.sort_values('max_abs_rho_Pmean').head(10).round(3).to_string(index=False))
sub = df[(df.max_abs_rho_Pmean <= 0.05)]
print(f"\n{len(sub)} seeds with max |rho(P_mean)| <= 0.05; best of them by max |rho| with any Petrel parameter:")
print(sub.sort_values('max_abs_rho_any_petrel').head(10).round(3).to_string(index=False))
