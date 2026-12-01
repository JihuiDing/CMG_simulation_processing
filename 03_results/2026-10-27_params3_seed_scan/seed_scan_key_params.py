"""Seed scan as seed_scan.py, recording the correlations of the dominant DGSA parameters separately:
max |rho| of any CMG parameter with P_mean and with Temp_grad, max |rho| of THEXPCOEF with any other parameter
(Petrel or CMG), and the max over all CMG x Petrel and CMG x CMG pairs. Usage: python seed_scan_key_params.py <n_seeds>"""
import io, sys
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from scipy.stats import qmc, rankdata
from pathlib import Path

out = Path(__file__).parent
D = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna')
CMG = ['KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C', 'THCOND_res_J/m-day-C', 'THEXPCOEF_1/C',
       'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg']
PET = ['Temp_grad', 'P_std', 'P_mean', 'AC', 'PV', 'PMax', 'AZ']
IP, IT, IX = PET.index('P_mean'), PET.index('Temp_grad'), CMG.index('THEXPCOEF_1/C')


def zrank(A):
    R = np.column_stack([rankdata(A[:, j]) for j in range(A.shape[1])]); return (R - R.mean(0)) / R.std(0)


def petrel_ranks():
    names = np.loadtxt(D / 'processed/pre_property_file_names/261027_realization_property_filenames.csv', delimiter=',', dtype=str)
    poro = sorted([n for n in names if 'PORO' in n.upper()], key=lambda s: int(''.join(ch for ch in s if ch.isdigit())))
    lines = (D / 'raw/from_Petrel/261027_realization_sampled_parameters.csv').read_text().splitlines()
    h = next(i for i, l in enumerate(lines) if l.startswith('Parameter,'))
    pet = pd.read_csv(io.StringIO('\n'.join([lines[h]] + [l for l in lines[h + 1:] if l.startswith('JD_')])), keep_default_na=False)
    pet['PORO_file'] = 'JD_GEOTHERMAL_' + pet.Parameter.str.extract(r'_(\d+)$')[0] + '_PORO.dat'
    return zrank(pet.set_index('PORO_file').loc[poro, PET].astype(float).to_numpy())


def scan(seeds):
    R_pet = petrel_ranks(); n = len(R_pet); rows = []
    for seed in seeds:
        R = zrank(qmc.LatinHypercube(d=len(CMG), seed=seed).random(n=n))
        C = R.T @ R_pet / n; Ccc = R.T @ R / n; np.fill_diagonal(Ccc, 0)
        rows.append(dict(seed=seed, rho_Pmean=np.abs(C[:, IP]).max(), rho_Tempgrad=np.abs(C[:, IT]).max(),
                         rho_THEXPCOEF=max(np.abs(C[IX]).max(), np.abs(Ccc[IX]).max()),
                         max_cmg_petrel=np.abs(C).max(), max_cmg_cmg=np.abs(Ccc).max()))
    return rows


if __name__ == '__main__':
    n_seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    chunks = np.array_split(np.arange(1, n_seeds + 1), 32)
    with ProcessPoolExecutor(16) as ex:
        df = pd.DataFrame([r for rows in ex.map(scan, chunks) for r in rows])
    df['max_all'] = df[['max_cmg_petrel', 'max_cmg_cmg']].max(axis=1)
    df['max_key'] = df[['rho_Pmean', 'rho_Tempgrad', 'rho_THEXPCOEF']].max(axis=1)
    df.to_csv(out / 'seed_scan_key_params.csv', index=False)
    show = ['seed', 'max_key', 'rho_Pmean', 'rho_Tempgrad', 'rho_THEXPCOEF', 'max_all', 'max_cmg_petrel', 'max_cmg_cmg']
    print('best 15 by max_key (largest of the three key correlations):')
    print(df.sort_values(['max_key', 'max_all']).head(15)[show].round(3).to_string(index=False))
    for lim in (0.15, 0.14):
        print(f'\nmax_all <= {lim}, best 10 by max_key:')
        print(df[df.max_all <= lim].sort_values(['max_key', 'max_all']).head(10)[show].round(3).to_string(index=False))
    print('\nreference seeds:'); print(df[df.seed.isin([968, 6573, 8044, 13886])][show].round(3).to_string(index=False))
