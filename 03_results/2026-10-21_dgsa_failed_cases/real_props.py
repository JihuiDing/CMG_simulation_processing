"""Property statistics of the 200 DGSA realizations: whole reservoir and at the S03/S04 well columns."""
import sys, time
import numpy as np, pandas as pd
from pathlib import Path
repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
sys.path.insert(0, str(repo / '02_code/src'))
from pre_CMG_format_decompress import CMG_format_decompress
out = Path(sys.argv[1]); out.parent.mkdir(parents=True, exist_ok=True)
cl = pd.read_csv(repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files/0_DGSA_select_params_case_list.csv')
reals = sorted(cl['PORO_file'].str.extract(r'_(\d+)_')[0].astype(int).unique())
NI, NJ, NK = 139, 248, 23
wells = {'S03_INJ': [(49, 78), (54, 87), (56, 71)], 'S03_PRO': [(51, 96), (60, 80), (62, 91)],
         'S04_PRO': [(54, 118), (62, 124), (64, 114)]}   # CMG (i, j), 1-based; S04 injectors = S03 injectors
layers = slice(4, 20)   # k = 5..20 (perforated)

def load(name):
    a = np.asarray(CMG_format_decompress(str(repo / '01_data/geothermal_Vienna/processed/pre_properties' / name)), dtype=float)
    assert a.size == NI * NJ * NK, a.size
    return a.reshape(NK, NJ, NI)   # CMG order: i fastest

rows = []
t0 = time.time()
for r in reals:
    try:
        poro = load(f'JD_GEOTHERMAL_{r}_PORO.dat'); perm = load(f'JD_GEOTHERMAL_{r}_PERMX.dat')
    except Exception as e:
        rows.append(dict(real=r, error=str(e)[:80])); continue
    act = poro > 0
    res = act.copy(); res[:4] = False; res[20:] = False     # reservoir layers 5-20
    row = dict(real=r, n_active=int(act.sum()), mean_poro=poro[act].mean(), mean_poro_res=poro[res].mean(),
               geomean_perm_res=np.exp(np.log(np.maximum(perm[res], 1e-12)).mean()),
               n_poro_lt_0p01=int((poro[res] < 0.01).sum()), max_poro=float(poro.max()), n_poro_gt_1=int((poro > 1).sum()))
    for key, pts in wells.items():
        vals_k, vals_p = [], []
        for (i, j) in pts:
            col_p = perm[layers, j - 1, i - 1]; col_f = poro[layers, j - 1, i - 1]
            vals_k.append(np.exp(np.log(np.maximum(col_p, 1e-12)).mean())); vals_p.append(col_f.mean())
        row[f'{key}_geomean_perm'] = np.exp(np.mean(np.log(vals_k))); row[f'{key}_mean_poro'] = np.mean(vals_p)
        row[f'{key}_min_well_perm'] = min(vals_k)
    rows.append(row)
    if len(rows) % 25 == 0:
        print(len(rows), f'{time.time() - t0:.0f} s', flush=True); pd.DataFrame(rows).to_csv(out, index=False)
pd.DataFrame(rows).to_csv(out, index=False)
print('done', len(rows), f'{time.time() - t0:.0f} s')
