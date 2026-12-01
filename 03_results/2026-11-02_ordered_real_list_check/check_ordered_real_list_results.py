"""Check of the processed ordered_real_list batch (Sherlock runs 2026-11-02/03, post1 check, post2 NPV, post3 area
integral) before assembling the simulation results. Read-only on the data.
1. Simulations: 400 cases usable in the post1 check (normal end, end date, grid times, readable sr3, md5 list);
   the dat files unchanged since the setup check (verify_dat_files.csv).
2. Summaries: case-list columns of the NPV and area-integral summaries = the case list; no note; every case has a value;
   NPV settings as params3 (facility, costs, years); area integral layers 2-22, noise floor 1e-4, 2030 -> 2060;
   I_dFST = sum of the faults; 400 energy/water profiles.
3. Recomputation for a sample (extremes + random): NPV from the stored profiles with the post2 settings, I_dFST
   from the sr3 (copied to the local disk first) with post_delta_fst.area_integral_case_row.
4. What assembly needs: the FST summary (post3 delta FST) for max_FST.
Usage (Anaconda python): python check_ordered_real_list_results.py [n_random]"""
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
root = here.parents[1]
sys.path.insert(0, str(root / '02_code' / 'src'))
from post_calculate_npv import EconParams, evaluate_folder, load_case_table, load_grid  # noqa: E402
from post_delta_cfs import load_fault_cells                                         # noqa: E402
from post_delta_fst import area_integral_case_row                                   # noqa: E402

G = root / '01_data' / 'geothermal_Vienna'
S = G / 'processed' / 'pre_sim_dat_files'
F = S / 'ordered_real_list_dat_files'
P = '0_ordered_real_list_'
Q = S / 'DGSA_select_params3_dat_files' / '0_DGSA_select_params3_'
problems = []


def check(ok, msg):
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok:
        problems.append(msg)


cl = pd.read_csv(F / f'{P}case_list.csv').sort_values('case').reset_index(drop=True)
chk = pd.read_csv(F / f'{P}sim_check_summary.csv')
npv = pd.read_csv(F / f'{P}npv_summary.csv')
ai = pd.read_csv(F / f'{P}dFST_area_integral_summary.csv')
chk3 = pd.read_csv(f'{Q}sim_check_summary.csv')
npv3 = pd.read_csv(f'{Q}npv_summary.csv')

print('[1 simulations]')
n = len(cl)
check(len(chk) == n and (chk.use_case == 'y').all() and chk.finished_normally.all(), f"post1 check: {(chk.use_case == 'y').sum()} of {len(chk)} usable, all finished normally")
check(chk.end_date.nunique() == 1 and chk.end_date.iloc[0] == chk3.end_date.mode()[0], f'end date {chk.end_date.unique()} (params3 {chk3.end_date.mode()[0]})')
g = chk[['n_grid_times', 'first_grid_date', 'last_grid_date']].drop_duplicates()
g3 = chk3[['n_grid_times', 'first_grid_date', 'last_grid_date']].drop_duplicates()
check(len(g) == 1 and g.values.tolist() == g3.values.tolist(), f'grid output {g.values.tolist()} (params3 {g3.values.tolist()})')
# the NUL-block scan is for copies read over Z: (empty on Sherlock, as for params3)
check(chk.readable.all() and chk.read_error.isna().all() and (chk.nul_mib_blocks.fillna(0) == 0).all(), 'every sr3 readable (properties and grid shape checked on Sherlock)')
md5 = dict(line.split()[::-1] for line in (F / f'{P}sr3_md5_list.txt').read_text().splitlines() if line.strip())
check(len(md5) == n and all(md5.get(f'{c}.sr3') == m for c, m in zip(chk.case, chk.md5)), f'md5 list: {len(md5)} entries = sim check')   # case column 'case<N>'
mpct = chk.mismatch_pct.abs().max()
print(f'     largest material-balance mismatch {mpct:.3g} % (params3 {chk3.mismatch_pct.abs().max():.3g} %)')
v = pd.read_csv(here / 'verify_dat_files.csv')
size = {p.name: p.stat().st_size for p in F.glob('case*.dat')}
check(all(size[f] == b for f, b in zip(v.file, v.n_bytes)) and len(size) == n, 'dat files unchanged since the setup check (sizes)')
check(all((F / f'case{c}.{e}').is_file() for c in cl.case for e in ('out', 'sr3')), '400 .out and .sr3')

print('\n[2 summaries]')
cols = list(cl.columns)
for name, d in (('NPV', npv), ('area-integral', ai)):
    d = d.sort_values('case').reset_index(drop=True)
    same = list(d.columns[:len(cols)]) == cols and all(
        (d[c] == cl[c]).all() if d[c].dtype == object else np.allclose(d[c], cl[c], rtol=1e-12) for c in cols)
    check(same and len(d) == n, f'{name} summary: case-list columns = case list, {len(d)} rows')
check((npv.npv_note.fillna('') == '').all() and npv.npv_usd.notna().all(), 'NPV: no note, a value for every case')
check((ai.dfst_ai_note.fillna('') == '').all() and ai.dFST_area_integral_km2.notna().all(), 'area integral: no note, a value for every case')
const = ['facility_ij', 'n_wells', 'flowline_length_m', 'n_years', 'capex_facility_fixed_usd', 'capex_flowline_usd',
         'opex_wells_usd', 'opex_facility_om_usd', 'opex_wells_pv_usd', 'opex_facility_om_pv_usd']
check(all(set(npv[c].astype(str)) == set(npv3[c].astype(str)) for c in const),
      'NPV settings as params3 (facility 73-96, 6 wells, no flowline, 30 years, facility 90 MM$, well and O&M costs)')
check((ai.k_range == '2-22').all() and (ai.noise_floor == 1e-4).all() and (ai.start_date == '2030-01-01').all()
      and (ai.end_date_used == '2060-01-01').all(), 'area integral: layers 2-22, noise floor 1e-4, 2030-01-01 -> 2060-01-01')
s = ai[[c for c in ai.columns if c.endswith('_dFST_area_integral_km2')]].sum(axis=1)
check(np.allclose(s, ai.dFST_area_integral_km2, atol=2e-9), 'I_dFST = sum of the faults')
print(f"     area-integral date {ai.area_integral_date.value_counts().to_dict()}; inactive fault cells "
      f"{ai.fault0_n_inactive_cells.unique()} / {ai.fault1_n_inactive_cells.unique()}, tensile {ai.fault0_n_tensile_cells.max()} / {ai.fault1_n_tensile_cells.max()}")
ew = sorted((F / f'{P}energy_water_csv').glob('case*_energy_water.csv'))
check(len(ew) == n, f'{len(ew)} energy/water profiles')
t = npv.set_index('case')
for lid, d in npv.groupby('layout_id'):
    a = ai[ai.layout_id == lid]
    print(f"     {lid}: NPV {d.npv_usd.min() / 1e6:8.1f} / {d.npv_usd.median() / 1e6:6.1f} / {d.npv_usd.max() / 1e6:6.1f} MM$ (min/median/max); "
          f"I {a.dFST_area_integral_km2.min():.5f} / {a.dFST_area_integral_km2.median():.5f} / {a.dFST_area_integral_km2.max():.5f} km2; "
          f"fault1 max FST loaded {a.fault1_max_FST_loaded.max():.4f}")

print('\n[3 recomputation of a sample]')
k = int(sys.argv[1]) if len(sys.argv) > 1 else 8
rng = np.random.default_rng(1103)
ext = {int(npv.case[npv.npv_usd.idxmax()]), int(npv.case[npv.npv_usd.idxmin()]),
       int(ai.case[ai.dFST_area_integral_km2.idxmax()]), int(ai.case[ai.dFST_area_integral_km2.idxmin()])}
sample = sorted(ext | set(rng.choice(cl.case.to_numpy(), k, replace=False).tolist()))
tmp = Path(tempfile.mkdtemp())
for c in sample:
    shutil.copy(F / f'{P}energy_water_csv' / f'case{c}_energy_water.csv', tmp)
grid = load_grid(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy')
kw = dict(params=EconParams(inter_facility_flowline=False, surface_facility_usd=90e6), facility_ij=(73, 96),
          energy_basis='net', water_basis='produced', npv_end_date='2060-01-01', k_top=5, k_bot=20,
          keep_all_cases=False, verbose=False)
cases = load_case_table(F / f'{P}case_list.csv')
re_npv = evaluate_folder(grid, tmp, case_table=cases[cases.case.isin(sample)], **kw).set_index('case').npv_usd
d = np.max(np.abs(re_npv[sample] - t.loc[sample, 'npv_usd']) / np.abs(t.loc[sample, 'npv_usd']))
check(d < 1e-12, f'NPV of cases {sample} recomputed from the profiles: max rel diff {d:.1e}')
cells = load_fault_cells(G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy', k_range=(2, 22))
ta = ai.set_index('case')
worst, unread = 0.0, []
for c in sample:
    try:   # reads over Z: fail transiently (FACTS); copy to the local disk first
        r = area_integral_case_row(F / f'case{c}.sr3', cells, start_date=None, end_date='2060-01-01', k_range=(2, 22),
                                   noise_floor=1e-4, n_retries=3, copy_local_first=True)
    except RuntimeError as e:
        unread.append(c)
        print(f'     case {c}: not read ({e})')
        continue
    worst = max(worst, abs(r['dFST_area_integral_km2'] - ta.at[c, 'dFST_area_integral_km2']))
    print(f"     case {c}: NPV {t.at[c, 'npv_usd'] / 1e6:.3f} MM$ (recomputed {re_npv[c] / 1e6:.3f}); "
          f"I {ta.at[c, 'dFST_area_integral_km2']:.6f} km2 (from sr3 {r['dFST_area_integral_km2']:.6f})")
check(worst < 2e-9, f'I_dFST of {len(sample) - len(unread)} sample cases recomputed from the sr3: max abs diff {worst:.1e} km2')
if unread:
    print(f'note: sr3 not readable over Z: this time (transient): {unread}')
shutil.rmtree(tmp, ignore_errors=True)

print('\n[4 for the assembly]')
fst = F / f'{P}dFST_summary.csv'
print(f"     FST summary (post3 delta FST, for max_FST): {'present' if fst.exists() else 'MISSING'}")

print('\nRESULT: ' + ('no problems' if not problems else f'{len(problems)} problem(s):\n  ' + '\n  '.join(problems)))
