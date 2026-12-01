"""Read-only check of the processed results of a GA batch (simulated on Sherlock; post1 check, post2 NPV, post3
area-integrated dFST on Sherlock, post4 sim_results). Generic version of
03_results/2026-11-04_GA_gen000_results_check/check_GA_gen000_results.py: batch name as argument, case count from the
GA's to_simulate csv, sample = the 5 cases of the first layout, the last case and every case simulated more than once.
Nothing in the batch folder is written; recomputations go to a scratch folder: the optional second argument, by default
<system temp>/check_GA_results/<batch name> (%TEMP% on Windows). Its files are not needed after the check.
1. Simulations: slurm logs, .out/sr3 check summary, sr3 sizes and md5 list vs the summary
2. Energy/water profiles: one per case, 2030-2060 on 1 January, cumulative non-decreasing; sample re-extracted from the sr3
3. NPV summary: case-list columns, every case valued over 30 years; whole summary recomputed from the profiles with the
   settings of post2 Step 0; CAPEX/well length the same within a layout
4. Area-integral summary: case-list columns, settings (layers 2-22, noise floor 1e-4, 2030-01-01 -> 2060-01-01),
   fault areas, sum and max over the faults; sample recomputed from the sr3
5. sim_results: every value against the summaries, layout keys from the case list, row order; recomputed with the
   current post_assemble_sim_results (byte-identical file); case_id/realization against the GA csv; layouts not in the
   sim_results of an earlier generation; post-job slurm logs
   (gen007 copy, stage1: earlier batches of every stage; re-evaluated earlier layouts allowed, with the same key, well
   length and CAPEX as before and only realizations not simulated before for them)
   (gen012 copy: a normal run whose only FATAL is the license grace-period warning passes; such cases are sampled)
Usage (Anaconda python): python check_GA_results.py GA_run01_stage3_gen018 [scratch folder]"""
import hashlib  # noqa: F401
import re
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
root = here.parents[1]
sys.path.insert(0, str(root / '02_code' / 'src'))
from extract_energy_water_from_sr3 import extract_case_checked  # noqa: E402
from post_assemble_sim_results import assemble_sim_results  # noqa: E402
from post_calculate_npv import EconParams, evaluate_folder, load_grid  # noqa: E402
from post_delta_cfs import load_fault_cells  # noqa: E402
from post_delta_fst import area_integral_case_row  # noqa: E402

P = sys.argv[1]
scratch = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(tempfile.gettempdir()) / 'check_GA_results' / P
scratch.mkdir(parents=True, exist_ok=True)
print(f'scratch folder (recomputed files): {scratch}')
G = root / '01_data' / 'geothermal_Vienna'
B = G / 'processed' / 'pre_sim_dat_files' / f'{P}_dat_files'
coor = G / 'processed' / 'post_coor_fault' / 'JD_geothermal_coor_faultid_dip_area.npy'
ga_csv = G / 'raw' / 'to_simulate' / f"to_simulate_{P.removeprefix('GA_')}.csv"
ga = pd.read_csv(ga_csv)
problems = []
WELLS = [f'{w}{n}_{a}' for w in ('INJ', 'PRO') for n in (1, 2, 3) for a in ('I', 'J')]


def check(ok, msg):
    print(('ok   ' if ok else 'FAIL ') + msg, flush=True)
    if not ok:
        problems.append(msg)


cl = pd.read_csv(B / f'0_{P}_case_list.csv')
n = len(cl)
names = {p.name for p in B.iterdir()}

print('=' * 30, '1 simulations')
check(n == len(ga) and (cl.case == range(1, n + 1)).all(), f'case list: {n} cases, case = 1..{n}')
for ext in ('dat', 'out', 'sr3'):
    miss = [c for c in cl.case if f'case{c}.{ext}' not in names]
    check(not miss, f'case<N>.{ext} for every case (missing {miss})')
logs = {}
for nm in names:
    m = re.fullmatch(r'slurm-(\d+)_(\d+)\.out', nm)
    if m:
        logs.setdefault(int(m[2]), []).append((int(m[1]), nm))
# gen012 copy (2026-11-18): a license-server outage made CMG print, in runs that then ended normally, the grace-period
# warning "FATAL ERROR (from LICENSING) Unable to contact license server for 15 minutes ... will be terminated" (written
# after "Normal Termination" by output buffering). Such a log passes when that warning is its only FATAL block; those
# cases are listed and added to the sample.
LIC_WARN = re.compile(r'=+ stars FATAL ERROR \(from LICENSING\) =+\s+Unable to contact license server for 15 minutes')
last_ok, multi, lic_warn = [], {}, []
for c in cl.case:
    runs = sorted(logs.get(c, []))
    if len(runs) > 1:
        multi[c] = [j for j, _ in runs]
    text = (B / runs[-1][1]).read_text(errors='replace') if runs else ''
    n_warn = len(LIC_WARN.findall(text))
    if n_warn:
        lic_warn.append(c)
    last_ok.append('Normal Termination' in text and 'Abnormal Termination' not in text
                   and text.count('FATAL') == n_warn)
SAMPLE = sorted(set(cl.case[cl.layout_id == cl.layout_id.iloc[0]]) | {n} | set(multi) | set(lic_warn))
print(f'sample cases: {SAMPLE}')
check(all(last_ok), f'last slurm log of every case ends in Normal Termination ({sum(last_ok)}/{n}); '
      f'cases with several runs: {multi}')
print(f'     normal runs with only the license grace-period warning: {lic_warn}')
s = pd.read_csv(B / f'0_{P}_sim_check_summary.csv')
check(list(s.case) == [f'case{c}' for c in cl.case], 'check summary: one row per case, in case order')
check((s.use_case == 'y').all() and (s.finished_normally == 'y').all() and s.readable.all()
      and (s.last_grid_date == '2060-01-01').all() and (s.end_date == '2060-01-01').all() and s.nul_mib_blocks.isna().all(),
      f'every case usable: finished normally, sr3 readable, no NUL blocks, runs and grid output to 2060-01-01; '
      f'injection/production mismatch max {s.mismatch_pct.max():.2f}%')
size = {c: (B / f'{c}.sr3').stat().st_size for c in s.case}
check(all(size[c] == b for c, b in zip(s.case, s.n_bytes)),
      f'sr3 file sizes on disk = checked sizes ({min(size.values())}-{max(size.values())} bytes)')
md5 = dict(reversed(ln.split(None, 1)) for ln in (B / f'0_{P}_sr3_md5_list.txt').read_text().split('\n')
           if ln.strip() and not ln.startswith('#'))
md5 = {k.strip(): v.strip() for k, v in md5.items()}
check(len(md5) == n and all(md5.get(f'{c}.sr3') == m for c, m in zip(s.case, s.md5)), f'md5 list: {len(md5)} entries = check summary')

print('\n' + '=' * 30, '2 energy/water profiles')
EW = B / f'0_{P}_energy_water_csv'
years = [f'{y}-01-01' for y in range(2030, 2061)]
bad, net = [], {}
for c in cl.case:
    p = EW / f'case{c}_energy_water.csv'
    if not p.exists():
        bad.append(f'case{c} missing')
        continue
    d = pd.read_csv(p)
    if list(d.iloc[:, 0]) != years or (d.iloc[:, 1:].diff().iloc[1:] < -1e-9).any().any():
        bad.append(f'case{c}')
    net[c] = d['pro_energy_PJ'].iloc[-1] - d['inj_energy_PJ'].iloc[-1]
check(not bad, f'{n - len(bad)}/{n} profiles: 31 rows 2030-01-01 .. 2060-01-01, cumulative columns non-decreasing {bad[:5]}')
check(all(v > 0 for v in net.values()), f'net thermal energy > 0 in every case ({min(net.values()):.2f}-{max(net.values()):.2f} PJ)')
diff = []
for c in SAMPLE:
    out = scratch / 'energy_water' / f'case{c}_energy_water.csv'
    try:
        extract_case_checked(B / f'case{c}.sr3', out, basis='surface')
    except ValueError as err:
        # gen017 copy (2026-11-25): an SMB read of intact case100.sr3 gave a constant time axis; re-extract from a
        # local copy whose md5 equals the md5 list
        print(f'     case{c}: read over Z: failed ({str(err)[:80]}...); re-extracted from an md5-verified local copy')
        loc = scratch / 'sr3_local' / f'case{c}.sr3'
        loc.parent.mkdir(exist_ok=True)
        loc.write_bytes((B / f'case{c}.sr3').read_bytes())
        assert hashlib.md5(loc.read_bytes()).hexdigest() == md5[f'case{c}.sr3'], f'case{c}: local copy md5 differs'
        extract_case_checked(loc, out, basis='surface')
        loc.unlink()
    a, b = pd.read_csv(out), pd.read_csv(EW / f'case{c}_energy_water.csv')
    if not (list(a.columns) == list(b.columns) and a.iloc[:, 0].equals(b.iloc[:, 0])
            and np.allclose(a.iloc[:, 1:], b.iloc[:, 1:], rtol=1e-12, atol=0)):
        diff.append(c)
check(not diff, f'profiles of cases {SAMPLE} re-extracted from the sr3 = the files (differ: {diff})')

print('\n' + '=' * 30, '3 NPV summary')
npv = pd.read_csv(B / f'0_{P}_npv_summary.csv')
check(list(npv.columns[:len(cl.columns)]) == list(cl.columns) and
      all(npv[c].astype(str).equals(cl[c].astype(str)) if cl[c].dtype == object else np.allclose(npv[c], cl[c], rtol=1e-12)
          for c in cl.columns), 'every case-list column carried unchanged, same rows and order')
check(npv.npv_usd.notna().all() and (npv.n_years == 30).all() and npv.npv_note.isna().all(),
      f'every case has an NPV over 30 years, no note; NPV {npv.npv_usd.min() / 1e6:.1f} .. {npv.npv_usd.max() / 1e6:.1f} MM$, '
      f'{(npv.npv_usd > 0).sum()} positive')
check((npv.facility_ij == '73-96').all() and (npv.capex_facility_fixed_usd == 90e6).all() and (npv.flowline_length_m == 0).all()
      and (npv.capex_flowline_usd == 0).all() and (npv.n_wells == 6).all(),
      'settings: facility (73, 96), fixed facility 90 MM$, no flowline, 6 wells')
check(np.allclose(npv.net_energy_PJ, [net[c] for c in npv.case], rtol=1e-9), 'net_energy_PJ = produced - injected energy of the profile at 2060')
per = npv.groupby('layout_id')[['total_well_length_m', 'capex_wells_usd', 'capex_total_usd']].nunique()
check((per == 1).all().all(), f'well length and CAPEX the same for the 5 cases of each layout '
      f'(length {npv.total_well_length_m.min():.0f}-{npv.total_well_length_m.max():.0f} m)')
grid = load_grid(coor)
re_npv = evaluate_folder(grid, EW, case_table=cl, params=EconParams(inter_facility_flowline=False, surface_facility_usd=90e6),
                         facility_ij=(73, 96), energy_basis='net', water_basis='produced', npv_end_date='2060-01-01',
                         k_top=5, k_bot=20, skip_cases={}, out_csv=scratch / 'npv_summary.csv', keep_all_cases=True)
re_npv = pd.read_csv(scratch / 'npv_summary.csv')
same_cols = list(re_npv.columns) == list(npv.columns)
num = [c for c in npv.columns if pd.api.types.is_numeric_dtype(npv[c])]
txt = [c for c in npv.columns if c not in num]
dn = [c for c in num if not np.allclose(re_npv[c], npv[c], rtol=1e-12, atol=0, equal_nan=True)]
dt = [c for c in txt if not re_npv[c].fillna('').astype(str).equals(npv[c].fillna('').astype(str))]
check(same_cols and not dn and not dt, f'NPV summary recomputed from the profiles with the post2 settings = the file '
      f'({len(npv.columns)} columns; differ: {dn + dt})')

print('\n' + '=' * 30, '4 area-integral summary')
ai = pd.read_csv(B / f'0_{P}_dFST_area_integral_summary.csv')
check(list(ai.columns[:len(cl.columns)]) == list(cl.columns) and
      all(ai[c].astype(str).equals(cl[c].astype(str)) if cl[c].dtype == object else np.allclose(ai[c], cl[c], rtol=1e-12)
          for c in cl.columns), 'every case-list column carried unchanged, same rows and order')
check(ai.dFST_area_integral_km2.notna().all() and ai.dfst_ai_note.isna().all() and (ai.k_range == '2-22').all()
      and (ai.noise_floor == 1e-4).all() and (ai.start_date == '2030-01-01').all() and (ai.end_date_used == '2060-01-01').all(),
      'every case has a value, no note; layers 2-22, noise floor 1e-4, 2030-01-01 -> 2060-01-01 (as DGSA_select_params2/3)')
check(np.allclose(ai.fault0_fault_area_km2, 2.861, atol=5e-4) and np.allclose(ai.fault1_fault_area_km2, 4.425, atol=5e-4)
      and (ai.fault0_n_cells + ai.fault0_n_inactive_cells == 5838).all() and (ai.fault1_n_cells + ai.fault1_n_inactive_cells == 9156).all()
      and (ai[['fault0_n_inactive_cells', 'fault1_n_inactive_cells']] == ai[['fault0_n_inactive_cells', 'fault1_n_inactive_cells']].iloc[0]).all().all(),
      f'fault areas 2.861 / 4.425 km2; of the 5838 / 9156 fault cells in layers 2-22, '
      f'{ai.fault0_n_inactive_cells.iloc[0]} / {ai.fault1_n_inactive_cells.iloc[0]} inactive in every case (as DGSA_select_params2)')
check(np.allclose(ai.dFST_area_integral_km2, ai.fault0_dFST_area_integral_km2 + ai.fault1_dFST_area_integral_km2, rtol=1e-12)
      and np.allclose(ai.max_FST, ai[['fault0_max_FST', 'fault1_max_FST']].max(axis=1), rtol=1e-12),
      'sum over the faults = dFST_area_integral_km2, max over the faults = max_FST')
check((ai.max_FST < 0.6).all() and (ai[['fault0_n_tensile_cells', 'fault1_n_tensile_cells']] == 0).all().all(),
      f'max_FST {ai.max_FST.min():.4f}-{ai.max_FST.max():.4f} < 0.6 in every case (all feasible); no tensile cells')
cells = load_fault_cells(coor, fault_ids=None, k_range=(2, 22))
dif = []
for c in SAMPLE:
    r = area_integral_case_row(B / f'case{c}.sr3', cells, start_date=None, end_date='2060-01-01', k_range=(2, 22),
                               noise_floor=1e-4, n_retries=2, copy_local_first=True)   # md5-verified local copy:
    # random HDF5 reads over the Z: (SMB) mount can fail ('bad local heap signature', gen002 case2) on an intact file
    row = ai.loc[ai.case == c].iloc[0]
    for k, v in r.items():
        w = row[k]
        same = (str(v) == str(w) or (pd.isna(w) and v in ('', None))) if isinstance(v, str) else \
            bool(np.isclose(v, w, rtol=1e-7, atol=0, equal_nan=True))   # the runner writes '%.8g'
        if not same:
            dif.append(f'case{c} {k}: {v} vs {w}')
check(not dif, f'area-integral rows of cases {SAMPLE} recomputed from the sr3 (Sherlock runner defaults) = the file '
      f'to its 8 significant digits ({len(r)} values per case) {dif[:5]}')

print('\n' + '=' * 30, '5 sim_results')
sr = pd.read_csv(B / f'0_{P}_sim_results.csv')
key = cl.apply(lambda r: 'I' + '_'.join(f'{i}-{j}' for i, j in sorted((r[f'INJ{k}_I'], r[f'INJ{k}_J']) for k in (1, 2, 3)))
               + '|P' + '_'.join(f'{i}-{j}' for i, j in sorted((r[f'PRO{k}_I'], r[f'PRO{k}_J']) for k in (1, 2, 3))), axis=1)
check(len(sr) == n and (sr.realization == cl.realization).all() and (sr.layout_key == key).all(),
      'one row per case in case order; realization and layout key (wells sorted per group) from the case list')
check(np.allclose(sr.npv_MMusd, npv.npv_usd / 1e6, rtol=1e-12) and np.allclose(sr.dFST_area_sum_km2, ai.dFST_area_integral_km2, rtol=1e-12)
      and np.allclose(sr.max_FST, ai.max_FST, rtol=1e-12),
      'npv_MMusd = npv_usd / 1e6, dFST_area_sum_km2 = dFST_area_integral_km2, max_FST = max_FST of the area-integral summary')
check(key.groupby(cl.layout_id).nunique().eq(1).all() and cl.groupby(key).layout_id.nunique().eq(1).all(),
      f'one key per layout_id and one layout_id per key ({key.nunique()} layouts)')
check(list(sr.columns[:1]) == ['case_id'] and (sr.case_id == ga.case_id).all() and (sr.realization == ga.realization).all(),
      f'case_id first, case_id and realization = the GA csv {ga_csv.name} row by row: columns {list(sr.columns)}')
check(sr.notna().all().all(), 'no empty cell')
re_sr = assemble_sim_results(cl, npv, ai, None, results=('npv_MMusd', 'dFST_area_sum_km2', 'max_FST'))
re_sr.to_csv(scratch / f'0_{P}_sim_results.csv', index=False)
re_sr = pd.read_csv(scratch / f'0_{P}_sim_results.csv')
check((scratch / f'0_{P}_sim_results.csv').read_bytes() == (B / f'0_{P}_sim_results.csv').read_bytes(),
      f'rerun with the current post_assemble_sim_results: byte-identical to the file (written to {scratch})')
# earlier generations of every stage (gen007 copy, stage1): earlier layouts may be re-evaluated with new parameter sets
gen = int(P.rsplit('gen', 1)[1])
run = P.split('_stage')[0]
prev_sr, prev_npv = [], []
for g in range(gen):
    Bq = [b for b in (G / 'processed' / 'pre_sim_dat_files').glob(f'{run}_stage*_gen{g:03d}_dat_files')
          if (b / f"0_{b.name.removesuffix('_dat_files')}_sim_results.csv").exists()]
    check(len(Bq) == 1, f'gen{g:03d}: one processed batch {[b.name for b in Bq]}')
    Q = Bq[0].name.removesuffix('_dat_files')
    o = pd.read_csv(Bq[0] / f'0_{Q}_sim_results.csv')
    oc = pd.read_csv(Bq[0] / f'0_{Q}_case_list.csv')
    prev_sr.append(o.merge(oc[['case_id', 'layout_id']], on='case_id'))
    prev_npv.append(pd.read_csv(Bq[0] / f'0_{Q}_npv_summary.csv'))
    check(not set(o.case_id) & set(sr.case_id), f'no case_id of {Q} ({len(o)} rows)')
psr = pd.concat(prev_sr, ignore_index=True)
cur = sr.assign(layout_id=cl.layout_id)
old = sorted(set(cur.layout_id) & set(psr.layout_id))
new = sorted(set(cur.layout_id) - set(psr.layout_id))
k_old = psr.drop_duplicates('layout_id').set_index('layout_id').layout_key
k_cur = cur.drop_duplicates('layout_id').set_index('layout_id').layout_key
check(not set(k_cur[new]) & set(psr.layout_key) and (k_cur[old] == k_old[old]).all(),
      f'{len(new)} new layouts with layout keys not used before; {len(old)} re-evaluated layouts with the same key as before')
pairs = set(zip(psr.layout_id, psr.realization))
check(not any((l, r) in pairs for l, r in zip(cur.layout_id, cur.realization)),
      're-evaluated layouts: no realization simulated before for that layout')
pn = pd.concat(prev_npv, ignore_index=True).drop_duplicates('layout_id').set_index('layout_id')
cn = npv.drop_duplicates('layout_id').set_index('layout_id')
cc = ['total_well_length_m', 'capex_wells_usd', 'capex_total_usd']
check(not old or np.allclose(cn.loc[old, cc], pn.loc[old, cc], rtol=1e-12),
      f're-evaluated layouts: well length and CAPEX = their earlier NPV summary ({len(old)} layouts)')
n_all = pd.concat([psr[psr.layout_id.isin(old)], cur[cur.layout_id.isin(old)]]).groupby('layout_id').size()
print(f'     cases per re-evaluated layout over all generations: {n_all.value_counts().to_dict()}')

print('\n' + '=' * 30, '6 post-job logs')
for nm in sorted(x for x in names if x.startswith('slurm-post_run-')):
    t = (B / nm).read_text(errors='replace')
    runner = re.search(r'runner:\s+\S+/(\S+)', t)
    last = [ln for ln in t.splitlines() if ln.strip()][-1]
    print(f'     {nm}: {runner[1] if runner else "?"}: {"ERROR " if "error" in last.lower() or "Traceback" in t else ""}{last.strip()[:110]}')

print('\nRESULT: ' + ('no problems' if not problems else f'{len(problems)} problem(s):\n  ' + '\n  '.join(problems)))
