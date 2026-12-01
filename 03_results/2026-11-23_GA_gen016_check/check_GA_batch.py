"""Read-only check of a GA batch written by pre3_generate_sim_files_Vienna_GA_to_simulate.ipynb, before submitting it on
Sherlock. Generic version of 03_results/2026-11-03_GA_gen000_check/check_GA_gen000.py (batch name as argument, counts
from the GA csv). The qc outputs go to the folder of this script.
1. qc_verify_dat_files.py with this batch's inputs (layouts = the batch's GA layouts): every dat file = template v8 with
   the case-list values, property files of one realization per case, wells in active cells in every realization,
   reference block. Its check 1 (case list = layouts x every sampled set) does not apply to a GA generation.
2. qc_verify_sim_include_files.py: data_properties/ = pre_properties/, grid include files, null/pinch-out, wells.
3. Batch-specific, independent of the notebook code:
   - case list vs the GA csv: same rows in the same order, every GA column equal, case = 1..n
   - parameters vs GA_params_all_sampled_params_seed5253.csv (by realization), fixed values, stress columns by hand
   - every dat file (CRLF) = the ordered_real_list dat file of the same realization (simulated, checked 2026-11-02/03)
     with the six well cells of the GA case put in the template
   - every include path resolves from the batch folder; porosity floor in the PORO copies used
   - sbatch = the template 02_code/scripts/cmg_submit_parallel_command.sbatch except the array line (1-n%190), LF
   - nothing else in the folder
   - no case_id, layout_id or well set of an earlier generation of the same GA run (raw/to_simulate/)
   (gen007 copy: earlier generations of every stage; re-evaluated earlier layouts allowed, with the same wells and
   only parameter sets not simulated before for them)
Usage (Anaconda python): python check_GA_batch.py GA_run01_stage3_gen016"""
import hashlib
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
root = here.parents[1]
sys.path.insert(0, str(root / '02_code' / 'scripts'))
import qc_verify_dat_files as qd           # noqa: E402
import qc_verify_sim_include_files as qi   # noqa: E402

P = sys.argv[1]                                     # e.g. GA_run01_stage0_gen001
G = root / '01_data' / 'geothermal_Vienna'
S = G / 'processed' / 'pre_sim_dat_files'
B = S / f'{P}_dat_files'
ga_csv = G / 'raw' / 'to_simulate' / f"to_simulate_{P.removeprefix('GA_')}.csv"
sampled = G / 'processed' / 'pre_parameter_sampling' / 'GA_params_all_sampled_params_seed5253.csv'
template = G / 'raw' / 'pre_dat_file_templates' / 'JD_geothermal_base_model_v8.dat'
O = S / 'ordered_real_list_dat_files'
problems = []
WELLS = [f'{w}{n}_{a}' for w in ('INJ', 'PRO') for n in (1, 2, 3) for a in ('I', 'J')]


def check(ok, msg):
    print(('ok   ' if ok else 'FAIL ') + msg, flush=True)
    if not ok:
        problems.append(msg)


cl = pd.read_csv(B / f'0_{P}_case_list.csv')
ga = pd.read_csv(ga_csv)
n, n_lay = len(ga), ga['layout_id'].nunique()
print(f'{P}: GA csv {ga_csv.name} {n} rows, {n_lay} layouts, parameter sets {sorted(ga.param_set_id.unique())}')
lay_path = here / f'{P}_layouts.csv'                # the batch's layouts as a layout file for qc_verify_dat_files
cl.drop_duplicates('layout_id')[['layout_id'] + WELLS].to_csv(lay_path, index=False)

print('=' * 30, '1 qc_verify_dat_files (check 1 not applicable)')
qd.name_prefix, qd.dat_folder, qd.case_list_path = P, B, B / f'0_{P}_case_list.csv'
qd.template_path, qd.layout_path, qd.sampled_path = template, lay_path, sampled
qd.property_folder = S / 'data_properties'
qd.main(here)

print('\n' + '=' * 30, '2 qc_verify_sim_include_files')
qi.case_list_path = B / f'0_{P}_case_list.csv'
qi.property_folder = G / 'processed' / 'pre_properties'
qi.property_copy_folder = S / 'data_properties'
qi.reference_root = S / 'data_gridfiles'
qi.main(here)

print('\n' + '=' * 30, '3 batch-specific')
dv = pd.read_csv(here / 'verify_dat_files.csv')
w = pd.read_csv(here / 'verify_well_locations.csv')
check(dv.ok.all() and len(dv) == len(cl), f'qc 1: {dv.ok.sum()}/{len(cl)} dat files = template + case-list values')
check(w.inside_grid.all() and (w.cells_inactive_any_real == 0).all() and not w.duplicate_column_in_layout.any(),
      f'qc 1: {len(w)} wells inside the grid, no inactive perforated cell in the {cl.realization.nunique()} realizations, '
      f'no shared column; {int((w.fault_cells > 0).sum())} wells with fault cells; min PORO {w.min_poro.min():.4f}')

# case list vs the GA csv
check(len(cl) == n and (cl.case == range(1, len(cl) + 1)).all(), f'{len(cl)} cases, case = 1..{len(cl)}')
same = all((cl[c].astype(str) == ga[c].astype(str)).all() if ga[c].dtype == object else np.allclose(cl[c], ga[c], rtol=1e-12)
           for c in ga.columns)
check(list(cl.columns[1:len(ga.columns) + 1]) == list(ga.columns) and same, 'case list = GA csv (same columns in front, same rows and order, every value)')
check((cl.case_id == cl.layout_id + '_' + cl.param_set_id).all() and cl.case_id.is_unique, 'case_id = <layout_id>_<param_set_id>, unique')
sets = cl.groupby('layout_id').param_set_id.apply(lambda s: tuple(sorted(s)))
check(cl.layout_id.nunique() == n_lay and (cl.groupby('layout_id')[WELLS].nunique() == 1).all().all(),
      f'{n_lay} layouts, one well set each; parameter sets per layout: {sets.value_counts().to_dict()}')
check((cl.PORO_file == cl.realization + '_PORO.dat').all() and (cl.PERMX_file == cl.realization + '_PERMX.dat').all()
      and (cl.TEMP_file == cl.realization + '_TEMP.dat').all(), 'property files = <realization>_PORO/PERMX/TEMP.dat')

# parameters
s = pd.read_csv(sampled).set_index('PORO_file')
cols = [c for c in s.columns if c in cl.columns and pd.api.types.is_numeric_dtype(s[c])]
ref = s.loc[cl.PORO_file, cols].reset_index(drop=True)
d = max(float(np.max(np.abs(cl[c] - ref[c]) / np.maximum(np.abs(ref[c]), 1e-30))) for c in cols)
check(d < 1e-12, f'{len(cols)} parameter and stress columns = {sampled.name} for the realization of each case (max rel diff {d:.1e})')
fixed = {'KVKH': 0.1, 'PRES_init_kPa': 24500, 'FTM0': 0.1, 'FTM1': 0.1, 'HCAP_res_J/m3-C': 2.71e6,
         'THCOND_res_J/m-day-C': 2.652e5, 'E_kPa': 32.5e6, 'SH_MPa/km': -8.68, 'Sh_MPa/km': -5.25,
         'Sv_MPa/km': -13.09, 'SH_azi_deg': 160}
check(all(np.allclose(cl[k], v, rtol=1e-12) for k, v in fixed.items()), 'fixed values as in the GA notebook (SH_azi 160)')
b = np.radians(2 * (160 - 90))
sx = (-8.68 - 5.25) / 2 + (-8.68 + 5.25) / 2 * np.cos(b)
txy = -(-8.68 + 5.25) / 2 * np.sin(b)
zm = (2365.807 + 2383.534) / 2
hand = {'sigma_x_grad': sx, 'tau_xy_grad': txy, 'sigma_x_ref': -sx * zm, 'sigma_z_ref': 13.09 * zm, 'tau_xy_ref': -txy * zm}
check(all(np.allclose(cl[k], v, rtol=1e-5) for k, v in hand.items()), 'stress columns = hand calculation (6 digits): ' +
      ', '.join(f'{k} {v:.6g}' for k, v in hand.items()))

# dat files vs the ordered_real_list dat file of the realization, with the GA wells
tmpl = template.read_text()
ocl = pd.read_csv(O / '0_ordered_real_list_case_list.csv')
o1 = ocl[ocl.layout_id == 'S01'].set_index('PORO_file')
regex, names = qd.template_regex(tmpl)
bad = []
for _, r in cl.iterrows():
    orow = o1.loc[r.PORO_file]
    got = (B / f'case{r.case}.dat').read_text()
    m_o, m_g = regex.fullmatch((O / f'case{orow.case}.dat').read_text()), regex.fullmatch(got)
    if m_o is None or m_g is None:
        bad.append(f'case{r.case}: not the template')
        continue
    exp = [str(r[nm]) if nm in WELLS else v for nm, v in zip(names, m_o.groups())]   # ordered values, GA wells
    if list(m_g.groups()) != exp:
        bad.append(f'case{r.case}')
check(not bad, f'every dat file = ordered_real_list dat of its realization with the GA case wells ({len(cl) - len(bad)}/{len(cl)}) {bad[:5]}')
raw = [(B / f'case{c}.dat').read_bytes() for c in cl.case]
o_raw = (O / 'case1.dat').read_bytes()
crlf = lambda x: x.count(b'\r\n') == x.count(b'\n') and b'\r' not in x.replace(b'\r\n', b'')   # noqa: E731
check(crlf(o_raw) and all(crlf(x) and b'\x00' not in x and x.count(b'\n') == o_raw.count(b'\n') for x in raw),
      f'no NUL; CRLF line endings and {o_raw.count(b"\n")} lines, as the ordered_real_list and gen000 dat files; '
      f'sizes {min(map(len, raw))}-{max(map(len, raw))} bytes')

inc = re.compile(r"\*include\s+'([^']+)'", re.I)
unresolved, per_case = set(), set()
for x in raw:
    paths = inc.findall(x.decode())
    per_case.add(len(paths))
    unresolved |= {p for p in paths if not (B / p).is_file()}
check(not unresolved and per_case == {8}, f'every include of the {len(raw)} dat files resolves from the batch folder (8 per file); missing: {sorted(unresolved)}')
low = {f: int(((v > 0) & (v < 1e-3)).sum()) for f in sorted(cl.PORO_file.unique())
       for v in [qd.read_cmg_array(S / 'data_properties' / f)] if ((v > 0) & (v < 1e-3)).any()}
check(not low, f'porosity floor: no active cell below 1e-3 in the {cl.PORO_file.nunique()} PORO files used {low if low else ""}')

# sbatch
t_sb = (root / '02_code' / 'scripts' / 'cmg_submit_parallel_command.sbatch').read_bytes()
sb = (B / '0_submit_parallel_command.sbatch').read_bytes()
strip = lambda x: re.sub(rb'^(#SBATCH --array=|#   cd \$ROOT/).*$', b'', x, flags=re.M)   # noqa: E731
arr = re.search(rb'^#SBATCH --array=(.*)$', sb, re.M)
cd = re.search(rb'^#   cd \$ROOT/(.*)$', sb, re.M)   # cd line of the submit commands (template since 2026-11-04)
check(strip(sb) == strip(t_sb) and arr[1] == f'1-{n}%190'.encode() and b'\r' not in sb
      and cd is not None and cd[1].decode() == B.relative_to(root).as_posix(),
      f'sbatch = template except --array={arr[1].decode()} (cases 1-{len(cl)}) and '
      f'cd $ROOT/{cd[1].decode() if cd else "(no cd line)"}, LF line endings')
others = sorted(p.name for p in B.iterdir() if not re.fullmatch(r'case\d+\.dat', p.name))
check(others == [f'0_{P}_case_list.csv', '0_submit_parallel_command.sbatch'], f'other files in the folder: {others}')

# earlier generations of the same GA run, every stage (stage1 2026-11-12: re-evaluated stage0 layouts allowed)
gen = re.fullmatch(r'(to_simulate_run\d+)_stage\d+_gen(\d+)\.csv', ga_csv.name)
earlier = [p for p in sorted(ga_csv.parent.glob(f'{gen[1]}_stage*_gen*.csv'))
           if int(re.fullmatch(r'.+_gen(\d+)\.csv', p.name)[1]) < int(gen[2])]
if earlier:
    prev = pd.concat([pd.read_csv(p) for p in earlier], ignore_index=True)
    check(not (set(ga.case_id) & set(prev.case_id)), f'no case_id of {[p.name for p in earlier]} ({len(prev)} rows)')
    pw = prev.drop_duplicates('layout_id').set_index('layout_id')[WELLS]
    gw = ga.drop_duplicates('layout_id').set_index('layout_id')[WELLS]
    old = [k for k in gw.index if k in pw.index]
    new = [k for k in gw.index if k not in pw.index]
    k_prev = set(map(tuple, pw.to_numpy()))
    rep_wells = [k for k in new if tuple(gw.loc[k]) in k_prev]
    check(not rep_wells and (not new or min(new) > pw.index.max()),
          f'{len(new)} new layouts ({min(new) if new else "-"}-{max(new) if new else "-"} after {pw.index.max()}), '
          f'none with the well set of an earlier layout {rep_wells}')
    check(not old or (gw.loc[old] == pw.loc[old]).all().all(),
          f'{len(old)} re-evaluated earlier layouts keep their wells (same 12 well columns as before)')
    done = prev.groupby('layout_id').param_set_id.apply(set)
    overlap = {k: sorted(done[k] & set(ga.param_set_id[ga.layout_id == k])) for k in old}
    check(not any(overlap.values()), 're-evaluated layouts: no parameter set simulated before for that layout '
          f'(earlier sets per layout {sorted({len(done[k]) for k in old})}, now {sorted({int((ga.layout_id == k).sum()) for k in old})})')
    vc = [c for c in ga.columns if c not in WELLS + ['case_id', 'layout_id', 'param_set_id']]
    pv = prev.drop_duplicates('param_set_id').set_index('param_set_id')[vc]
    gv = ga.drop_duplicates('param_set_id').set_index('param_set_id')[vc]
    both = [k for k in gv.index if k in pv.index]
    check((ga.groupby('param_set_id')[vc].nunique() <= 1).all().all()
          and all(gv.loc[k].astype(str).equals(pv.loc[k].astype(str)) for k in both),
          f'one value row per parameter set; the {len(both)} sets used before have the same values and realization')
md5 = hashlib.md5(ga_csv.read_bytes()).hexdigest()
print(f'     GA csv {ga_csv.name}: md5 {md5}, {ga_csv.stat().st_size} bytes')

print('\nRESULT (part 3): ' + ('no problems' if not problems else f'{len(problems)} problem(s):\n  ' + '\n  '.join(problems)))
