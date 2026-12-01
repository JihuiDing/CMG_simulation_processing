"""Read-only check of the ordered_real_list batch (pre3_generate_sim_files_Vienna_GA.ipynb, 2026-11-02 21:53),
before submitting it on Sherlock.
1. qc_verify_dat_files.py with this batch's inputs: case list = S01-S04 x 100 sampled sets, every dat file = template
   with the case-list values, property files of one realization per case, wells in active cells, reference block.
2. qc_verify_sim_include_files.py with this batch's inputs: data_properties/ = pre_properties/ (byte-identical), grid
   include files, null/pinch-out vs the realizations, well perforations.
3. Batch-specific: the sampled file equals GA_params_all_sampled_params_seed5253.csv (checked 2026-11-02); set i is
   realization 741+i (ordered pairing); the 11 fixed values; the layouts are those of params3; every include path
   of every dat file resolves from the batch folder; floored porosity (no active cell below 1e-3) in the copies;
   template v8 as params3 (dat files differ from params3 only in the placeholder values); the sbatch array.
Usage (Anaconda python): python check_ordered_real_list.py"""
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

G = root / '01_data' / 'geothermal_Vienna'
S = G / 'processed' / 'pre_sim_dat_files'
P = 'ordered_real_list'
B = S / f'{P}_dat_files'
sampled = G / 'processed' / 'pre_parameter_sampling' / f'{P}_sampled_params_seed5253.csv'
layouts = G / 'raw' / 'pre_well_layouts' / 'DGSA_select_params_to_simulate.csv'
template = G / 'raw' / 'pre_dat_file_templates' / 'JD_geothermal_base_model_v8.dat'
problems = []


def check(ok, msg):
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok:
        problems.append(msg)


print('=' * 30, '1 qc_verify_dat_files')
qd.name_prefix, qd.dat_folder, qd.case_list_path = P, B, B / f'0_{P}_case_list.csv'
qd.template_path, qd.layout_path, qd.sampled_path = template, layouts, sampled
qd.property_folder = S / 'data_properties'          # the files the runs read
qd.main(here)

print('\n' + '=' * 30, '2 qc_verify_sim_include_files')
qi.case_list_path = B / f'0_{P}_case_list.csv'
qi.property_folder = G / 'processed' / 'pre_properties'
qi.property_copy_folder = S / 'data_properties'
qi.reference_root = S / 'data_gridfiles'              # md5 against itself only (other copies checked 2026-10-09/11)
qi.main(here)

print('\n' + '=' * 30, '3 batch-specific')
cl = pd.read_csv(B / f'0_{P}_case_list.csv')
s = pd.read_csv(sampled)
ga = pd.read_csv(G / 'processed' / 'pre_parameter_sampling' / 'GA_params_all_sampled_params_seed5253.csv')
check(list(s.columns) == list(ga.columns) and s.equals(ga), f'{sampled.name} = GA_params_all_sampled_params_seed5253.csv (checked 2026-11-02)')
real = cl.PORO_file.str.extract(r'JD_GEOTHERMAL_(\d+)_PORO')[0].astype(int)
check((real == 741 + cl.param_id).all(), 'parameter set i on realization 741+i in every layout (742-841, in order)')
check((cl.groupby('layout_id').param_id.apply(list) == pd.Series([list(range(1, 101))] * 4, index=['S01', 'S02', 'S03', 'S04'])).all()
      and (cl.case == (cl.layout_id.str[1:].astype(int) - 1) * 100 + cl.param_id).all(),
      'cases 1-100 S01, 101-200 S02, 201-300 S03, 301-400 S04, parameter sets 1-100 in each')
fixed = {'KVKH': 0.1, 'PRES_init_kPa': 24500, 'FTM0': 0.1, 'FTM1': 0.1, 'HCAP_res_J/m3-C': 2.71e6,
         'THCOND_res_J/m-day-C': 2.652e5, 'E_kPa': 32.5e6, 'SH_MPa/km': -8.68, 'Sh_MPa/km': -5.25,
         'Sv_MPa/km': -13.09, 'SH_azi_deg': 160}
check(all(np.allclose(cl[k], v, rtol=1e-12) for k, v in fixed.items()), 'fixed values as in the GA notebook (SH_azi 160)')
check(cl['PR'].between(0.2, 0.4).all() and cl['THEXPCOEF_1/C'].between(6e-6, 1.1e-5).all() and cl.groupby('layout_id').PR.nunique().eq(100).all(),
      f"PR {cl.PR.min():.4f}-{cl.PR.max():.4f}, THEXPCOEF {cl['THEXPCOEF_1/C'].min():.3e}-{cl['THEXPCOEF_1/C'].max():.3e}")
p3 = pd.read_csv(S / 'DGSA_select_params3_dat_files' / '0_DGSA_select_params3_case_list.csv')
wells = [c for c in cl.columns if re.match(r'^(INJ|PRO)\d_[IJ]$', c)]
check(cl.drop_duplicates('layout_id')[['layout_id'] + wells].reset_index(drop=True)
      .equals(p3.drop_duplicates('layout_id')[['layout_id'] + wells].reset_index(drop=True)), 'well layouts S01-S04 = params3')

inc = re.compile(r"\*include\s+'([^']+)'", re.I)
unresolved, per_case = set(), set()
for c in cl.case:
    paths = inc.findall((B / f'case{c}.dat').read_text())
    per_case.add(len(paths))
    unresolved |= {p for p in paths if not (B / p).is_file()}
check(not unresolved and per_case == {8}, f'every include of the 400 dat files resolves from the batch folder (8 per file); missing: {sorted(unresolved)}')

low = {}
for f in sorted(cl.PORO_file.unique()):
    v = qd.read_cmg_array(S / 'data_properties' / f)
    if ((v > 0) & (v < 1e-3)).any():
        low[f] = int(((v > 0) & (v < 1e-3)).sum())
check(not low, f'porosity floor in data_properties: no active cell below 1e-3 in the 100 PORO files {low if low else ""}')

# dat files vs params3: same template, so the same text once the placeholder values are removed
regex, names = qd.template_regex(template.read_text())
a = (B / 'case1.dat').read_text()
b = (S / 'DGSA_select_params3_dat_files' / 'case1.dat').read_text()
check(regex.fullmatch(b) is not None, 'params3 case1.dat also matches template v8 (same template as params3)')

sb = (B / '0_submit_parallel_command.sbatch').read_text()
arr = re.search(r'#SBATCH --array=(\d+)-(\d+)%(\d+)', sb)
check(arr is not None and (int(arr[1]), int(arr[2])) == (1, 400), f'sbatch array {arr[1]}-{arr[2]} (throttle %{arr[3]}) = cases 1-{len(cl)}')
print(f"note: sbatch comment for the post1 check names --prefix {re.search(r'--prefix (\S+)', sb)[1]}")

print('\nRESULT (part 3): ' + ('no problems' if not problems else f'{len(problems)} problem(s):\n  ' + '\n  '.join(problems)))
