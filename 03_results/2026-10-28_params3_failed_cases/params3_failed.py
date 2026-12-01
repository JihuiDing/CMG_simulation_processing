"""DGSA_select_params3: the 7 runs that did not finish (16, 86, 416, 486, 616, 686, 793). Run statistics of all 800
cases from the .out summaries (active blocks, time steps, cuts, solver failures, end time), against the active cells
with PORO = 0 of each realization (sub-1e-8 GSG porosity written as 0, 03_results/2026-10-27_real542_641_extraction_check),
plus failure time, last messages and well states of the failed cases. Read-only."""
import io, re, sys
import numpy as np, pandas as pd
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params3_dat_files'
OUT = Path(__file__).parent
CHK = repo / '03_results/2026-10-27_real542_641_extraction_check'
FAILED = [16, 86, 416, 486, 616, 686, 793]

cl = pd.read_csv(D / '0_DGSA_select_params3_case_list.csv')
cl['real'] = cl.PORO_file.str.extract(r'_(\d+)_')[0].astype(int)
summ = pd.read_csv(D / '0_DGSA_select_params3_sim_check_summary.csv'); summ['case'] = summ.case.str[4:].astype(int)
ver = pd.concat([pd.read_csv(CHK / 'verify_542_641.csv'), pd.read_csv(CHK / 'verify_642_741.csv')])
zero = ver.set_index('real').PORO_n_active_le0
lines = (repo / '01_data/geothermal_Vienna/raw/from_Petrel/261027_realization_sampled_parameters.csv').read_text().splitlines()
h = next(i for i, l in enumerate(lines) if l.startswith('Parameter,'))
pet = pd.read_csv(io.StringIO('\n'.join([lines[h]] + [l for l in lines[h + 1:] if l.startswith('JD_')])), keep_default_na=False)
pet['real'] = pet.Parameter.str.extract(r'_(\d+)$')[0].astype(int)
pet['P_mean_pct'] = pet.P_mean.rank(pct=True) * 100

PAT = {'active_blocks': r'Active Blocks:\s+(\d+)', 'timesteps': r'Timesteps:\s+(\d+)', 'newton': r'Newton Cycles:\s+(\d+)',
       'cuts': r'Cuts:\s+(\d+)', 'solver_failures': r'Total Number of Solver Failures:\s+(\d+)',
       'end_day': r'Time at end of simulation:\s+([\d.]+)', 'elapsed_s': r'Elapsed Time:\s+([\d.]+) seconds'}


def stats(case):
    text = (D / f'case{case}.out').read_text(errors='replace')
    tail = next(D.glob(f'slurm-*_{case}.out')).read_text(errors='replace')[-20000:]  # run summary is in the slurm log
    row = {'case': case}
    for k, p in PAT.items():
        m = re.findall(p, tail); row[k] = float(m[-1]) if m else np.nan
    row['n_warnings_zero_poro'] = len(re.findall(r'zero (?:pore volume|porosity)', text, re.I))
    row['fatal'] = 'Too many consecutive timestep cuts' in tail
    return row


with ThreadPoolExecutor(16) as ex:
    st = pd.DataFrame(list(ex.map(stats, cl.case)))
df = cl[['case', 'layout_id', 'param_id', 'real']].merge(st, on='case').merge(summ[['case', 'use_case', 'mismatch_pct']], on='case')
df['zero_poro_cells'] = df.real.map(zero)
df = df.merge(pet[['real', 'P_mean', 'P_mean_pct', 'RESULT(string)']], on='real')
df.to_csv(OUT / 'params3_run_stats.csv', index=False)

print('active blocks by number of PORO = 0 active cells in the realization:')
print(df.groupby('zero_poro_cells').agg(n_cases=('case', 'size'), active_blocks=('active_blocks', lambda s: sorted(s.unique().astype(int).tolist())),
                                        failed=('use_case', lambda s: int((s != 'y').sum()))).to_string())
print('\nnull cells added by STARS (401741 - active blocks) vs PORO = 0 cells, per realization:')
r = df.groupby('real').agg(zero=('zero_poro_cells', 'first'), act=('active_blocks', 'first')); r['nulled'] = 401741 - r.act
print(r[(r.zero > 0) | (r.nulled != 0)].to_string())

print('\nthe 12 tightest realizations (P_mean percentile <= 6): outcome per layout')
t = df[df.P_mean_pct <= 6].pivot_table(index=['real', 'P_mean_pct', 'zero_poro_cells'], columns='layout_id', values='use_case', aggfunc='first')
print(t.to_string())

ok = df[df.use_case == 'y']
print(f"\nfinished runs: time steps median {ok.timesteps.median():.0f}, cuts median {ok.cuts.median():.0f} (max {ok.cuts.max():.0f}), "
      f"solver failures median {ok.solver_failures.median():.0f} (95th pct {ok.solver_failures.quantile(.95):.0f}, max {ok.solver_failures.max():.0f})")
for z, g in df.groupby(df.zero_poro_cells > 0):
    print(f"  realizations with PORO = 0 cells: {z}: {len(g)} cases, {int((g.use_case != 'y').sum())} failed; solver failures of finished runs median {g[g.use_case == 'y'].solver_failures.median():.0f}")

print('\nfailed cases:')
cols = ['case', 'layout_id', 'param_id', 'real', 'zero_poro_cells', 'P_mean_pct', 'RESULT(string)', 'end_day', 'timesteps', 'cuts', 'solver_failures', 'fatal']
f = df[df.case.isin(FAILED)].copy(); f['end_year'] = 2030 + f.end_day / 365.25
print(f[cols + ['end_year']].round(1).to_string(index=False))
print('\nsame parameter sets in all layouts:')
print(df[df.param_id.isin(f.param_id)].pivot_table(index=['param_id', 'real'], columns='layout_id', values='solver_failures', aggfunc='first').to_string())
print(df[df.param_id.isin(f.param_id)].pivot_table(index=['param_id', 'real'], columns='layout_id', values='use_case', aggfunc='first').to_string())

# last messages before the fatal error
for case in FAILED:
    text = (D / f'case{case}.out').read_text(errors='replace')
    i = text.rfind('FATAL ERROR')
    msgs = re.findall(r'\*\*(\w+): ([^\n]+)', text[max(0, i - 6000):i])
    dates = re.findall(r'DATE: (\d{4}:\d{2}:\d{2})', text[max(0, i - 6000):i])
    print(f"\ncase{case}: last date {dates[-1] if dates else '?'}; last messages:", [f'{a}: {b.strip()[:90]}' for a, b in msgs[-4:]])
