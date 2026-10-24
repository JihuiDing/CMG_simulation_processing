"""DGSA_select_params2: the 3 runs that did not finish (317, 601, 746). Failure time, time steps,
material-balance error, well states, siblings in other layouts, realization tightness."""
import io, re, sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params2_dat_files'
cl = pd.read_csv(D / '0_DGSA_select_params2_case_list.csv')
summ = pd.read_csv(D / '0_DGSA_select_params2_sim_check_summary.csv')
props = pd.read_csv(repo / '03_results/2026-10-21_dgsa_failed_cases/realization_property_stats.csv')
lines = (repo / '01_data/geothermal_Vienna/raw/from_Petrel/261020_realization_sampled_parameters.csv').read_text().splitlines()
h = next(i for i, l in enumerate(lines) if l.startswith('Parameter,'))
pet = pd.read_csv(io.StringIO('\n'.join([lines[h]] + [l for l in lines[h + 1:] if l.startswith('JD_')])))
pet['real'] = pet.Parameter.str.extract(r'_(\d+)$')[0].astype(int)
pet['P_mean_pct'] = pet.P_mean.rank(pct=True) * 100
props['perm_pct'] = props.geomean_perm_res.rank(pct=True) * 100

ROW = re.compile(r'^\s*(\d+)\s+([\d.]+)\s+(\d+)\s+(?:\d+\s+)?([\d.]+)\s+(\d{4}/\d{2}/\d{2})\s+.*?(-?[\d.]+e-?\d+)\s+(-?[\d.e+-]+)\s+(-?[\d.e+-]+)\s*$')
for case in (317, 601, 746):
    r = cl.loc[cl.case == case].iloc[0]
    real = int(re.search(r'_(\d+)_', r.PORO_file).group(1))
    print(f"\n######## case{case}: layout {r.layout_id}, param_id {r.param_id}, realization {real}")
    pr = pet.loc[pet.real == real].iloc[0]; pp = props.loc[props.real == real].iloc[0]
    print(f"  P_mean {pr.P_mean:.4f} (percentile {pr.P_mean_pct:.0f}), reservoir geomean perm {pp.geomean_perm_res:.1f} md (pct {pp.perm_pct:.0f}), "
          f"S04-producer perm {pp.S04_PRO_geomean_perm:.1f} md, cells poro<0.01: {int(pp.n_poro_lt_0p01)}")
    cmg = ['KVKH', 'FTM0', 'FTM1', 'E_kPa', 'PR', 'THEXPCOEF_1/C', 'Sv_MPa/km', 'Sh_MPa/km']
    pct = {c: round(float((cl.drop_duplicates('param_id')[c] < r[c]).mean() * 100)) for c in cmg}
    print('  CMG parameter percentiles:', pct)
    # timestep table from the slurm log: last rows before the failure
    log = next(D.glob(f'slurm-*_{case}.out')).read_text(errors='replace').splitlines()
    rows = [m.groups() for m in (ROW.match(l) for l in log) if m]
    if rows:
        last = rows[-6:]
        print('  last time steps (no, dt days, iters, time days, date, matbal, max dP kPa, max dT C):')
        for x in last:
            print('   ', x)
    # well series
    for attempt in range(4):
        try:
            with h5py.File(D / f'case{case}.sr3', 'r') as f:
                w = f['TimeSeries/WELLS']; var = [v.decode().strip() for v in w['Variables'][()]]
                names = [o.decode().strip() for o in w['Origins'][()]]; d = w['Data'][()]
                days = f['General/MasterTimeTable'][()]['Offset in days'][w['Timesteps'][()]]
            break
        except Exception:
            time.sleep(2)
    q = d[-1, var.index('WATRATSC'), :]; b = d[-1, var.index('BHP'), :]
    cum = d[-1, var.index('WATVOLSC'), :]
    I = [names.index(n) for n in ('INJ1', 'INJ2', 'INJ3')]; P = [names.index(n) for n in ('PRO1', 'PRO2', 'PRO3')]
    print(f"  failed at day {days[-1]:.0f} ({2030 + days[-1] / 365.25:.1f}); field rate inj {q[I].sum():.0f} / prod {abs(q[P].sum()):.0f} m3/d; "
          f"cum inj {cum[I].sum() / 1e6:.2f} / prod {abs(cum[P].sum()) / 1e6:.2f} Mm3")
    print('  well BHP at failure:', {n: round(float(b[names.index(n)])) for n in names}, '| rates:', {n: round(float(q[names.index(n)])) for n in names})
    sib = cl.loc[cl.param_id == r.param_id, ['case', 'layout_id']]
    s2 = summ.assign(n=summ.case.str[4:].astype(int)).merge(sib, left_on='n', right_on='case', suffixes=('', '_c'))
    print('  same parameter set in the other layouts:', s2[['layout_id', 'use_case', 'mismatch_pct']].to_dict('records'))
