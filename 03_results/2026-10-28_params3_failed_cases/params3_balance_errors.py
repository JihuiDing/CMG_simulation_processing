"""Cumulative material-balance errors (water, energy) of all DGSA_select_params3 runs from the end of the .out files,
joined with the run statistics (timesteps, cuts), I_dFST and NPV. Read-only; writes params3_balance_errors.csv and
prints how I and NPV relate to the balance error and to the cuts within each layout (Spearman).
Usage (Anaconda python): python params3_balance_errors.py
"""
import re  # noqa: F401 (kept for the slurm-log parse below)
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
F = root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_sim_dat_files' / 'DGSA_select_params3_dat_files'
P = '0_DGSA_select_params3_'
TAIL = 200_000   # bytes; the final material balance table is near the end of the .out


def balance(case):
    return balance_path(F / f'case{case}.out') | {'case': case}


def balance_path(p):
    with open(p, 'rb') as f:
        f.seek(max(0, p.stat().st_size - TAIL))
        text = f.read().decode(errors='ignore')
    blocks = text.split('CUMULATIVE MATERIAL BALANCE STATISTICS')
    if len(blocks) < 2:
        return {}
    tab = blocks[-1]
    out = {}
    for key, name in (('WATER', 'water'), ('Energy', 'energy')):
        line = next((l for l in tab.splitlines() if l.strip().startswith(key)), None)
        if line is None:
            continue
        vals = []
        for tok in line.split(')', 1)[1].split():      # after 'WATER (gmol)' / 'Energy (J )'
            try:
                vals.append(float(tok))
            except ValueError:
                pass
        if len(vals) < 6:
            continue
        # columns: initial, current, net reactions, net inj/prod, [net heat lost], error, % error
        out[f'{name}_initial'] = vals[0]; out[f'{name}_current'] = vals[1]; out[f'{name}_net_injprod'] = vals[3]
        out[f'{name}_error'] = vals[-2]; out[f'{name}_error_pct'] = vals[-1]
    return out


if __name__ == '__main__':
    stats = pd.read_csv(Path(__file__).with_name('params3_run_stats.csv'))
    with Pool(8) as pool:
        rows = pool.map(balance, stats.case.tolist())
    b = pd.DataFrame(rows)
    ai = pd.read_csv(F / f'{P}dFST_area_integral_summary.csv')[['case', 'dFST_area_integral_km2', 'fault1_dFST_area_integral_km2']]
    npv = pd.read_csv(F / f'{P}npv_summary.csv')[['case', 'npv_usd']]
    # the 12 floored runs: stats of the rerun from the current slurm logs
    for c in (16, 86, 193, 216, 286, 393, 416, 486, 593, 616, 686, 793):
        log = next(F.glob(f'slurm-*_{c}.out'))
        m = re.search(r'Timesteps:\s+(\d+)\s+Newton Cycles:\s+(\d+)\s+Cuts:\s+(\d+)', log.read_text(errors='ignore'))
        stats.loc[stats.case == c, ['timesteps', 'newton', 'cuts']] = [int(x) for x in m.groups()]
    d = stats[['case', 'layout_id', 'param_id', 'real', 'timesteps', 'newton', 'cuts', 'P_mean']].merge(b, on='case').merge(ai, on='case').merge(npv, on='case')
    d['energy_cooling_J'] = d.energy_initial - d.energy_current          # energy lost by the reservoir
    d['energy_error_over_cooling'] = d.energy_error / d.energy_cooling_J
    d.to_csv(Path(__file__).with_name('params3_balance_errors.csv'), index=False)
    print(f'{len(d)} runs; energy error (J): median {d.energy_error.median():.2e}, 5-95 % {d.energy_error.quantile(.05):.2e} .. {d.energy_error.quantile(.95):.2e}, '
          f'max {d.energy_error.max():.2e}; in % of the energy in place: median {d.energy_error_pct.median():.3f}, max {d.energy_error_pct.max():.3f}')
    print(f'energy error / energy removed from the reservoir (initial - current): median {d.energy_error_over_cooling.median():.2f}, '
          f'5-95 % {d.energy_error_over_cooling.quantile(.05):.2f} .. {d.energy_error_over_cooling.quantile(.95):.2f}')
    print(f'water error (gmol): median {d.water_error.median():.2e}, max {d.water_error.max():.2e}; % median {d.water_error_pct.median():.4f}, max {d.water_error_pct.max():.4f}')
    print(f'cuts: {(d.cuts > 0).sum()} runs with cuts, max {d.cuts.max():.0f}; timesteps {d.timesteps.min():.0f}-{d.timesteps.max():.0f}')
    print('\nSpearman within layout (n = 200 each):')
    for L, g in d.groupby('layout_id'):
        r = lambda a, b: g[a].corr(g[b], method='spearman')
        print(f'  {L}: I vs energy_error {r("dFST_area_integral_km2", "energy_error"):+.2f}, I vs cuts {r("dFST_area_integral_km2", "cuts"):+.2f}, '
              f'I vs timesteps {r("dFST_area_integral_km2", "timesteps"):+.2f}, I vs P_mean {r("dFST_area_integral_km2", "P_mean"):+.2f}; '
              f'NPV vs energy_error {r("npv_usd", "energy_error"):+.2f}; energy_error vs P_mean {r("energy_error", "P_mean"):+.2f}; '
              f'I median {g.dFST_area_integral_km2.median():.4f}')
    # the energy error is proportional to the net extraction: regress it on -net_injprod, use the residual as the
    # run-specific part, and place the 12 floored runs and the 6 replaced runs (0_finished_runs_*) on it
    x = -d.energy_net_injprod.to_numpy(); y = d.energy_error.to_numpy()
    slope, icpt = np.polyfit(x, y, 1)
    d['energy_error_resid'] = y - (slope * x + icpt)
    r2 = 1 - (d.energy_error_resid ** 2).sum() / ((y - y.mean()) ** 2).sum()
    print(f'\nenergy_error = {slope:.3f} x (net extracted energy) + {icpt:.2e} J, R2 {r2:.3f}; residual std {d.energy_error_resid.std():.2e} J, '
          f'5-95 % {d.energy_error_resid.quantile(.05):.2e} .. {d.energy_error_resid.quantile(.95):.2e}')
    print('Spearman within layout: I vs energy_error_resid, NPV vs energy_error_resid')
    for L, g in d.groupby('layout_id'):
        print(f'  {L}: {g.dFST_area_integral_km2.corr(g.energy_error_resid, method="spearman"):+.2f}, {g.npv_usd.corr(g.energy_error_resid, method="spearman"):+.2f}')
    d.to_csv(Path(__file__).with_name('params3_balance_errors.csv'), index=False)
    replaced = {193: '0_finished_runs_poro0', 216: '0_finished_runs_poro0', 286: '0_finished_runs_poro0', 393: '0_finished_runs_poro0',
                593: '0_finished_runs_poro0', 793: '0_finished_runs_PORO_floor1e-07'}
    old_rows = []
    for c, sub in replaced.items():
        o = balance_path(F / sub / f'case{c}.out'); o['case'] = c
        log = next((F / sub).glob(f'slurm-*_{c}.out'))
        m = re.search(r'Timesteps:\s+(\d+)\s+Newton Cycles:\s+(\d+)\s+Cuts:\s+(\d+)', log.read_text(errors='ignore'))
        o['timesteps'], o['newton'], o['cuts'] = (int(v) for v in m.groups())
        o['run'] = sub.replace('0_finished_runs_', '')
        old_rows.append(o)
    old = pd.DataFrame(old_rows)
    old['energy_cooling_J'] = old.energy_initial - old.energy_current
    old['energy_error_resid'] = old.energy_error - (slope * -old.energy_net_injprod + icpt)
    cols = ['case', 'run', 'timesteps', 'cuts', 'energy_net_injprod', 'energy_cooling_J', 'energy_error', 'energy_error_resid']
    new = d[d.case.isin(replaced)].assign(run='floor1e-3')[cols]
    print('\nreplaced runs vs the floored reruns (energy in J; resid = error minus the batch trend; resid std of the batch above):')
    print(pd.concat([old[cols], new]).sort_values(['case', 'run']).to_string(index=False, float_format=lambda v: f'{v:.4g}'))
    print(f'  residual z-score of case 216: poro0 {old.loc[old.case == 216, "energy_error_resid"].iloc[0] / d.energy_error_resid.std():+.2f}, '
          f'floor {new.loc[new.case == 216, "energy_error_resid"].iloc[0] / d.energy_error_resid.std():+.2f}')
    print('\nset 16 (realization 557) in the four layouts, floored runs:')
    print(d[d.param_id == 16][['case', 'layout_id', 'timesteps', 'cuts', 'energy_error', 'energy_error_resid', 'energy_cooling_J', 'dFST_area_integral_km2', 'npv_usd']]
          .to_string(index=False, float_format=lambda v: f'{v:.4g}'))
