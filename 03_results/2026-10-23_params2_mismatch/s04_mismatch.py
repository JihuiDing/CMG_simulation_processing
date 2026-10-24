"""Why do S04 cases of DGSA_select_params2 have injection/production mismatch? Well limits and rates."""
import sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path
D = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params2_dat_files')
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
s = pd.read_csv(D / '0_DGSA_select_params2_sim_check_summary.csv'); cl = pd.read_csv(D / '0_DGSA_select_params2_case_list.csv')
s['n'] = s.case.str[4:].astype(int); s = s.merge(cl[['case', 'layout_id', 'param_id']].rename(columns={'case': 'n'}), on='n')
rows = []
for _, r in s[s.layout_id == 'S04'].iterrows():
    for attempt in range(4):
        try:
            with h5py.File(D / f'case{r.n}.sr3', 'r') as f:
                w = f['TimeSeries/WELLS']; var = [v.decode().strip() for v in w['Variables'][()]]
                names = [o.decode().strip() for o in w['Origins'][()]]; d = w['Data'][()]
                days = f['General/MasterTimeTable'][()]['Offset in days'][w['Timesteps'][()]]
            break
        except Exception:
            time.sleep(2)
    else:
        continue
    m = days > 365; dt = np.diff(days, prepend=0)[m]
    bhp = d[m, var.index('BHP'), :]; q = d[m, var.index('WATRATSC'), :]
    pro = [names.index(x) for x in ('PRO1', 'PRO2', 'PRO3')]; inj = [names.index(x) for x in ('INJ1', 'INJ2', 'INJ3')]
    frac = lambda cond: (dt[:, None] * cond).sum(0) / dt.sum()
    row = dict(case=r.n, param_id=r.param_id, mismatch_pct=r.mismatch_pct, finished=r.finished_normally)
    for k, wn in zip(pro, ('PRO1', 'PRO2', 'PRO3')):
        row[f'{wn}_at_min'] = frac(bhp[:, [k]] <= 2001)[0]
        row[f'{wn}_q_mean'] = np.average(np.abs(q[:, k]), weights=dt)
    for k, wn in zip(inj, ('INJ1', 'INJ2', 'INJ3')):
        row[f'{wn}_at_max'] = frac(bhp[:, [k]] >= 32100)[0]
        row[f'{wn}_q_mean'] = np.average(q[:, k], weights=dt)
    row['q_inj_total'] = sum(row[f'INJ{i}_q_mean'] for i in (1, 2, 3)); row['q_pro_total'] = sum(row[f'PRO{i}_q_mean'] for i in (1, 2, 3))
    row['n_pro_at_min_90'] = sum(row[f'PRO{i}_at_min'] > 0.9 for i in (1, 2, 3))
    row['n_inj_at_max_90'] = sum(row[f'INJ{i}_at_max'] > 0.9 for i in (1, 2, 3))
    row['max_well_rate'] = max([row[f'PRO{i}_q_mean'] for i in (1, 2, 3)] + [row[f'INJ{i}_q_mean'] for i in (1, 2, 3)])
    rows.append(row)
t = pd.DataFrame(rows); t.to_csv(out / 's04_wells.csv', index=False)
t['group'] = np.where(t.mismatch_pct > 5, 'mismatch>5%', 'ok')
pd.set_option('display.width', 220)
print(t.groupby('group')[['mismatch_pct', 'q_inj_total', 'q_pro_total', 'max_well_rate', 'n_pro_at_min_90', 'n_inj_at_max_90',
                          'PRO1_at_min', 'PRO2_at_min', 'PRO3_at_min', 'INJ1_at_max', 'INJ2_at_max', 'INJ3_at_max']].median().round(2).T.to_string())
print('\ncases', t.groupby('group').size().to_dict())
mm = t[t.group == 'mismatch>5%']
print('mismatch cases: injection > production in', (mm.q_inj_total > mm.q_pro_total).sum(), 'of', len(mm))
print('mismatch cases with any well mean rate > 7,200 m3/d:', (mm.max_well_rate > 7200).sum(), '; > 5,000:', (mm.max_well_rate > 5000).sum())
print('all S04 cases with any well mean rate > 7,200 m3/d:', (t.max_well_rate > 7200).sum(), 'of', len(t))
