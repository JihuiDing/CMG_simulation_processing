"""NPV and I_dFST by layout for params2 and params3 from the stacked DGSA files; writes responses_by_layout.txt.
Best-NPV / lowest-I layout counted over the parameter sets with all four layouts. Usage: python responses_by_layout.py"""
from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parents[2]
S = root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_sim_dat_files'
lines = []
for prefix in ('DGSA_select_params2', 'DGSA_select_params3'):
    F = S / f'{prefix}_dat_files'
    cl = pd.read_csv(F / f'0_{prefix}_case_list.csv').sort_values('case').reset_index(drop=True)
    r = pd.read_csv(F / f'0_{prefix}_DGSA_stacked_responses.csv')
    d = pd.DataFrame({'layout': cl.layout_id, 'set': cl.param_id, 'NPV': r.npv_MMusd, 'I': r.dFST_area_sum_km2}).dropna()
    tab = d.groupby('layout').agg(n=('NPV', 'size'), NPV_mean=('NPV', 'mean'), NPV_median=('NPV', 'median'),
                                  I_mean=('I', 'mean'), I_median=('I', 'median'))
    full = d.groupby('set').filter(lambda g: len(g) == 4)
    best = full.loc[full.groupby('set').NPV.idxmax()].set_index('set').layout
    low = full.loc[full.groupby('set').I.idxmin()].set_index('set').layout
    within = full.groupby('set').apply(lambda g: g.NPV.corr(g.I, method='spearman'), include_groups=False)
    lines += [f'===== {prefix} ({len(d)} runs)',
              tab.round({'NPV_mean': 4, 'NPV_median': 4, 'I_mean': 4, 'I_median': 4}).to_string(),
              f"Spearman(NPV, I) all runs {d.NPV.corr(d.I, method='spearman'):+.2f}",
              f'best-NPV layout per set: {best.value_counts().to_dict()}  lowest-I layout: {low.value_counts().to_dict()}',
              f'sets where the best-NPV layout is also the lowest-I layout: {(best == low).sum()} of {len(best)} '
              f'({(best == low).mean() * 100:.1f} %)',
              f'within-set Spearman(NPV, I) across the 4 layouts: median {within.median():+.2f}']
text = '\n'.join(lines) + '\n'
Path(__file__).with_name('responses_by_layout.txt').write_text(text)
print(text)
