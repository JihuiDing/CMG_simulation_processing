"""Per-case well summary from TimeSeries/WELLS of every DGSA sr3 (small reads)."""
import sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path
d = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files')
out = Path(sys.argv[1]); out.parent.mkdir(parents=True, exist_ok=True)
rows = []
t0 = time.time()
for n in range(1, 801):
    p = d / f'case{n}.sr3'
    for attempt in range(3):
        try:
            with h5py.File(p, 'r') as f:
                g = f['TimeSeries/WELLS']
                var = [v.decode().strip() for v in g['Variables'][()]]
                wells = [o.decode().strip() for o in g['Origins'][()]]
                data = g['Data'][()]
                steps = g['Timesteps'][()]
                mtt = f['General/MasterTimeTable'][()]
                days = mtt['Offset in days'][steps]
            break
        except Exception as e:
            err = e; time.sleep(2)
    else:
        rows.append(dict(case=f'case{n}', error=f'{type(err).__name__}: {str(err)[:60]}')); continue
    bhp = data[:, var.index('BHP'), :]; cum = data[-1, var.index('WATVOLSC'), :]; q = data[:, var.index('WATRATSC'), :]
    pro = [wells.index(w) for w in ['PRO1', 'PRO2', 'PRO3']]; inj = [wells.index(w) for w in ['INJ1', 'INJ2', 'INJ3']]
    # fraction of time (after the first year) each producer sits at the 10 MPa minimum / injector at the 30 MPa maximum
    after = days > 365
    w = np.diff(days, prepend=0)[after]
    pro_min = [(w * (bhp[after, i] < 10001)).sum() / w.sum() for i in pro]
    inj_max = [(w * (bhp[after, i] > 29999)).sum() / w.sum() for i in inj]
    cin = cum[inj].sum(); cpr = abs(cum[pro].sum())
    rows.append(dict(case=f'case{n}', n_steps=len(days), last_day=days[-1], finished=bool(days[-1] >= 10956),
                     cum_inj_m3=cin, cum_prod_m3=cpr, mismatch_pct=abs(cin - cpr) / cin * 100 if cin else np.nan,
                     q_prod_end=abs(q[-1, pro]).sum(), q_inj_end=q[-1, inj].sum(),
                     n_pro_at_min=sum(x > 0.9 for x in pro_min), n_inj_at_max=sum(x > 0.9 for x in inj_max),
                     frac_pro_at_min=np.mean(pro_min), frac_inj_at_max=np.mean(inj_max),
                     min_dt_last10=np.diff(days)[-10:].min()))
    if n % 50 == 0:
        print(f'{n} cases, {time.time() - t0:.0f} s', flush=True)
        pd.DataFrame(rows).to_csv(out, index=False)
pd.DataFrame(rows).to_csv(out, index=False)
print('done', len(rows), f'{time.time() - t0:.0f} s')
