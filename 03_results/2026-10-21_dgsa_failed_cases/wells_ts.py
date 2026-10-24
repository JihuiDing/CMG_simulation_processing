"""Well time series of the failed DGSA cases vs siblings, from the sr3."""
import sys
import h5py, numpy as np, pandas as pd
from pathlib import Path
d = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files')
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)

def load(case):
    with h5py.File(d / f'{case}.sr3', 'r') as f:
        g = f['TimeSeries/WELLS']
        var = [v.decode().strip() for v in g['Variables'][()]]
        wells = [o.decode().strip() for o in g['Origins'][()]]
        data = g['Data'][()]                      # (nt, nvar, nwell)
        steps = g['Timesteps'][()]
        mtt = f['General/MasterTimeTable'][()]
        days = mtt['Offset in days'][steps]
        dates = mtt['Date'][steps]
        ev = f['General/EventTable'][()]
        events = [(int(e['Timestep']), e['Type'].decode().strip(), e['Message'].decode().strip()) for e in ev]
        gg = f['TimeSeries/GROUPS']
        gvar = [v.decode().strip() for v in gg['Variables'][()]]
        gorg = [o.decode().strip() for o in gg['Origins'][()]]
        gdata = gg['Data'][()]
    return dict(var=var, wells=wells, data=data, days=days, dates=dates, events=events,
                gvar=gvar, gorg=gorg, gdata=gdata, mtt=mtt)

def table(r, varname):
    i = r['var'].index(varname)
    return pd.DataFrame(r['data'][:, i, :], columns=r['wells'], index=np.round(r['days'] / 365.25 + 2030, 2))

cases = ['case601', 'case783', 'case687', 'case602', 'case401', 'case583', 'case487']
rows = []
for c in cases:
    r = load(c)
    bhp, rate, mode = table(r, 'BHP'), table(r, 'WATRATSC'), table(r, 'WELLOPMO')
    cum = table(r, 'WATVOLSC')
    n = len(r['days'])
    dt = np.diff(r['days'])
    inj = cum.iloc[-1][['INJ1', 'INJ2', 'INJ3']].sum(); prod = -cum.iloc[-1][['PRO1', 'PRO2', 'PRO3']].sum()
    print(f"\n######## {c}: {n} steps, last date {r['dates'][-1]:.1f}, last 8 dt (days): {np.round(dt[-8:], 3)}")
    print(f"  cum inj {inj:.3e} m3, cum prod {abs(prod):.3e} m3, mismatch {abs(inj - abs(prod)) / inj * 100:.2f} %")
    print("  events:", *[f"\n    step {s} ({r['dates'][min(s, n - 1)]:.0f}) {t}: {m[:110]}" for s, t, m in r['events']])
    # yearly snapshot: BHP (kPa) and rate (m3/d) per well
    yrs = [2030.0, 2031.0, 2035.0, 2040.0, 2044.0, 2050.0, 2059.9]
    snap = pd.DataFrame({
        **{f'BHP_{w}': [bhp[w].iloc[np.searchsorted(bhp.index.values, y)] if y <= bhp.index[-1] else np.nan for y in yrs] for w in r['wells']},
    }, index=yrs).round(0)
    rt = pd.DataFrame({f'Q_{w}': [rate[w].iloc[np.searchsorted(rate.index.values, y)] if y <= rate.index[-1] else np.nan for y in yrs] for w in r['wells']}, index=yrs).round(0)
    md = pd.DataFrame({f'mode_{w}': [mode[w].iloc[np.searchsorted(mode.index.values, y)] if y <= mode.index[-1] else np.nan for y in yrs] for w in r['wells']}, index=yrs)
    print(snap.to_string()); print(rt.to_string()); print(md.to_string())
    full = pd.concat([bhp.add_prefix('BHP_'), rate.add_prefix('Q_'), mode.add_prefix('mode_'), cum.add_prefix('cum_')], axis=1)
    full.insert(0, 'days', r['days']); full.insert(1, 'date', r['dates'])
    full.to_csv(out / f'{c}_wells.csv')
    rows.append(dict(case=c, n_steps=n, last_date=round(float(r['dates'][-1]), 1), min_dt_last10=float(dt[-10:].min()),
                     cum_inj_m3=inj, cum_prod_m3=abs(prod), min_BHP_prod=float(bhp[['PRO1', 'PRO2', 'PRO3']].min().min()),
                     max_BHP_inj=float(bhp[['INJ1', 'INJ2', 'INJ3']].max().max())))
pd.DataFrame(rows).to_csv(out / 'overview.csv', index=False)
print('\n', pd.DataFrame(rows).to_string())
# last 15 steps of case601 and 783 in detail
for c in ['case601', 'case783']:
    r = load(c)
    bhp, rate = table(r, 'BHP'), table(r, 'WATRATSC')
    print(f"\n#### {c} last 12 steps: BHP (kPa) / rate (m3/d)")
    print(pd.concat([bhp.tail(12).round(0), rate.tail(12).round(0).add_prefix('Q_')], axis=1).to_string())
