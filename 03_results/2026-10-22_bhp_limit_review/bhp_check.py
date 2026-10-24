"""Are the BHP limits (injectors max 30 MPa, producers min 10 MPa) reasonable?"""
import sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files'
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
cl = pd.read_csv(D / '0_DGSA_select_params_case_list.csv')
g = np.load(repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy')
NI, NJ, NK = 139, 248, 23
pg = 9.55     # kPa/m, hydrostatic gradient fitted to the sr3 initial pressure (03_results/2026-10-22_dgsa_initial_pressure)
med = cl[['PRES_init_kPa', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_MPa/km']].abs().median()
lo = cl[['PRES_init_kPa', 'Sh_MPa/km']].abs().min(); hi = cl[['PRES_init_kPa', 'Sh_MPa/km']].abs().max()

# 1. per well: depth of the BHP reference (top perforation, layer 5), initial pressure, total Shmin, Sv
rows = []
for lay, r in cl.drop_duplicates('layout_id').set_index('layout_id').iterrows():
    for w in ['INJ1', 'INJ2', 'INJ3', 'PRO1', 'PRO2', 'PRO3']:
        i, j = int(r[f'{w}_I']), int(r[f'{w}_J'])
        z = g[i - 1, j - 1, 4, 2]
        p0 = med.PRES_init_kPa + pg * (z - 2497.17)
        shmin = med['Sh_MPa/km'] * z + p0          # effective gradient x depth + pore pressure = total
        shmin_lo = lo['Sh_MPa/km'] * z + (lo.PRES_init_kPa + pg * (z - 2497.17))
        rows.append(dict(layout=lay, well=w, i=i, j=j, z_top_perf_m=z, p_init_MPa=p0 / 1e3,
                         Shmin_total_MPa=shmin / 1e3, Shmin_total_low_MPa=shmin_lo / 1e3,
                         Sv_total_MPa=(med['Sv_MPa/km'] * z + p0) / 1e3))
w = pd.DataFrame(rows)
w['inj_overpressure_at_30MPa'] = 30 - w.p_init_MPa
w['margin_30MPa_to_Shmin'] = w.Shmin_total_MPa - 30
w['prod_drawdown_at_10MPa'] = w.p_init_MPa - 10
w['fluid_level_depth_m_at_10MPa'] = w.z_top_perf_m - 10e3 / pg      # static water column above the BHP point
w.to_csv(out / 'well_pressures.csv', index=False)
pd.set_option('display.width', 220)
print(w.round(1).to_string(index=False))

# 2. how often the limits bind (800 cases, from the well time series)
s = pd.read_csv(repo / '03_results/2026-10-21_dgsa_failed_cases/all_800_cases_well_summary.csv')
print('\ntime-weighted share at the limit (after year 1), mean over cases, and cases with all 3 wells > 90 % at the limit:')
print(s.groupby('layout_id').agg(inj_at_30MPa=('frac_inj_at_max', 'mean'), cases_all_inj_at_30=('n_inj_at_max', lambda x: (x == 3).sum()),
      pro_at_10MPa=('frac_pro_at_min', 'mean'), cases_any_pro_at_10=('n_pro_at_min', lambda x: (x >= 1).sum()),
      q_inj_end_median=('q_inj_end', 'median'), q_inj_end_p90=('q_inj_end', lambda x: x.quantile(0.9))).round(2).to_string())

# 3. stress state at the injectors at 2060 vs 2030 (cooling), 6 cases S01/S03
picks = [cl.loc[(cl.layout_id == lay) & (cl.param_id == p), 'case'].item() for lay in ('S01', 'S03') for p in (2, 57, 120)]
rows = []
for case in picks:
    r = cl.loc[cl.case == case].iloc[0]
    for attempt in range(4):
        try:
            with h5py.File(D / f'case{case}.sr3', 'r') as f:
                sp = f['SpatialProperties']; times = sorted(k for k in sp if k.isdigit())
                ip = sp['000000/GRID/IPSTCS'][()].astype(int) - 1
                def full(t, name):
                    a = np.full(NI * NJ * NK, np.nan); a[ip] = sp[t][name][()]; return a.reshape(NK, NJ, NI)
                vals = {t: (full(t, 'STRESMNP'), full(t, 'PRES'), full(t, 'TEMP')) for t in (times[0], times[-1])}
            break
        except Exception:
            time.sleep(3)
    for wname in ('INJ1', 'INJ2', 'INJ3'):
        i, j = int(r[f'{wname}_I']), int(r[f'{wname}_J'])
        (s0, p0, t0), (s1, p1, t1) = vals[times[0]], vals[times[-1]]
        col = (slice(4, 20), j - 1, i - 1)
        rows.append(dict(case=case, layout=r.layout_id, well=wname, T0_C=np.nanmean(t0[col]) - 273.15 if np.nanmean(t0[col]) > 200 else np.nanmean(t0[col]),
                         T2060_C=np.nanmin(t1[col]) - 273.15 if np.nanmin(t1[col]) > 200 else np.nanmin(t1[col]),
                         smin_eff_2030_MPa=np.nanmin(s0[col]) / 1e3, smin_eff_2060_MPa=np.nanmin(s1[col]) / 1e3,
                         p2060_max_MPa=np.nanmax(p1[col]) / 1e3))
st = pd.DataFrame(rows); st.to_csv(out / 'injector_stress_cooling.csv', index=False)
print('\nminimum effective principal stress in the injector columns (layers 5-20), 2030 and 2060:')
print(st.round(2).to_string(index=False))
