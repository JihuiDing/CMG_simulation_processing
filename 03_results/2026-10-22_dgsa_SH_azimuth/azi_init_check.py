"""Does SH_azi change the initial state (pressure, porosity) through the geomechanical initialization?"""
import sys, time
import h5py, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, rankdata
sys.path.insert(0, 'Z:/jding/GitHub_Oak/CMG_simulation_processing/02_code/src')
from pre_CMG_format_decompress import CMG_format_decompress

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
D = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files'
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
t = pd.read_csv(D / '0_DGSA_select_params_DGSA_params_responses.csv')
cl = pd.read_csv(D / '0_DGSA_select_params_case_list.csv')
NI, NJ, NK = 139, 248, 23
coor = np.load(repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor&fault&dip.npy')
z = np.transpose(coor[..., 2], (2, 1, 0))          # (k, j, i) depth of cell centres
inj = [(49, 78), (54, 87), (56, 71)]
res_k = slice(4, 20)

# 30 parameter sets spanning SH_azi, layout S03 (cases 401-600)
pick = t.sort_values('SH_azi_deg').param_id.iloc[np.linspace(0, len(t) - 1, 30).astype(int)].tolist()
rows = []
for pid in pick:
    case = int(cl.loc[(cl.param_id == pid) & (cl.layout_id == 'S03'), 'case'].item())
    pfile = cl.loc[cl.case == case, 'PORO_file'].item()
    poro_in = np.asarray(CMG_format_decompress(D.parent / 'data_properties' / pfile), float).reshape(NK, NJ, NI)
    for attempt in range(4):
        try:
            with h5py.File(D / f'case{case}.sr3', 'r') as f:
                g = f['SpatialProperties/000000']; ip = g['GRID/IPSTCS'][()].astype(int) - 1
                def full(name):
                    a = np.full(NI * NJ * NK, np.nan); a[ip] = g[name][()]; return a.reshape(NK, NJ, NI)
                pres, poros, smean = full('PRES'), full('POROS'), (full('STRESMXP') + full('STRESINT') + full('STRESMNP')) / 3
                w = f['TimeSeries/WELLS']; var = [v.decode().strip() for v in w['Variables'][()]]
                names = [o.decode().strip() for o in w['Origins'][()]]; data = w['Data'][()]
            break
        except Exception:
            time.sleep(3)
    p = t.loc[t.param_id == pid].iloc[0]
    m = ~np.isnan(pres); m[:4] = False; m[20:] = False
    # hydrostatic expectation: fit p = a + b z over the reservoir; a at 2497 m vs PRES_init
    b, a = np.polyfit(z[m], pres[m], 1)
    ratio = poros[m] / np.where(poro_in[m] > 0, poro_in[m], np.nan)
    rows.append(dict(param_id=pid, case=case, SH_azi=p.SH_azi_deg, PRES_init=p.PRES_init_kPa, P_mean=p.P_mean,
                     p_at_2497=a + b * 2497.17, grad_kPa_m=b, p_resid_rms=np.sqrt(np.mean((pres[m] - (a + b * z[m])) ** 2)),
                     poros_over_input_median=np.nanmedian(ratio), poros_over_input_p05=np.nanpercentile(ratio, 5),
                     poros_over_input_p95=np.nanpercentile(ratio, 95),
                     mean_stress_res_MPa=np.nanmean(smean[m]) / 1e3,
                     p_inj_top=np.nanmean([np.nanmin(pres[res_k, j - 1, i - 1]) for i, j in inj]),
                     q_inj_mean=data[1:, var.index('WATRATSC'), [names.index(f'INJ{k}') for k in (1, 2, 3)]].sum(axis=1).mean(),
                     npv=p.npv_MMusd_LS03, energy=p.energy_PJ_LS03))
r = pd.DataFrame(rows); r.to_csv(out / 'initial_state_vs_SH_azi.csv', index=False)
pd.set_option('display.width', 200)
print(r.round(4).to_string(index=False))
print('\nSpearman with SH_azi over these 30 sets:')
for c in ['p_at_2497', 'p_resid_rms', 'poros_over_input_median', 'mean_stress_res_MPa', 'p_inj_top', 'q_inj_mean', 'npv', 'energy']:
    print(f"  {c:<26} rho = {spearmanr(r.SH_azi, r[c])[0]:+.2f}")
print(f"\np_at_2497 - PRES_init: mean {np.mean(r.p_at_2497 - r.PRES_init):+.1f} kPa, std {np.std(r.p_at_2497 - r.PRES_init):.1f}; "
      f"spearman(SH_azi, p_at_2497 - PRES_init) = {spearmanr(r.SH_azi, r.p_at_2497 - r.PRES_init)[0]:+.2f}")
print(f"POROS/input: median over sets {r.poros_over_input_median.median():.4f}, range of medians {r.poros_over_input_median.min():.4f}-{r.poros_over_input_median.max():.4f}")
