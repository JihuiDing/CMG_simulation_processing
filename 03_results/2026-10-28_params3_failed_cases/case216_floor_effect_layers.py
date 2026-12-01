"""Case 216, fourth part: layer means of the pressure and temperature change 2030 -> 2060 in the unfloored and the
floored run, and the state of the 18 zero-porosity cells, from the fields saved by case216_floor_effect_wells.py.
Usage: python case216_floor_effect_layers.py <scratch folder>/case216_fields.npz
"""
import sys
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / '02_code' / 'src'))
from pre_CMG_format_decompress import CMG_format_decompress   # noqa: E402

z = np.load(sys.argv[1])
P0, P1, T0, T1 = z['poro0_PRES'], z['floor1e-3_PRES'], z['poro0_TEMP'], z['floor1e-3_TEMP']
act = P0[..., 0] != 0
S = root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_sim_dat_files'
phi = CMG_format_decompress(S / 'data_properties' / 'JD_GEOTHERMAL_557_PORO.dat').reshape(P0.shape[:3], order='F')
low = act & (phi < 1e-3)
print('layer  n_act  n_floored  dT_poro0  dT_floor  dP_poro0  dP_floor  P2060 floor-poro0  T2060 floor-poro0')
for k in range(P0.shape[2]):
    m = act[:, :, k]
    print(f'{k + 1:5d} {m.sum():6d} {low[:, :, k].sum():9d} {(T0[:, :, k, 1] - T0[:, :, k, 0])[m].mean():9.3f} {(T1[:, :, k, 1] - T1[:, :, k, 0])[m].mean():9.3f} '
          f'{(P0[:, :, k, 1] - P0[:, :, k, 0])[m].mean():9.1f} {(P1[:, :, k, 1] - P1[:, :, k, 0])[m].mean():9.1f} {(P1[:, :, k, 1] - P0[:, :, k, 1])[m].mean():12.1f} '
          f'{(T1[:, :, k, 1] - T0[:, :, k, 1])[m].mean():12.3f}')
print(f'field mean T 2030 {T0[..., 0][act].mean():.3f}; 2060 poro0 {T0[..., 1][act].mean():.3f}, floor {T1[..., 1][act].mean():.3f} C')
print(f'field mean P 2030 {P0[..., 0][act].mean():.1f}; 2060 poro0 {P0[..., 1][act].mean():.1f}, floor {P1[..., 1][act].mean():.1f} kPa')
z0 = act & (phi == 0)
ii, jj, kk = np.where(z0)
print(f'{z0.sum()} zero-porosity cells (i, j, k 1-based, first 6): {list(zip(ii[:6] + 1, jj[:6] + 1, kk[:6] + 1))}')
print(f'  P 2030 poro0 {np.round(P0[..., 0][z0][:4])}, floor {np.round(P1[..., 0][z0][:4])}; P 2060 poro0 {np.round(P0[..., 1][z0][:4])}, floor {np.round(P1[..., 1][z0][:4])}')
print(f'  T 2030 = T 2060 in both runs: {np.allclose(T0[..., 0][z0], T0[..., 1][z0], atol=0.2) and np.allclose(T1[..., 0][z0], T1[..., 1][z0], atol=0.2)}')
