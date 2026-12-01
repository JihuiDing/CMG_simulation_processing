"""V4: damage zones on both faults, wider and stronger on fault1 (the longer fault): trend = -(0.03 exp(-d1/1500) + 0.015 exp(-d0/700)),
plus the small-scale residual of the original surface; mean and std of the defined nodes restored to the original.
Written as Irap classic points (x y z, z = -surface, same nodes and order as raw .../261026_surface_JD_Output2), the format that
imports back into Petrel (see notes.txt there; uncheck "negate z" on import). The grid-format variants V1-V4 were removed on 2026-10-27."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
sys.path.insert(0, 'Z:/jding/GitHub_Oak/CMG_simulation_processing/03_results/2026-10-26_surface_tradeoff')
D = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
OUT = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/03_results/2026-10-26_surface_tradeoff/'
UNDEF = 9999900.0

def read_irap(path):
    lines = open(path).read().split('\n'); hdr = lines[:4]; toks = ' '.join(lines[4:]).split()
    ny = int(hdr[0].split()[1]); nx = int(hdr[2].split()[0])
    xmin, _, ymin, _ = map(float, hdr[1].split()); dx, dy = map(float, hdr[0].split()[2:4])
    Z = np.array(toks, float).reshape(ny, nx); Z[Z >= UNDEF] = np.nan
    return hdr, Z, xmin + dx * np.arange(nx), ymin + dy * np.arange(ny)

def write_irap(path, hdr, Z):
    v = np.where(np.isfinite(Z), Z, UNDEF).ravel()
    body = '\n'.join(' '.join(f'{x:.6f}' for x in v[i:i + 6]) for i in range(0, v.size, 6))
    open(path, 'w', newline='\n').write('\n'.join(hdr) + '\n' + body + '\n')

hdr, Z, sx, sy = read_irap(D + 'raw/from_Petrel/261026_porosity_trend_map/261026_surface_JD_Output')
coor = np.load(D + 'processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy'); k = 9
X, Y, fid = coor[:, :, k, 0], coor[:, :, k, 1], coor[:, :, k, 3]
SX, SY = np.meshgrid(sx, sy); q = np.c_[SX.ravel(), SY.ravel()]
d0 = cKDTree(np.c_[X[fid == 0], Y[fid == 0]]).query(q)[0].reshape(SX.shape)
d1 = cKDTree(np.c_[X[fid == 1], Y[fid == 1]]).query(q)[0].reshape(SX.shape)
m = np.isfinite(Z); mu, sd = Z[m].mean(), Z[m].std()
Zf = Z.copy(); Zf[~m] = mu; resid = Z - gaussian_filter(Zf, 20)
amp1, L1, amp0, L0 = 0.03, 1500.0, 0.015, 700.0
V4 = resid - (amp1 * np.exp(-d1 / L1) + amp0 * np.exp(-d0 / L0))
V4 = (V4 - V4[m].mean()) / V4[m].std() * sd + mu; V4[~m] = np.nan
pts = np.loadtxt(D + 'raw/from_Petrel/261026_porosity_trend_map/261026_surface_JD_Output2')
ix = np.rint((pts[:, 0] - sx[0]) / 50).astype(int); iy = np.rint((pts[:, 1] - sy[0]) / 50).astype(int)
jy, jx = np.where(m)
assert (jx == ix).all() and (jy == iy).all() and np.abs(pts[:, 2] + Z[iy, ix]).max() == 0, 'point export is not the defined nodes in y-outer, x-inner order with z = -surface'
with open(OUT + '261026_surface_V4_asymmetric_damage_zones_points', 'w', newline=chr(10)) as f:
    f.writelines(f'{x:.6f} {y:.6f} {z:.6f}' + chr(10) for x, y, z in zip(sx[ix], sy[iy], -V4[iy, ix]))
bands = [(0, 300), (300, 600), (600, 1000), (1000, 2000), (2000, 5000)]
for name, S in [('original', Z), ('V4', V4)]:
    print(f"{name}: mean {S[m].mean():.4f} std {S[m].std():.4f} corr(phi, d1) {np.corrcoef(-S[m], d1[m])[0,1]:+.2f} corr(phi, d0) {np.corrcoef(-S[m], d0[m])[0,1]:+.2f}")
    print('  phi by dist to fault1:', ' '.join(f'{lo}-{hi}:{-S[m & (d1 >= lo) & (d1 < hi)].mean():.3f}' for lo, hi in bands))
    print('  phi by dist to fault0:', ' '.join(f'{lo}-{hi}:{-S[m & (d0 >= lo) & (d0 < hi)].mean():.3f}' for lo, hi in bands))
# peak of each zone: mean phi within 300 m of each fault, and the centre between them
c = m & (d0 > 1000) & (d1 > 1000); print(f'V4 phi: fault1 zone {-V4[m & (d1 < 300)].mean():.3f}, fault0 zone {-V4[m & (d0 < 300)].mean():.3f}, >1 km from both {-V4[c].mean():.3f}')
lay = pd.read_csv(D + 'raw/pre_well_layouts/DGSA_select_params_to_simulate.csv')
fig, ax = plt.subplots(1, 2, figsize=(10, 9), sharex=True, sharey=True)
vmin, vmax = -np.nanpercentile(Z, 99.5), -np.nanpercentile(Z, 0.5)
for a, S, t in zip(ax, [Z, V4], ['original', 'V4: damage zones, fault1 0.03/1500 m, fault0 0.015/700 m']):
    pc = a.pcolormesh(sx, sy, -S, shading='nearest', cmap='viridis', vmin=vmin, vmax=vmax)
    a.scatter(X[fid == 0], Y[fid == 0], s=1, c='red'); a.scatter(X[fid == 1], Y[fid == 1], s=1, c='orange')
    for _, r in lay.iterrows():
        for w in ['inj1', 'inj2', 'inj3', 'pro1', 'pro2', 'pro3']:
            i, j = int(r[f'{w}_i']) - 1, int(r[f'{w}_j']) - 1
            a.plot(X[i, j], Y[i, j], {'S01': 'o', 'S02': 's', 'S03': '^', 'S04': 'D'}[r.layout_id], color='blue' if w.startswith('inj') else 'black', ms=5, mfc='none' if w.startswith('pro') else None)
    a.set_title(t, fontsize=10); a.set_aspect('equal')
plt.colorbar(pc, ax=ax, shrink=0.5, label='porosity trend (-surface)'); plt.savefig(OUT + 'surface_V4.png', dpi=100, bbox_inches='tight')
