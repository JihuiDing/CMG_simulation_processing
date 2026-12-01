import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter
D = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
OUT = 'D:/Users/jihuid/AppData/Local/Temp/10/claude/z--jding-GitHub-Oak-CMG-simulation-processing/07fae324-7113-4ac3-a7a9-eae588fa6b56/scratchpad/surface/'
src = D + 'raw/from_Petrel/261026_porosity_trend_map/261026_surface_JD_Output'
UNDEF = 9999900.0

def read_irap(path):
    lines = open(path).read().split('\n')
    hdr = lines[:4]; toks = ' '.join(lines[4:]).split()
    ny = int(hdr[0].split()[1]); nx = int(hdr[2].split()[0])
    xmin, _, ymin, _ = map(float, hdr[1].split()); dx, dy = map(float, hdr[0].split()[2:4])
    Z = np.array(toks, float).reshape(ny, nx); Z[Z >= UNDEF] = np.nan
    return hdr, Z, xmin + dx * np.arange(nx), ymin + dy * np.arange(ny)

def write_irap(path, hdr, Z):
    v = np.where(np.isfinite(Z), Z, UNDEF).ravel()
    body = '\n'.join(' '.join(f'{x:.6f}' for x in v[i:i + 6]) for i in range(0, v.size, 6))
    open(path, 'w', newline='\n').write('\n'.join(hdr) + '\n' + body + '\n')

hdr, Z, sx, sy = read_irap(src)
write_irap(OUT + 'roundtrip', hdr, Z); _, Z2, _, _ = read_irap(OUT + 'roundtrip')
print('round trip max abs diff', np.nanmax(np.abs(Z - Z2)), 'undefined preserved', (np.isnan(Z) == np.isnan(Z2)).all())
orig_lines = open(src).read().split('\n'); rt_lines = open(OUT + 'roundtrip').read().split('\n')
print('format identical to original text:', orig_lines == rt_lines, 'first diff', next(((i, a, b) for i, (a, b) in enumerate(zip(orig_lines, rt_lines)) if a != b), None))

# fault traces (layer 10) and wells, in surface coordinates
coor = np.load(D + 'processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy')
k = 9; X, Y, fid = coor[:, :, k, 0], coor[:, :, k, 1], coor[:, :, k, 3]
SX, SY = np.meshgrid(sx, sy)
d1 = cKDTree(np.c_[X[fid == 1], Y[fid == 1]]).query(np.c_[SX.ravel(), SY.ravel()])[0].reshape(SX.shape)
d0 = cKDTree(np.c_[X[fid == 0], Y[fid == 0]]).query(np.c_[SX.ravel(), SY.ravel()])[0].reshape(SX.shape)
m = np.isfinite(Z); mu, sd = Z[m].mean(), Z[m].std()
print(f'original: mean {mu:.4f} std {sd:.4f} corr(-Z, d1) {np.corrcoef(-Z[m], d1[m])[0,1]:+.2f}  corr(-Z, d0) {np.corrcoef(-Z[m], d0[m])[0,1]:+.2f}')

def stats(name, S):
    print(f'{name}: mean {S[m].mean():.4f} std {S[m].std():.4f} min {S[m].min():.3f} max {S[m].max():.3f} '
          f'corr(-S, d1) {np.corrcoef(-S[m], d1[m])[0,1]:+.2f} corr(-S, d0) {np.corrcoef(-S[m], d0[m])[0,1]:+.2f} | -S by d1 band: ' +
          ' '.join(f'{lo}-{hi}:{-S[m & (d1>=lo) & (d1<hi)].mean():.3f}' for lo, hi in [(0,300),(300,600),(600,1000),(1000,2000),(2000,5000)]))
stats('original', Z)

# V1 halo: damage zone along fault1, mean preserved
L, amp = 600.0, 0.03
V1 = Z - amp * np.exp(-(d1 / L) ** 2); V1 = V1 - (V1[m].mean() - mu); V1[~m] = np.nan
stats('V1 halo (L 600 m, amp 0.03)', V1)
# V2 fault-controlled: smooth regional trend replaced by exp decay from fault1; keep the small-scale residual
Zf = Z.copy(); Zf[~m] = mu; reg = gaussian_filter(Zf, 20); reg[~m] = np.nan   # 20 nodes = 1 km smoothing
resid = Z - reg
trend = -0.05 * np.exp(-d1 / 1500.0)   # more negative (higher porosity) near fault1
V2 = resid + trend; V2 = (V2 - V2[m].mean()) / V2[m].std() * sd + mu; V2[~m] = np.nan
stats('V2 fault1-controlled (L 1500 m) + residual', V2)
# V3: both faults are good rock (damage zones on both), regional removed
trend3 = -0.05 * np.exp(-np.minimum(d0, d1) / 1200.0)
V3 = resid + trend3; V3 = (V3 - V3[m].mean()) / V3[m].std() * sd + mu; V3[~m] = np.nan
stats('V3 both faults controlled (L 1200 m) + residual', V3)
for name, S in [('V1_fault1_halo', V1), ('V2_fault1_controlled', V2), ('V3_both_faults_controlled', V3)]:
    write_irap(OUT + f'261026_surface_{name}', hdr, S)
np.savez(OUT + 'variants.npz', Z=Z, V1=V1, V2=V2, V3=V3, d1=d1, d0=d0, SX=SX, SY=SY)

lay = pd.read_csv(D + 'raw/pre_well_layouts/DGSA_select_params_to_simulate.csv')
fig, ax = plt.subplots(1, 4, figsize=(20, 9), sharex=True, sharey=True)
vmin, vmax = -np.nanpercentile(Z, 99.5), -np.nanpercentile(Z, 0.5)
for a, S, t in zip(ax, [Z, V1, V2, V3], ['original (= -porosity trend)', 'V1: fault1 damage-zone halo', 'V2: porosity decays away from fault1', 'V3: decays away from both faults']):
    pc = a.pcolormesh(sx, sy, -S, shading='nearest', cmap='viridis', vmin=vmin, vmax=vmax)
    a.scatter(X[fid == 0], Y[fid == 0], s=1, c='red'); a.scatter(X[fid == 1], Y[fid == 1], s=1, c='orange')
    for _, r in lay.iterrows():
        for w in ['inj1', 'inj2', 'inj3', 'pro1', 'pro2', 'pro3']:
            i, j = int(r[f'{w}_i']) - 1, int(r[f'{w}_j']) - 1
            a.plot(X[i, j], Y[i, j], {'S01': 'o', 'S02': 's', 'S03': '^', 'S04': 'D'}[r.layout_id], color='blue' if w.startswith('inj') else 'black', ms=5, mfc='none' if w.startswith('pro') else None)
    a.set_title(t, fontsize=10); a.set_aspect('equal')
plt.colorbar(pc, ax=ax, shrink=0.5, label='-surface (porosity trend)'); plt.savefig(OUT + 'surface_variants.png', dpi=100, bbox_inches='tight')
