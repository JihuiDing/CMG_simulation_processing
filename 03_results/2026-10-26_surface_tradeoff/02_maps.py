import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
OUT = 'D:/Users/jihuid/AppData/Local/Temp/10/claude/z--jding-GitHub-Oak-CMG-simulation-processing/07fae324-7113-4ac3-a7a9-eae588fa6b56/scratchpad/surface/'
coor = np.load(D + 'processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy')
X, Y, fid = coor[..., 0], coor[..., 1], coor[..., 3]
S = np.load(OUT + 'surface_on_grid.npy'); P = np.load(OUT + 'poro_mean20.npy')
lay = pd.read_csv(D + 'raw/pre_well_layouts/DGSA_select_params_to_simulate.csv')
k = 9  # layer 10
xi, yj = X[:, :, k], Y[:, :, k]
# fault trace at layer 10
f0 = fid[:, :, k] == 0; f1 = fid[:, :, k] == 1
print('defined surface fraction', np.isfinite(S).mean(), 'zero-poro fraction in layer 10', (P[:, :, k] < 0.002).mean())
print('is zero-poro region == undefined-surface region?', ((P[:, :, k] < 0.002) == ~np.isfinite(S)).mean())
# where is the undefined region: i,j extents
und = ~np.isfinite(S); print('undefined i range', np.where(und.any(1))[0][[0, -1]], 'j range', np.where(und.any(0))[0][[0, -1]])
print('undefined j fraction by band: j<80', und[:, :80].mean(), '80-170', und[:, 80:170].mean(), '>170', und[:, 170:].mean())
print('undefined i fraction: i<40', und[:40].mean(), '40-100', und[40:100].mean(), '>100', und[100:].mean())
fig, ax = plt.subplots(1, 3, figsize=(16, 9), sharex=True, sharey=True)
for a, Zm, t in [(ax[0], -S, '-surface (co-kriging trend)'), (ax[1], P[:, :, k], 'mean porosity of 20 realizations, layer 10'), (ax[2], P[:, :, k] - P[:, :, k], 'wells and faults')]:
    pc = a.pcolormesh(xi, yj, np.ma.masked_invalid(Zm), shading='auto', cmap='viridis'); plt.colorbar(pc, ax=a, shrink=0.6)
    a.scatter(xi[f0], yj[f0], s=2, c='red', label='fault0'); a.scatter(xi[f1], yj[f1], s=2, c='orange', label='fault1')
    a.set_title(t); a.set_aspect('equal')
mk = {'S01': 'o', 'S02': 's', 'S03': '^', 'S04': 'D'}
for _, r in lay.iterrows():
    for w in ['inj1', 'inj2', 'inj3', 'pro1', 'pro2', 'pro3']:
        i, j = int(r[f'{w}_i']) - 1, int(r[f'{w}_j']) - 1
        for a in ax:
            a.plot(xi[i, j], yj[i, j], mk[r.layout_id], color='blue' if w.startswith('inj') else 'black', ms=7, mfc='none' if w.startswith('pro') else None)
        if r.layout_id in ('S01', 'S03') or w.startswith('pro'):
            ax[2].annotate(f"{r.layout_id[-1]}{w[0].upper()}", (xi[i, j], yj[i, j]), fontsize=7)
        print(r.layout_id, w, 'i,j', i + 1, j + 1, 'surface', np.round(S[i, j], 3), 'poro L10', np.round(P[i, j, k], 3))
ax[0].legend(loc='lower left'); plt.tight_layout(); plt.savefig(OUT + 'surface_maps.png', dpi=110)
# trend along j (south-north) and i (west-east) in the defined area
m = np.isfinite(S)
print('surface mean by j band:', [np.round(np.nanmean(S[:, a:b]), 3) for a, b in [(0, 60), (60, 120), (120, 180), (180, 248)]])
print('surface mean by i band:', [np.round(np.nanmean(S[a:b]), 3) for a, b in [(0, 35), (35, 70), (70, 105), (105, 139)]])
# distance to fault1 vs surface
from scipy.spatial import cKDTree
t1 = cKDTree(np.c_[xi[f1], yj[f1]]); d1, _ = t1.query(np.c_[xi[m], yj[m]])
print('corr(surface, dist to fault1) in defined area', np.corrcoef(S[m], d1)[0, 1])
for lo, hi in [(0, 500), (500, 1000), (1000, 2000), (2000, 4000), (4000, 9000)]:
    b = (d1 >= lo) & (d1 < hi); print(f'dist to fault1 {lo}-{hi} m: mean -surface {-S[m][b].mean():.4f}, mean poro L10 {P[:, :, k][m][b].mean():.4f}, n {b.sum()}')
