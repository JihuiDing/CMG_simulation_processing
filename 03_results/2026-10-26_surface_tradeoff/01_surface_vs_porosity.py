import sys, numpy as np, pandas as pd
sys.path.insert(0, 'Z:/jding/GitHub_Oak/CMG_simulation_processing/02_code/src')
from pre_CMG_format_decompress import CMG_format_decompress
D = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/'
OUT = 'D:/Users/jihuid/AppData/Local/Temp/10/claude/z--jding-GitHub-Oak-CMG-simulation-processing/07fae324-7113-4ac3-a7a9-eae588fa6b56/scratchpad/surface/'

# Irap classic grid
toks = open(D + 'raw/from_Petrel/261026_porosity_trend_map/261026_surface_JD_Output').read().split()
ny, dx, dy = int(toks[1]), float(toks[2]), float(toks[3])
xmin, xmax, ymin, ymax = map(float, toks[4:8])
nx, rot, x0, y0 = int(toks[8]), float(toks[9]), float(toks[10]), float(toks[11])
vals = np.array(toks[19:], float)
print('irap header', ny, nx, dx, dy, xmin, xmax, ymin, ymax, rot, 'n values', vals.size, nx * ny)
Z = vals.reshape(ny, nx)  # row = y (south to north), x fastest
Z[Z >= 9999900] = np.nan
sx = xmin + dx * np.arange(nx); sy = ymin + dy * np.arange(ny)
print('surface defined', np.isfinite(Z).sum(), 'of', Z.size, 'min/max', np.nanmin(Z), np.nanmax(Z))
print('percentiles', np.nanpercentile(Z, [1, 10, 50, 90, 99]))

coor = np.load(D + 'processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy')
ni, nj, nk, _ = coor.shape
X, Y, Zc, fid = coor[..., 0], coor[..., 1], coor[..., 2], coor[..., 3]
print('grid x', X.min(), X.max(), 'y', Y.min(), Y.max(), 'z', Zc.min(), Zc.max())
print('cell x step', np.diff(X[:, 0, 10]).mean(), 'y step', np.diff(Y[0, :, 10]).mean())
print('fault ids', np.unique(fid))
# does the surface cover the grid?
from scipy.interpolate import RegularGridInterpolator
f = RegularGridInterpolator((sy, sx), Z, bounds_error=False, fill_value=np.nan)
S = f(np.stack([Y[:, :, 10].ravel(), X[:, :, 10].ravel()], 1)).reshape(ni, nj)
print('surface at grid cells: defined', np.isfinite(S).sum(), 'of', S.size)
np.save(OUT + 'surface_on_grid.npy', S)

# mean porosity of 20 realizations, per layer and map
import glob
files = sorted(glob.glob(D + 'processed/pre_properties/*_PORO.dat'))[:20]
P = np.stack([CMG_format_decompress(fp).reshape(nk, nj, ni).transpose(2, 1, 0) for fp in files])
print('poro shape', P.shape, 'layer means', np.round(P.mean(axis=(0, 1, 2)), 4))
np.save(OUT + 'poro_mean20.npy', P.mean(0))
# correlate the surface with the column-mean reservoir porosity
res = P[..., 1:22].mean(axis=3)  # layers 2-22
for name, arr in [('mean poro layers 2-22 (ens mean)', res.mean(0))]:
    m = np.isfinite(S) & (arr > 0.002)
    print(name, 'corr with surface', np.corrcoef(S[m], arr[m])[0, 1], 'n', m.sum())
# per layer correlation
for k in range(nk):
    a = P[..., k].mean(0); m = np.isfinite(S) & (a > 0.002)
    if m.sum() > 100:
        print(f'k{k+1:2d} corr {np.corrcoef(S[m], a[m])[0,1]:+.2f}  poro mean {a[m].mean():.3f}  n {m.sum()}')
