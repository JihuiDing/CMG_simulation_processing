# Run from 01_data/geothermal_Vienna (Anaconda python): gen018 layout make-up, earlier layouts it contains, and the
# closest two wells of each new layout. Output: layouts_gen018.log
import numpy as np, pandas as pd, glob
ga = pd.read_csv('raw/to_simulate/to_simulate_run01_stage3_gen018.csv')
print(ga.shape, 'layouts', ga.layout_id.nunique(), ga.layout_id.min(), ga.layout_id.max(), 'sets', ga.param_set_id.nunique())
print('cases per layout', ga.groupby('layout_id').size().value_counts().to_dict())
prev = pd.concat([pd.read_csv(p) for p in sorted(glob.glob('raw/to_simulate/to_simulate_run01_stage*_gen*.csv')) if 'gen018' not in p])
old = sorted(set(ga.layout_id) & set(prev.layout_id)); new = sorted(set(ga.layout_id) - set(prev.layout_id))
print('earlier layouts', old, 'new', len(new), new[:1], new[-1:])
s100 = set(pd.read_csv('raw/to_simulate/to_simulate_run01_stage3_gen014.csv').param_set_id)
print('sets = the 100 stage3 sets:', set(ga.param_set_id) == s100)
X = np.load('processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy', mmap_mode='r')
xy = np.asarray(X[..., :2]).mean(axis=2)
W = ['INJ1', 'INJ2', 'INJ3', 'PRO1', 'PRO2', 'PRO3']; L = ga.drop_duplicates('layout_id').set_index('layout_id')
res = []
for k, r in L.loc[new].iterrows():
    p = np.array([xy[int(r[f'{w}_I']) - 1, int(r[f'{w}_J']) - 1] for w in W])
    D = np.linalg.norm(p[:, None] - p[None], axis=2); np.fill_diagonal(D, np.inf); i, j = np.unravel_index(D.argmin(), D.shape)
    res.append((round(float(D.min()), 1), k, W[i], W[j]))
print('closest wells of the new layouts (3 smallest):', sorted(res)[:3])
