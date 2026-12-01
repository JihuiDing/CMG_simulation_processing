import sys, numpy as np, h5py
a, b = sys.argv[1], sys.argv[2]
fa, fb = h5py.File(a, 'r'), h5py.File(b, 'r')
def walk(g, out, prefix=''):
    for k, v in g.items():
        p = prefix + '/' + k
        if isinstance(v, h5py.Dataset): out[p] = v
        else: walk(v, out, p)
da, db = {}, {}
walk(fa, da); walk(fb, db)
print('datasets local %d, sherlock %d, common %d' % (len(da), len(db), len(set(da) & set(db))))
print('only local:', sorted(set(da) - set(db))[:10]); print('only sherlock:', sorted(set(db) - set(da))[:10])
worst = {}
for p in sorted(set(da) & set(db)):
    x, y = da[p], db[p]
    if x.dtype.kind not in 'fiu' or y.dtype.kind not in 'fiu': continue
    if x.shape != y.shape: print('shape differs', p, x.shape, y.shape); continue
    x = x[()].astype(float); y = y[()].astype(float)
    if x.size == 0: continue
    scale = max(np.nanmax(np.abs(y)), 1e-30)
    rel = np.nanmax(np.abs(x - y)) / scale
    top = p.split('/')[1] + ('/' + p.split('/')[2] if p.startswith('/SpatialProperties') and len(p.split('/')) > 3 else '')
    if rel > worst.get(top, (-1, ''))[0]: worst[top] = (rel, p)
for k, (r, p) in sorted(worst.items(), key=lambda t: -t[1][0])[:25]:
    print('%-40s max rel diff %.3e  (%s)' % (k, r, p))
# well time series
for p in sorted(da):
    if 'TimeSeries' in p and 'WELLS' in p and da[p].dtype.kind == 'f' and p in db:
        x, y = da[p][()], db[p][()]
        print('wells series', p, x.shape, 'max rel diff %.3e' % (np.nanmax(np.abs(x - y)) / max(np.nanmax(np.abs(y)), 1e-30)))
        break
