import sys, numpy as np, h5py
fa, fb = h5py.File(sys.argv[1], 'r'), h5py.File(sys.argv[2], 'r')
for grp in ['WELLS', 'LAYERS']:
    va = [s.decode() if isinstance(s, bytes) else str(s) for s in fa['TimeSeries'][grp]['Variables'][()]]
    vb = [s.decode() if isinstance(s, bytes) else str(s) for s in fb['TimeSeries'][grp]['Variables'][()]]
    print(grp, 'only local:', sorted(set(va) - set(vb)), 'only sherlock:', sorted(set(vb) - set(va)))
    xa, xb = fa['TimeSeries'][grp]['Data'][()], fb['TimeSeries'][grp]['Data'][()]
    worst = []
    for n in va:
        if n not in vb: continue
        x, y = xa[:, va.index(n), :], xb[:, vb.index(n), :]
        rel = np.nanmax(np.abs(x - y)) / max(np.nanmax(np.abs(y)), 1e-30)
        worst.append((rel, n))
    worst.sort(reverse=True)
    print(grp, 'common variables %d; largest rel diffs:' % len(worst), ['%s %.1e' % (n, r) for r, n in worst[:5]])
