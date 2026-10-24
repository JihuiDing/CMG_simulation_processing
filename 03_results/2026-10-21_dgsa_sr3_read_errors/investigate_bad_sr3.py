"""Investigate the 24 unreadable sr3 files of DGSA_select_params (cases 1-400 checked by the user)."""
import hashlib, re, shutil, sys, time
from datetime import datetime
from pathlib import Path
import h5py, numpy as np, pandas as pd

repo = Path('Z:/jding/GitHub_Oak/CMG_simulation_processing')
sys.path.insert(0, str(repo / '02_code/src'))
import post_check_sim_outputs as chk
d = repo / '01_data/geothermal_Vienna/processed/pre_sim_dat_files/DGSA_select_params_dat_files'
scratch = Path(sys.argv[1]); scratch.mkdir(parents=True, exist_ok=True)

summ = pd.read_csv(d / '0_DGSA_select_params_sim_check_summary.csv')
bad = summ[summ.use_case == 'n'].copy()
good = summ[summ.use_case == 'y']
print(f"{len(bad)} bad of {len(summ)}; bad n_bytes {bad.n_bytes.min():.0f}-{bad.n_bytes.max():.0f}, good {good.n_bytes.min():.0f}-{good.n_bytes.max():.0f}")
print("bad .out: finished", bad.finished_normally.value_counts().to_dict(), "end_date", bad.end_date.value_counts().to_dict())
print("bad nul_mib_blocks:", bad.nul_mib_blocks.dropna().unique()[:5], "n_grid_times:", bad.n_grid_times.tolist())

# --- 1. timestamps of sr3 vs .out, slurm log tail
END_RUN = re.compile(r"Date and Time of End of Run\s*:?\s*(.*)")
rows = []
for case in bad.case:
    n = int(case[4:])
    sr3 = d / f'{case}.sr3'; out = d / f'{case}.out'
    slurm = list(d.glob(f'slurm-*_{n}.out'))
    txt = out.read_text(errors='replace')
    m = END_RUN.search(txt)
    stxt = slurm[0].read_text(errors='replace') if slurm else ''
    rows.append(dict(case=case, sr3_mtime=datetime.fromtimestamp(sr3.stat().st_mtime).strftime('%m-%d %H:%M'),
                     out_mtime=datetime.fromtimestamp(out.stat().st_mtime).strftime('%m-%d %H:%M'),
                     end_run=m.group(1).strip()[:30] if m else None,
                     slurm=slurm[0].name if slurm else None,
                     slurm_tail=' | '.join(l.strip() for l in stxt.strip().splitlines()[-3:])[:160]))
ts = pd.DataFrame(rows); print(ts.to_string())
# also for 5 good cases
grows = []
for case in good.case.iloc[[0, 50, 100, 200, 300]]:
    sr3 = d / f'{case}.sr3'; out = d / f'{case}.out'
    grows.append(dict(case=case, sr3_mtime=datetime.fromtimestamp(sr3.stat().st_mtime).strftime('%m-%d %H:%M'),
                      out_mtime=datetime.fromtimestamp(out.stat().st_mtime).strftime('%m-%d %H:%M')))
print("good examples:\n", pd.DataFrame(grows).to_string())

# --- 2. finer zero scan (64 KiB blocks) and HDF5 structure walk on each bad file, read over Z:
BLK = 64 * 1024
def zero_scan(path):
    zeros = []; total = 0
    with open(path, 'rb') as fh:
        i = 0
        while True:
            b = fh.read(BLK)
            if not b: break
            total += 1
            if not any(b): zeros.append(i)
            i += 1
    return zeros, total

def h5_walk(path):
    """Return (n objects visited, first error) when walking every object and reading every dataset."""
    n = 0; err = None
    try:
        with h5py.File(path, 'r') as f:
            def visit(name, obj):
                nonlocal n
                n += 1
                if isinstance(obj, h5py.Dataset):
                    obj[()]
            f.visititems(visit)
    except Exception as e:
        err = f"{type(e).__name__}: {str(e)[:80]}"
    return n, err

def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(8 << 20), b''): h.update(b)
    return h.hexdigest()

res = []
for case in bad.case:
    sr3 = d / f'{case}.sr3'
    zeros, total = zero_scan(sr3)
    n, err = h5_walk(sr3)
    m1 = md5(sr3)
    res.append(dict(case=case, mib=round(sr3.stat().st_size / 2**20, 1), zero64k=len(zeros), of=total,
                    zero_first=zeros[:4], h5_objs=n, h5_err=err, md5_z=m1,
                    md5_in_list=bad.set_index('case').loc[case, 'md5'] == m1))
    print(res[-1])
res = pd.DataFrame(res); res.to_csv(scratch / 'bad_sr3_scan.csv', index=False)

# reference: zero-block count in 3 good files
for case in good.case.iloc[[0, 100, 300]]:
    zeros, total = zero_scan(d / f'{case}.sr3'); n, err = h5_walk(d / f'{case}.sr3')
    print(f"good {case}: {len(zeros)} zero 64k blocks of {total}; h5 walk {n} objects, err {err}")

# --- 3. local copy (md5-verified) of 3 bad files and re-read
for case in bad.case.iloc[:3]:
    src = d / f'{case}.sr3'; dst = scratch / f'{case}.sr3'
    shutil.copyfile(src, dst)
    same = md5(dst) == res.set_index('case').loc[case, 'md5_z']
    n, err = h5_walk(dst)
    print(f"local copy {case}: md5 same as Z: read {same}; h5 walk {n} objects, err {err}")
