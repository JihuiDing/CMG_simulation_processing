import sys, time, numpy as np
from pathlib import Path
root = Path(r"Z:/jding/GitHub_Oak/CMG_simulation_processing")
sys.path.append(str(root/"02_code/src"))
from post_CMG2npy_robust import extract_case_local
src = root/"01_data/geothermal_Vienna/processed/pre_sim_dat_files/example_sim_results"
out = Path(sys.argv[1]); cases = sys.argv[2].split(",")
props = ['STRESMXP','STRESMNP','STRESINT','PRES','TEMP']
for c in cases:
    t = time.time()
    try:
        extract_case_local(sr3_folder_path=src, case_name=f"case{c}", property_list=props, save_folder_path=out,
            sim_results_file_format='sr3', precision=4, cmg_version='ese-ts2win-v2024.20', local_work_dir=None,
            expected_shape=(139,248,23), expected_active=None, dtype=np.float32, show_info=False)
        stats = []
        for p in props:
            a = np.load(out/f"case{c}_{p}.npy", mmap_mode='r')
            stats.append(f"{p}:shape{a.shape[-1]}t,act0={int((a[...,0]!=0).sum())},actL={int((a[...,-1]!=0).sum())},nan={int(np.isnan(a).sum())}")
        print(f"case{c} OK {time.time()-t:.0f}s | " + " | ".join(stats), flush=True)
    except Exception as e:
        print(f"case{c} FAILED {time.time()-t:.0f}s: {type(e).__name__}: {e}", flush=True)
