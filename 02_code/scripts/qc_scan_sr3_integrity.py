"""Read-only integrity scan of CMG sr3 (HDF5) files.

For each caseN.sr3 in a folder, runs post_check_sim_outputs.check_sr3:
- 1 MiB-aligned blocks that are entirely NUL (the damage pattern of copies over `Z:`,
  see 00_project/FACTS.md)
- every requested grid property at every grid-output time read with the extractor used
  downstream (post_sr3_to_npy), and the well time series; read errors are retried
- number and dates of the grid outputs

Report.exe does not fail on damaged files: it can write an empty rwo or zeros for one time step.

The 2026-10-12 scans in 03_results/2026-10-12_post2_robust_check/ were made with an earlier,
stand-alone version of this script (same NUL-block test; grid datasets read one by one, no
retries, no well data).

Usage (Anaconda python, needs h5py):
    python 02_code/scripts/qc_scan_sr3_integrity.py <sr3_folder> [<output_csv>]
"""
import re
import sys
from pathlib import Path

import pandas as pd

project_root = Path(__file__).resolve().parents[2]
sys.path.append(str(project_root / '02_code' / 'src'))
from post_check_sim_outputs import check_sr3_files

property_list = ['STRESMXP', 'STRESMNP', 'STRESINT', 'PRES', 'TEMP']


def main(folder, out_csv=None):
    files = sorted(Path(folder).glob('case*.sr3'), key=lambda p: int(re.search(r'(\d+)', p.name).group(1)))
    df = pd.DataFrame(check_sr3_files(folder, [p.stem for p in files], property_list=property_list))
    print(df.drop(columns=['md5']).to_string(index=False))
    print(f'\n{(~df["ok"]).sum()} of {len(df)} sr3 files damaged or unreadable: {df.loc[~df["ok"], "file"].tolist()}')
    if out_csv:
        df.to_csv(out_csv, index=False)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
