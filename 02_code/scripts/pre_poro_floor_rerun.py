"""Set up the rerun of failed cases with the porosity of active cells floored.

Active cells whose porosity is below `floor` (in particular the GSG porosities < 1e-8 that
CMG_format_compress writes as 0) are set to `floor`; STARS keeps such cells active, and the
runs in realizations with >= 3 of them failed (03_results/2026-10-28_params3_failed_cases/).
For the given cases of a batch folder this script

1. writes a floored copy of each realization's PORO file to
   pre_sim_dat_files/data_properties_poro_floor/JD_GEOTHERMAL_<r>_PORO_floor<floor>.dat
   (the original files in processed/pre_properties and data_properties are not changed)
   and checks it: no NUL bytes, every value equal to the original except the floored cells;
2. moves the original case<N>.dat and the outputs of its run (case<N>.out/.sr3/.geo,
   slurm-*_<N>.out) into <batch folder>/0_failed_runs_poro0/ (a rename on the same share,
   no copy), or into 0_finished_runs_poro0/ if that run finished (rerun for a consistent
   floor); if a rerun with another floor is in place, its dat file and outputs go to
   <batch folder>/0_failed_runs_PORO_floor<that floor>/ (or 0_finished_runs_...);
3. writes a new case<N>.dat that differs from the original only in the PORO include line
   (and one comment line after it);
4. writes 0_submit_rerun_PORO_floor<floor>.sbatch (the batch's sbatch with --array = the cases).

Usage (Anaconda python, from the repo root):
    python 02_code/scripts/pre_poro_floor_rerun.py DGSA_select_params3 16,86,416,486,616,686,793 [floor]
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

project_root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(project_root / '02_code' / 'src'))
from pre_CMG_format_compress import CMG_format_compress      # noqa: E402
from pre_CMG_format_decompress import CMG_format_decompress  # noqa: E402

prefix = sys.argv[1]
cases = [int(c) for c in sys.argv[2].split(',')]
floor = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-7
sim_root = project_root / '01_data' / 'geothermal_Vienna' / 'processed' / 'pre_sim_dat_files'
batch = sim_root / f'{prefix}_dat_files'
prop_in = sim_root / 'data_properties'
prop_out = sim_root / 'data_properties_poro_floor'
null_path = sim_root / 'data_gridfiles' / '260403_JD_geothermal_flow_null_all.dat'
backup = batch / '0_failed_runs_poro0'
tag = f'PORO_floor{floor:.0e}'

case_list = pd.read_csv(batch / f'0_{prefix}_case_list.csv').set_index('case')
active = CMG_format_decompress(null_path) > 0

# 1. floored PORO files
prop_out.mkdir(exist_ok=True)
reals = sorted({case_list.at[c, 'PORO_file'] for c in cases})
for poro_file in reals:
    stem = poro_file[:-len('_PORO.dat')]
    for attempt in range(3):                         # transient Z: read errors give a short array
        phi = CMG_format_decompress(prop_in / poro_file)
        if phi.size == active.size:
            break
    else:
        raise RuntimeError(f'{poro_file}: {phi.size} values, expected {active.size}')
    low = active & (phi < floor)
    floored = phi.copy()
    floored[low] = floor
    CMG_format_compress(floored, tag, save_dir=prop_out, save_name=stem)
    out = prop_out / f'{stem}_{tag}.dat'
    data = out.read_bytes()
    check = CMG_format_decompress(out)
    # CMG_format_compress merges consecutive values within 1e-8 (np.isclose default atol), as in
    # every property file, so allow that; no active cell may end at 0 or below the floor
    diff = np.abs(check - floored) if check.size == phi.size else None
    if b'\x00' in data or diff is None or diff.max() > 1e-8 or check[active].min() < floor - 1e-8 \
            or np.any(check[~active] != 0):
        raise RuntimeError(f'{out.name}: written file does not equal the floored porosity')
    print(f'{out.name}: {low.sum()} active cells raised to {floor:g} ({(low & (phi == 0)).sum()} were 0, '
          f'min of the others {phi[low & (phi > 0)].min() if (low & (phi > 0)).any() else "-"}); '
          f'{(diff > 0).sum()} cell(s) merged by the writer (max {diff.max():.1e}); min active {check[active].min():.3g}')

# 2.-3. move the replaced run, write the new dat file
def run_state(files):
    """'finished' if the run's slurm log reports a normal termination, else 'failed'."""
    logs = [p for p in files if p.name.startswith('slurm-')]
    return 'finished' if any('Normal Termination' in p.read_text(errors='ignore') for p in logs) else 'failed'


for c in cases:
    files = [p for p in batch.glob(f'case{c}.*')] + list(batch.glob(f'slurm-*_{c}.out'))
    state = run_state(files)
    # the run with the original PORO file is in 0_failed_runs_poro0/ or 0_finished_runs_poro0/
    original = next((d / f'case{c}.dat' for d in (backup, batch / '0_finished_runs_poro0')
                     if (d / f'case{c}.dat').exists()), None)
    if original is None:                            # first rerun of this case: move the original run
        dest = backup if state == 'failed' else batch / '0_finished_runs_poro0'
        dest.mkdir(exist_ok=True)
        for p in files:
            p.rename(dest / p.name)
        original = dest / f'case{c}.dat'
        print(f'case{c}: moved the {state} run {sorted(p.name for p in files)} to {dest.name}/')
    else:
        # a rerun with another floor is in place: keep its dat file and outputs in 0_<state>_runs_<its tag>/
        current = batch / f'case{c}.dat'
        m = re.search(r"_(PORO_floor[^'/]+)\.dat'", current.read_text()) if current.exists() else None
        if m and m.group(1) != tag:
            prev = batch / f'0_{state}_runs_{m.group(1)}'
            prev.mkdir(exist_ok=True)
            if any((prev / p.name).exists() for p in files):
                raise RuntimeError(f'case{c}: files already in {prev.name}/, not overwritten')
            for p in files:
                p.rename(prev / p.name)
            print(f'case{c}: moved the {state} {m.group(1)} rerun {sorted(p.name for p in files)} to {prev.name}/')
        else:
            print(f'case{c}: original run already in {original.parent.name}/ (new dat file rewritten)')
    poro_file = case_list.at[c, 'PORO_file']
    old = f"*include '../data_properties/{poro_file}'"
    with open(original, newline='') as f:            # keep the file's line endings (CRLF)
        text = f.read()
    eol = '\r\n' if '\r\n' in text else '\n'
    new = (f"*include '../{prop_out.name}/{poro_file[:-len('_PORO.dat')]}_{tag}.dat'{eol}"
           f"** porosity of active cells floored at {floor:g} (rerun, pre_poro_floor_rerun.py); "
           f"original: ../data_properties/{poro_file}")
    if text.count(old) != 1:
        raise RuntimeError(f'case{c}: expected one line {old!r}')
    with open(batch / f'case{c}.dat', 'w', newline='') as f:
        f.write(text.replace(old, new))

# 4. sbatch for the rerun
sb_name = f'0_submit_rerun_{tag}.sbatch'
sb = (batch / '0_submit_parallel_command.sbatch').read_text()
sb = re.sub(r'#SBATCH --array=\S+', f"#SBATCH --array={','.join(map(str, cases))}", sb)
sb = sb.replace('#SBATCH --job-name=run_cases', '#SBATCH --job-name=rerun_poro_floor')
sb = sb.replace('0_submit_parallel_command.sbatch', sb_name)
sb = re.sub(r'(--prefix \S+)', rf"\1 --cases {','.join(map(str, cases))}", sb)
header = (f"# Rerun of cases {','.join(map(str, cases))} with the porosity of active cells floored at {floor:g}\n"
          f"# (02_code/scripts/pre_poro_floor_rerun.py; original failed runs in {backup.name}/, reruns with\n"
          f"# another floor in 0_failed_runs_PORO_floor*/). The post check below checks only these cases\n"
          f"# and merges them into the existing summary files.\n#\n")
sb = sb.replace('#\n', header, 1)
(batch / sb_name).write_text(sb, newline='\n')
print(f'wrote {batch.name}/{sb_name}')
