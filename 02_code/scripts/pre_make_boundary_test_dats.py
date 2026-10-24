"""Create the *VOLMOD boundary include files and the boundary test dat files.

Option C of 03_results/2026-10-13_failed_cases_79_175/README.md: a pseudo-infinite
(constant-pressure, constant-temperature) lateral boundary from large bulk volume
multipliers on the outer ring of active reservoir blocks (layers 5-20), replacing the
*AQUIFER *BOUNDARY aquifer.

Writes
  processed/pre_sim_dat_files/data_gridfiles/261014_JD_geothermal_volmod_ring_<m>_VOLMOD.dat
  processed/pre_sim_dat_files/boundary_test_dat_files/<case>_<variant>.dat
Variants: 'closed' (aquifer removed, no other change) and 'volmod<m>'. The 2040 and 2050
grid output dates are switched on in every test file (output only), so the runs can be
compared through time.

Usage (Anaconda python, from the repo root):
    python 02_code/scripts/pre_make_boundary_test_dats.py
"""
import sys
from pathlib import Path

project_root = Path(__file__).resolve().parents[2]
sys.path.append(str(project_root / '02_code' / 'src'))
from pre_generate_boundary_volmod import (active_from_sr3, outer_ring, write_volmod_include,
                                          boundary_dat_text)

data_root = project_root / '01_data' / 'geothermal_Vienna'
sim_root = data_root / 'processed' / 'pre_sim_dat_files'

################## Inputs ##############################
reference_sr3 = sim_root / 'param_clustering_dat_files' / 'case1.sr3'   # any finished case: active blocks
dat_folder = sim_root / 'param_clustering_dat_files'
out_folder = sim_root / 'boundary_test_dat_files'
multipliers = {'1e3': 1.0e3, '1e4': 1.0e4}
tests = {                       # case -> variants
    'case79': ['volmod1e3', 'volmod1e4'],
    'case175': ['volmod1e3'],
    'case1': ['closed', 'volmod1e3'],
    'case165': ['closed', 'volmod1e3'],
}
k_top, k_bot = 5, 20
################## End of Inputs #######################


def original_dat(case):
    # case79.dat was edited for the diagnostic rerun; its original is case79.dat.bak
    bak = dat_folder / f'{case}.dat.bak'
    return (bak if bak.exists() else dat_folder / f'{case}.dat').read_text()


def with_output_dates(text):
    return text.replace('**DATE 2040 1 1', '*DATE 2040 1 1').replace('**DATE 2050 1 1', '*DATE 2050 1 1')


def closed_text(text):
    out = []
    for line in text.splitlines():
        s = line.strip().upper()
        if s.startswith('*AQUIFER') or s.startswith('*AQMETHOD') or s.startswith('*AQGEOM') or s.startswith('*HFPROP'):
            line = '**' + line + '   ** removed: closed boundary'
        out.append(line)
    return '\n'.join(out) + '\n'


def main():
    ring = outer_ring(active_from_sr3(reference_sr3), k_top, k_bot)
    print(f'ring: {int(ring.sum())} blocks in layers {k_top}-{k_bot}')
    includes = {}
    for tag, m in multipliers.items():
        includes[tag] = write_volmod_include(ring, m, sim_root / 'data_gridfiles',
                                             f'261014_JD_geothermal_volmod_ring_{tag}')
    out_folder.mkdir(parents=True, exist_ok=True)
    for case, variants in tests.items():
        base = with_output_dates(original_dat(case))
        for v in variants:
            if v == 'closed':
                text = closed_text(base)
            else:
                tag = v.replace('volmod', '')
                text = boundary_dat_text(base, f'../data_gridfiles/{includes[tag].name}')
            p = out_folder / f'{case}_{v}.dat'
            p.write_text(text)
            print(f'wrote {p.relative_to(project_root)}')


if __name__ == '__main__':
    main()
