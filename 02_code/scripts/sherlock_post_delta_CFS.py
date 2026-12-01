#!/usr/bin/env python3
"""
Headless version of Steps 1-3 of 02_code/notebooks/post3_delta_CFS_from_sr3.ipynb: delta CFS
on the fault cells of every usable case, read directly from the sr3 files, written as

    0_<prefix>_dCFS/case<N>_dCFS.csv      (one table per case, as in the notebook)
    0_<prefix>_dCFS_summary.csv           (one row per case, case-list columns in front)

Meant to run on Sherlock, where Oak is mounted natively, so the sr3 files are read where they
were written and the transient read errors of the Windows Z: (SMB) mount cannot occur. Submit
with 02_code/scripts/sherlock_post_wrapper.sbatch, or run directly:

    python sherlock_post_delta_CFS.py <results folder> --prefix DGSA_select_params

Default inputs are those of the notebook's Step 0 (mu = 0.55, shear along the initial slip
direction, all faults and layers, reference = first grid output, end date 2060-01-01). Existing
case tables are reused unless --overwrite is given or their start_date differs. --cases limits
the per-case computation ('1-600', '1,5,9-12' or a csv with a 'case' column); the summary always
covers every case of the case list, from the tables present in the folder. Afterwards Step 2 of
the notebook reuses the tables, so the notebook only needs Steps 3-5 (or nothing).
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from post_delta_cfs import delta_cfs_case, grid_dates, load_fault_cells, start_index, summarize_cases  # noqa: E402
from post_check_sim_outputs import parse_case_arg, parse_cases  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('results_folder', help='folder with case<N>.sr3, 0_<prefix>_case_list.csv and 0_<prefix>_sim_check_summary.csv')
    ap.add_argument('--prefix', required=True, help='file name prefix, e.g. DGSA_select_params')
    ap.add_argument('--coor-fault-npy', default=None,
                    help="fault id / dip / dip azimuth per cell (default: <repo>/01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy)")
    ap.add_argument('--save-folder', default=None, help='folder for the outputs (default: results folder)')
    ap.add_argument('--cases', default=None, help="cases to compute: '1-600', '1,5,9-12' or a csv with a 'case' column (default: all usable)")
    ap.add_argument('--no-check-summary', dest='use_check', action='store_false', help='evaluate every case, ignore 0_<prefix>_sim_check_summary.csv')
    ap.add_argument('--mu', type=float, default=0.55, help='fault friction coefficient')
    ap.add_argument('--shear', default='slip_direction', choices=['slip_direction', 'magnitude'])
    ap.add_argument('--fault-ids', default=None, help="e.g. '0,1' (default: all)")
    ap.add_argument('--k-range', default=None, help="'k_top,k_bot' 1-based inclusive, e.g. '5,20' (default: all layers)")
    ap.add_argument('--start-date', default=None, help="reference grid-output date 'YYYY-MM-DD' (default: first grid output)")
    ap.add_argument('--end-date', default='2060-01-01', help="evaluate up to this date ('' for all times)")
    ap.add_argument('--overwrite', action='store_true', help='recompute cases whose table exists')
    ap.add_argument('--save-cell-values', action='store_true', help='also save every fault cell (case<N>_dCFS_cells.npz)')
    ap.add_argument('--n-retries', type=int, default=2)
    ap.add_argument('--no-progress', dest='progress', action='store_false')
    args = ap.parse_args(argv)

    repo = Path(__file__).resolve().parents[2]
    folder = Path(args.results_folder)
    save = Path(args.save_folder) if args.save_folder else folder
    dcfs_folder = save / f'0_{args.prefix}_dCFS'
    dcfs_folder.mkdir(parents=True, exist_ok=True)
    coor = Path(args.coor_fault_npy) if args.coor_fault_npy else \
        repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy'
    fault_ids = [int(x) for x in args.fault_ids.split(',')] if args.fault_ids else None
    k_range = tuple(int(x) for x in args.k_range.split(',')) if args.k_range else None
    end_date = args.end_date or None
    print(f"results: {folder}\noutputs: {dcfs_folder}\nmu = {args.mu}, shear = '{args.shear}', faults {fault_ids or 'all'}, "
          f"layers {k_range or 'all'}, from {args.start_date or 'the first grid output'} to {end_date}", flush=True)

    # Step 1
    cells = load_fault_cells(coor, fault_ids=fault_ids, k_range=k_range)
    for f, g in cells.groupby('fault_id'):
        print(f"fault{f}: {len(g)} cells in layers {g['k'].min() + 1}-{g['k'].max() + 1}", flush=True)
    cases = pd.read_csv(folder / f'0_{args.prefix}_case_list.csv')
    case_ids = cases['case'].astype(int).tolist()
    skip_cases = {}
    check_path = folder / f'0_{args.prefix}_sim_check_summary.csv'
    if args.use_check:
        if not check_path.exists():
            sys.exit(f"check summary not found: {check_path} (run the post1 check first, or pass --no-check-summary)")
        check = pd.read_csv(check_path)
        bad = check[check['use_case'] == 'n']
        skip_cases = {int(c[4:]): r for c, r in zip(bad['case'], bad['reasons'])}
        missing = sorted(set(case_ids) - {int(c[4:]) for c in check['case']})
        print(f"check summary: {len(check)} cases, {len(skip_cases)} not used: {sorted(skip_cases)}", flush=True)
        if missing:
            print(f"WARNING: cases not in the check summary (not checked): {missing}", flush=True)
    selected = parse_cases(parse_case_arg(args.cases))
    selected_ids = None if selected is None else {int(c[4:]) for c in selected}

    # Step 2
    tables, errors = {}, {}
    to_run = [c for c in case_ids if c not in skip_cases and (selected_ids is None or c in selected_ids)]
    iterator = to_run
    if args.progress:
        from tqdm import tqdm
        iterator = tqdm(to_run, desc='sr3 -> delta CFS')
    n_new = 0
    for c in iterator:
        out = dcfs_folder / f'case{c}_dCFS.csv'
        sr3 = folder / f'case{c}.sr3'
        try:
            if out.exists() and not args.overwrite:
                old = pd.read_csv(out)
                dates = grid_dates(sr3)
                if 'start_date' in old and old['start_date'].iloc[0] == dates[start_index(dates, args.start_date)]:
                    tables[c] = old
                    continue
            tables[c] = delta_cfs_case(
                sr3, cells, friction_coefficient=args.mu, shear=args.shear, start_date=args.start_date,
                out_csv=out, cell_values_path=dcfs_folder / f'case{c}_dCFS_cells.npz' if args.save_cell_values else None,
                n_retries=args.n_retries, copy_local_first=False)
            n_new += 1
        except Exception as e:
            errors[c] = f'{type(e).__name__}: {e}'
    print(f"{len(tables)} cases with a table ({n_new} computed now)", flush=True)
    if errors:
        print(f"{len(errors)} cases could not be evaluated:")
        for c, e in errors.items():
            print(f"  case{c}: {e}")

    # Step 3: summary over every case of the case list, from the tables in the folder
    for c in case_ids:
        out = dcfs_folder / f'case{c}_dCFS.csv'
        if c not in tables and c not in skip_cases and c not in errors and out.exists():
            tables[c] = pd.read_csv(out)
    summary = summarize_cases(tables, case_ids, end_date=end_date, skip_cases=skip_cases, errors=errors)
    summary = cases.merge(summary, on='case', how='left')
    summary_csv = save / f'0_{args.prefix}_dCFS_summary.csv'
    summary.to_csv(summary_csv, index=False, float_format='%.6f')
    evaluated = summary.dropna(subset=['max_dCFS_MPa'])
    print(f"{len(summary)} case rows written to {summary_csv}; {len(evaluated)} with a value, {len(summary) - len(evaluated)} without")
    for col in [c for c in summary.columns if c.endswith('_max_dCFS_MPa')]:
        v = evaluated[col]
        if len(v):
            print(f"{col:<26}: min {v.min():.3f}   median {v.median():.3f}   max {v.max():.3f} MPa")
    without = summary.loc[summary['max_dCFS_MPa'].isna(), ['case', 'dcfs_note']]
    without = without[without['dcfs_note'] != 'not evaluated']   # cases outside --cases are listed by count only
    if len(without):
        print(f"{len(without)} cases skipped or failed:")
        print(without.head(40).to_string(index=False))
        if len(without) > 40:
            print('  ...')
    return 0


if __name__ == '__main__':
    sys.exit(main())
