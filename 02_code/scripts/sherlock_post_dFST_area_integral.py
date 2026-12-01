#!/usr/bin/env python3
"""
Headless computation of 02_code/notebooks/post3_dFST_area_integral_from_sr3.ipynb: area-integrated
change of the fault stress ratio, I_f = sum over the fault cells of max(dFST, 0) x fault area
(km2), for every usable case, read directly from the sr3 files. Writes ONE csv, one row per case
of the case list:

    0_<prefix>_dFST_area_integral_summary.csv   (case-list columns in front, then the I columns and the
                                                 largest stress ratio max_FST, for the constraint FST <= 0.6)

Meant to run on Sherlock, where Oak is mounted natively (reads over the Windows Z: mount fail
transiently for some sr3). Submit from the results folder on Oak:

    sbatch ../../../../../02_code/scripts/sherlock_post_wrapper.sbatch sherlock_post_dFST_area_integral.py --prefix DGSA_select_params2

or run directly:  python sherlock_post_dFST_area_integral.py <results folder> --prefix DGSA_select_params2

Cases that already have values in the csv (same start date, end date, layers and noise floor)
are kept unless --overwrite is given, so a batch can be completed in parts (--cases '1-600',
'1,5,9-12' or a csv with a 'case' column). The csv is rewritten after every --save-every cases.
Rows of a csv written before max_FST was added (2026-11-03) are recomputed.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from post_delta_cfs import load_fault_cells  # noqa: E402
from post_delta_fst import area_integral_case_row, read_existing_area_integral, summarize_area_integral  # noqa: E402
from post_check_sim_outputs import parse_case_arg, parse_cases  # noqa: E402


def write_summary(path, cases, rows, case_ids, skip_cases, errors):
    s = summarize_area_integral(rows, case_ids, skip_cases=skip_cases, errors=errors)
    s = cases.merge(s, on='case', how='left')
    s.to_csv(path, index=False, float_format='%.8g')
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('results_folder', help='folder with case<N>.sr3, 0_<prefix>_case_list.csv and 0_<prefix>_sim_check_summary.csv')
    ap.add_argument('--prefix', required=True, help='file name prefix, e.g. DGSA_select_params2')
    ap.add_argument('--coor-fault-npy', default=None,
                    help="fault id / dip / dip azimuth / fault area per cell (default: <repo>/01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy)")
    ap.add_argument('--save-folder', default=None, help='folder for the csv (default: results folder)')
    ap.add_argument('--cases', default=None, help="cases to compute: '1-600', '1,5,9-12' or a csv with a 'case' column (default: all usable)")
    ap.add_argument('--no-check-summary', dest='use_check', action='store_false', help='ignore 0_<prefix>_sim_check_summary.csv')
    ap.add_argument('--fault-ids', default=None, help="e.g. '0,1' (default: all)")
    ap.add_argument('--k-range', default='2,22', help="'k_top,k_bot' 1-based inclusive (default '2,22': layers 1 and 23 left out; '' for all layers)")
    ap.add_argument('--noise-floor', type=float, default=1e-4, help='dFST at or below this counts as 0 (default 1e-4)')
    ap.add_argument('--start-date', default=None, help="reference grid-output date 'YYYY-MM-DD' (default: first grid output)")
    ap.add_argument('--end-date', default='2060-01-01', help="evaluate up to this grid-output date ('' for all times)")
    ap.add_argument('--overwrite', action='store_true', help='recompute cases that already have values')
    ap.add_argument('--save-every', type=int, default=25, help='rewrite the csv after this many computed cases')
    ap.add_argument('--n-retries', type=int, default=2)
    ap.add_argument('--no-progress', dest='progress', action='store_false')
    args = ap.parse_args(argv)

    repo = Path(__file__).resolve().parents[2]
    folder = Path(args.results_folder)
    save = Path(args.save_folder) if args.save_folder else folder
    save.mkdir(parents=True, exist_ok=True)
    out_csv = save / f'0_{args.prefix}_dFST_area_integral_summary.csv'
    coor = Path(args.coor_fault_npy) if args.coor_fault_npy else \
        repo / '01_data/geothermal_Vienna/processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy'
    fault_ids = [int(x) for x in args.fault_ids.split(',')] if args.fault_ids else None
    k_range = tuple(int(x) for x in args.k_range.split(',')) if args.k_range else None
    end_date = args.end_date or None
    print(f"results: {folder}\noutput: {out_csv}\nI = sum max(dFST, 0) x fault area, dFST <= {args.noise_floor:g} counts 0; "
          f"faults {fault_ids or 'all'}, layers {k_range or 'all'}, from {args.start_date or 'the first grid output'} "
          f"to {end_date or 'the last grid output'}", flush=True)

    cells = load_fault_cells(coor, fault_ids=fault_ids, k_range=k_range)
    if 'area_m2' not in cells:
        sys.exit(f"{coor.name} has no fault-area column (use JD_geothermal_coor_faultid_dip_area.npy)")
    for f, g in cells.groupby('fault_id'):
        print(f"fault{f}: {len(g)} cells in layers {g['k'].min() + 1}-{g['k'].max() + 1}, fault area {g['area_m2'].sum() / 1e6:.3f} km2", flush=True)
    cases = pd.read_csv(folder / f'0_{args.prefix}_case_list.csv')
    case_ids = cases['case'].astype(int).tolist()
    skip_cases = {}
    if args.use_check:
        check_path = folder / f'0_{args.prefix}_sim_check_summary.csv'
        if not check_path.exists():
            sys.exit(f"check summary not found: {check_path} (run the post1 check first, or pass --no-check-summary)")
        check = pd.read_csv(check_path)
        bad = check[check['use_case'] == 'n']
        skip_cases = {int(c[4:]): r for c, r in zip(bad['case'], bad['reasons'])}
        print(f"check summary: {len(check)} cases, {len(skip_cases)} not used: {sorted(skip_cases)}", flush=True)
    selected = parse_cases(parse_case_arg(args.cases))
    selected_ids = None if selected is None else {int(c[4:]) for c in selected}

    rows = {} if args.overwrite else read_existing_area_integral(out_csv, args.start_date, k_range, end_date, args.noise_floor)
    rows = {c: r for c, r in rows.items() if c not in skip_cases}
    if rows:
        print(f"{len(rows)} cases with values kept from {out_csv.name}", flush=True)
    to_run = [c for c in case_ids if c not in skip_cases and c not in rows
              and (selected_ids is None or c in selected_ids)]
    iterator = to_run
    if args.progress:
        from tqdm import tqdm
        iterator = tqdm(to_run, desc='sr3 -> area-integrated dFST')
    errors, n_new = {}, 0
    for c in iterator:
        try:
            rows[c] = area_integral_case_row(folder / f'case{c}.sr3', cells, start_date=args.start_date, end_date=end_date,
                                             k_range=k_range, noise_floor=args.noise_floor, n_retries=args.n_retries)
            n_new += 1
            if n_new % args.save_every == 0:
                write_summary(out_csv, cases, rows, case_ids, skip_cases, errors)
        except Exception as e:
            errors[c] = f'{type(e).__name__}: {e}'
    summary = write_summary(out_csv, cases, rows, case_ids, skip_cases, errors)

    evaluated = summary.dropna(subset=['dFST_area_integral_km2'])
    print(f"{n_new} cases computed now; {len(evaluated)} of {len(summary)} cases with values in {out_csv}", flush=True)
    for col in [c for c in summary.columns if c.endswith(('dFST_area_integral_km2', 'max_FST_loaded', 'max_FST'))]:
        v = evaluated[col]
        print(f"{col:<32}: min {v.min():.5f}   median {v.median():.5f}   max {v.max():.5f}")
    if errors:
        print(f"{len(errors)} cases could not be evaluated:")
        for c, e in errors.items():
            print(f"  case{c}: {e}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
