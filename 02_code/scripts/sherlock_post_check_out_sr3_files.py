#!/usr/bin/env python3
"""
Headless version of 02_code/notebooks/post1_check_out_sr3_files.ipynb: check the .out and
sr3 files of a simulation batch and write the same summary files as the notebook

    0_<prefix>_out_summary.csv, 0_<prefix>_sr3_check.csv, 0_<prefix>_sr3_md5_list.txt,
    0_<prefix>_sim_check_summary.csv

Meant to run on Sherlock, where Oak is mounted natively, so the sr3 files are read where
they were written and the transient read errors / NUL-block copies of the Windows Z: (SMB)
mount cannot occur (03_results/2026-10-21_dgsa_sr3_read_errors/). The md5 list it writes is
the reference list for Step 3 of the notebook when checking from Windows. Submit with the
Slurm wrapper (from any folder; --chdir is the results folder):

    sbatch --chdir=<results folder> 02_code/scripts/sherlock_post_wrapper.sbatch sherlock_post_check_out_sr3_files.py --prefix DGSA_select_params2

or run directly:  python3 sherlock_post_check_out_sr3_files.py <results folder> --prefix DGSA_select_params --cases 1-600

Default inputs are those of the notebook's Step 0. --cases accepts 1-600, 1,5,9-12 or a csv
path with a 'case' column; without it every case<N>.out / case<N>.sr3 in the folder is checked.
Expected cases with neither file (the selected cases, or without --cases every case<N>.dat in
the folder, e.g. a task that got no CMG license) are listed with the sbatch command to resubmit
them, and get use_case 'n' ('no .out file; no sr3 file') in the summary.
With --update (default) rows of the checked cases replace their rows in existing summary
files and other rows are kept, so a batch can be checked in parts.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from post_check_sim_outputs import (build_sim_check_summary, check_out_files, check_sr3_files,  # noqa: E402
                                    expected_cases, flag_cases, parse_case_arg, parse_cases, read_md5_list, save_csv,
                                    write_md5_list)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('results_folder', help='folder with case<N>.out and case<N>.sr3')
    ap.add_argument('--prefix', required=True, help="file name prefix of the summaries, e.g. DGSA_select_params")
    ap.add_argument('--save-folder', default=None, help='folder for the summary files (default: results folder)')
    ap.add_argument('--cases', default=None, help="cases to check: '1-600', '1,5,9-12' or a csv with a 'case' column (default: all)")
    ap.add_argument('--no-update', dest='update', action='store_false', help='overwrite existing summary files instead of merging')
    ap.add_argument('--basis', default='surface', choices=['surface', 'reservoir'])
    ap.add_argument('--mismatch-threshold', type=float, default=5.0, help='flag cases above this injection/production mismatch (%%)')
    ap.add_argument('--target-end-date', default='2060-01-01', help="flag cases that stop before this date ('' to disable)")
    ap.add_argument('--properties', default='STRESMXP,STRESMNP,STRESINT,PRES,TEMP', help='grid properties that must be readable')
    ap.add_argument('--expected-shape', default='139,248,23', help='n_i,n_j,n_k of the grid')
    ap.add_argument('--expected-active', type=int, default=401735, help='number of active cells in the sr3')
    ap.add_argument('--no-md5', dest='md5', action='store_false', help='skip the md5 checksums')
    ap.add_argument('--n-retries', type=int, default=2)
    ap.add_argument('--reference-md5', default=None, help='optional md5 list to compare with (otherwise one is written)')
    ap.add_argument('--recursive', action='store_true', help='also search subfolders for case<N>.out')
    ap.add_argument('--no-progress', dest='progress', action='store_false')
    args = ap.parse_args(argv)

    folder = Path(args.results_folder)
    save = Path(args.save_folder) if args.save_folder else folder
    save.mkdir(parents=True, exist_ok=True)
    selected = parse_cases(parse_case_arg(args.cases))
    target_end = args.target_end_date or None
    print(f"results: {folder}\nsummaries: {save}\ncases: "
          + ('all' if selected is None else f'{len(selected)} selected ({selected[0]} ... {selected[-1]})'), flush=True)

    # Step 1: .out files
    out_rows = check_out_files(folder, basis=args.basis, recursive=args.recursive, cases=selected,
                               show_progress=args.progress)
    df_out = save_csv(pd.DataFrame(out_rows), save / f'0_{args.prefix}_out_summary.csv', update_existing=args.update)
    flags = flag_cases(out_rows, args.mismatch_threshold, target_end)
    print(f"{len(flags)} of {len(out_rows)} checked cases flagged by the .out check", flush=True)

    # Step 2: sr3 files (cases with a .out, plus sr3 files without one, plus expected cases with
    # neither: the selected cases, or every case<N>.dat; they get 'no .out file; no sr3 file')
    case_names = [r['case'] for r in out_rows]
    sr3_stems = {p.stem for p in folder.glob('case*.sr3') if p.stem[4:].isdigit()}
    if selected is not None:
        sr3_stems &= set(selected)
    with_sr3 = sorted(sr3_stems - set(case_names), key=lambda c: int(c[4:]))
    if with_sr3:
        print(f'sr3 files without a .out file (checked too): {with_sr3}', flush=True)
    no_output = [c for c in expected_cases(folder, selected) if c not in set(case_names) | sr3_stems]
    if no_output:
        print(f'{len(no_output)} cases without a .out or sr3 file (no CMG license, not run, or not finished): '
              f'{no_output}\n  resubmit from the batch folder with:  sbatch --array='
              f'{",".join(c[4:] for c in no_output)} 0_submit_parallel_command.sbatch', flush=True)
    extra = sorted(set(with_sr3) | set(no_output), key=lambda c: int(c[4:]))
    sr3_rows = check_sr3_files(
        folder, case_names + extra, show_progress=args.progress,
        property_list=args.properties.split(','),
        expected_shape=tuple(int(x) for x in args.expected_shape.split(',')),
        expected_active=args.expected_active,
        compute_md5=args.md5, copy_local_first=False, n_retries=args.n_retries)
    df_new = pd.DataFrame(sr3_rows)
    df_new['md5_matches_reference'] = None

    # Step 3: md5
    if args.reference_md5:
        reference = read_md5_list(args.reference_md5)
        df_new['md5_matches_reference'] = [
            None if (r['md5'] is None or r['file'] not in reference) else r['md5'] == reference[r['file']]
            for r in sr3_rows]
        differ = df_new.loc[df_new['md5_matches_reference'] == False, 'file'].tolist()
        print(f"md5 compared with {args.reference_md5}; differing: {differ}", flush=True)
    elif args.md5:
        write_md5_list(sr3_rows, save / f'0_{args.prefix}_sr3_md5_list.txt', update_existing=args.update)
        print(f"wrote {save / f'0_{args.prefix}_sr3_md5_list.txt'}", flush=True)
    df_sr3 = save_csv(df_new, save / f'0_{args.prefix}_sr3_check.csv', update_existing=args.update)
    n_bad = int((df_new['ok'] != True).sum())
    print(f"{n_bad} of {len(df_new)} checked sr3 files missing, damaged or unreadable", flush=True)

    # Step 4: summary over every case checked so far
    summary = build_sim_check_summary(df_out, df_sr3, args.mismatch_threshold, target_end)
    save_csv(summary, save / f'0_{args.prefix}_sim_check_summary.csv')
    print(f"{(summary['use_case'] == 'y').sum()} of {len(summary)} cases can be used")
    bad = summary.loc[summary['use_case'] == 'n', ['case', 'reasons']]
    if len(bad):
        print(bad.to_string(index=False))
    return 0


if __name__ == '__main__':
    sys.exit(main())
