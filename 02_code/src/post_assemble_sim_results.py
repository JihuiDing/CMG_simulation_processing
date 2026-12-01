"""
Simulation results of a batch, one row per simulated case (layout x realization):

    [case_id |] realization | layout_key | chosen results (NPV, area-integrated dFST, largest FST)

- case_id: the GA's id of the case (`<layout_id>_<param_set_id>`), first column when the case list has it (GA batches,
  pre3_generate_sim_files_Vienna_GA_to_simulate); the GA reads its results back by case_id. Other batches: no column.
- realization: name of the realization (prefix of its folder and property files, e.g. JD_GEOTHERMAL_742), from the
  PORO file of the case.
- layout_key: the well cells of the layout, injectors and producers each sorted by (i, j), as
  'I66-110_69-92_73-80|P61-98_62-119_63-77' (I = injectors, P = producers, i-j per well). Two layouts with the same
  wells numbered differently get the same key (as the GA's layout id, which ignores the order within each group).
- results, chosen by the user (RESULTS): 'npv_MMusd' (NPV summary of post2_calculate_npv, MM$), 'dFST_area_sum_km2'
  (area-integrated dFST summed over the faults) and 'dFST_area_fault<f>_km2' (per fault), km2, from the summary of
  post3_dFST_area_integral_from_sr3; 'max_FST' (largest fault stress ratio |tau|/sigma_n' of any fault cell at any
  grid time from the start date on, start included, over the faults) and 'max_FST_fault<f>' (per fault), for the
  feasibility constraint of the GA (FST <= 0.6), from the area-integral summary (computed there since 2026-11-03) or
  else from the summary of post3_delta_FST_from_sr3 (same values). A case without a value (skipped by the post1
  check, failed) has an empty cell.

Functions: `layout_key`, `assemble_sim_results`.
"""

import re

import numpy as np
import pandas as pd

WELL_COLUMN = re.compile(r'^(INJ|PRO)(\d+)_([IJ])$', re.IGNORECASE)
REALIZATION = re.compile(r'^(.*)_PORO\.dat$')
FAULT_AREA = re.compile(r'^dFST_area_fault(\d+)_km2$')
FAULT_FST = re.compile(r'^max_FST_fault(\d+)$')
RESULTS = ('npv_MMusd', 'dFST_area_sum_km2', 'dFST_area_fault<f>_km2', 'max_FST', 'max_FST_fault<f>')


def layout_key(row, well_columns=None):
    """
    'I66-110_69-92_73-80|P61-98_62-119_63-77' from the well-cell columns of one case (INJ<n>_I, INJ<n>_J, PRO<n>_I, ...;
    any case), injectors and producers each sorted by (i, j). well_columns: None finds them in `row`.
    """
    cols = well_columns if well_columns is not None else [c for c in row.index if WELL_COLUMN.match(str(c))]
    wells = {}
    for c in cols:
        kind, n, ax = WELL_COLUMN.match(str(c)).groups()
        wells.setdefault((kind.upper(), int(n)), {})[ax.upper()] = int(row[c])
    parts = []
    for kind, label in (('INJ', 'I'), ('PRO', 'P')):
        ij = []
        for (k, n), v in wells.items():
            if k != kind:
                continue
            if set(v) != {'I', 'J'}:
                raise ValueError(f"well {kind}{n} needs both _I and _J columns")
            ij.append((v['I'], v['J']))
        if ij:
            parts.append(label + '_'.join(f'{i}-{j}' for i, j in sorted(ij)))
    if not parts:
        raise ValueError('no well-cell columns (INJ<n>_I, PRO<n>_J, ...)')
    return '|'.join(parts)


def assemble_sim_results(case_list, npv_summary=None, area_integral_summary=None, fst_summary=None,
                         results=('npv_MMusd', 'dFST_area_sum_km2'), case_col='case', id_col='case_id'):
    """
    One row per case of `case_list`, in case order: [id_col,] realization, layout_key, then `results` in the given order.

    case_list             : pre3 case list (case, INJ<n>_I/_J, PRO<n>_I/_J, PORO_file, ...)
    npv_summary           : post2 NPV summary (case, npv_usd); needed for 'npv_MMusd'
    area_integral_summary : post3 area-integral summary (case, dFST_area_integral_km2, fault<f>_dFST_area_integral_km2);
                            needed for the dFST_area results
    fst_summary           : post3 dFST summary (case, max_FST, fault<f>_max_FST); for the max_FST results when the
                            area-integral summary has no max_FST column
    results               : 'npv_MMusd', 'dFST_area_sum_km2', 'dFST_area_fault<f>_km2', 'max_FST', 'max_FST_fault<f>'
                            with a fault number (e.g. 'dFST_area_fault1_km2', 'max_FST_fault1')
    id_col                : case-list column written first when present (the GA's case_id; must be unique)
    """
    results = list(results)
    if not results:
        raise ValueError('no results chosen')
    bad = [r for r in results if r not in ('npv_MMusd', 'dFST_area_sum_km2', 'max_FST')
           and not FAULT_AREA.match(r) and not FAULT_FST.match(r)]
    if bad:
        raise ValueError(f"unknown result(s) {bad}; use {list(RESULTS)}")
    if len(set(results)) < len(results):
        raise ValueError(f"result chosen twice: {results}")
    wells = [c for c in case_list.columns if WELL_COLUMN.match(str(c))]
    ids = [id_col] if id_col is not None and id_col in case_list.columns else []
    out = case_list[[case_col] + ids + ['PORO_file'] + wells].copy()
    if out[case_col].duplicated().any():
        raise ValueError('duplicated case numbers in the case list')
    if ids and (out[id_col].isna().any() or out[id_col].duplicated().any()):
        raise ValueError(f'empty or duplicated {id_col} in the case list')
    name = out['PORO_file'].str.extract(REALIZATION)[0]
    if name.isna().any():
        raise ValueError(f"PORO file names not '<realization>_PORO.dat': {out.loc[name.isna(), 'PORO_file'].tolist()}")
    out['realization'] = name
    out['layout_key'] = [layout_key(r, wells) for _, r in out[wells].iterrows()]

    def from_summary(summary, column, label):
        if summary is None:
            raise ValueError(f"{label} needed for the chosen results")
        if column not in summary.columns:
            raise ValueError(f"{label} has no column {column}")
        if summary[case_col].duplicated().any():
            raise ValueError(f"duplicated case numbers in the {label}")
        return out[[case_col]].merge(summary[[case_col, column]], on=case_col, how='left')[column].to_numpy(float)

    for r in results:
        if r == 'npv_MMusd':
            out[r] = from_summary(npv_summary, 'npv_usd', 'NPV summary') / 1e6
        elif r == 'dFST_area_sum_km2':
            out[r] = from_summary(area_integral_summary, 'dFST_area_integral_km2', 'area-integral summary')
        elif r == 'max_FST' or FAULT_FST.match(r):
            col = 'max_FST' if r == 'max_FST' else f'fault{FAULT_FST.match(r).group(1)}_max_FST'
            if area_integral_summary is not None and col in area_integral_summary.columns:
                out[r] = from_summary(area_integral_summary, col, 'area-integral summary')
            else:
                out[r] = from_summary(fst_summary, col, 'FST summary (or an area-integral summary with max_FST)')
        else:
            f = FAULT_AREA.match(r).group(1)
            out[r] = from_summary(area_integral_summary, f'fault{f}_dFST_area_integral_km2', 'area-integral summary')
    out = out.sort_values(case_col).reset_index(drop=True)
    return out[ids + ['realization', 'layout_key'] + results]


def missing_results(table, case_list, results, notes=(), case_col='case'):
    """
    Cases with an empty result: case, [case_id (if the table has it),] realization, layout_key, the empty results, and
    the notes of the summaries
    (`notes`: (summary, note column) pairs, e.g. ((npv_summary, 'npv_note'), (ai_summary, 'dfst_ai_note'),
    (fst_summary, 'fst_note'))).
    """
    cases = case_list.sort_values(case_col).reset_index(drop=True)[case_col]
    empty = table[results].isna()
    ids = ['case_id'] if 'case_id' in table.columns else []
    rows = []
    for k in np.flatnonzero(empty.any(axis=1).to_numpy()):
        c = cases.iloc[k]
        txt = []
        for summary, col in notes:
            if summary is not None and col in summary.columns:
                v = summary.loc[summary[case_col] == c, col]
                if len(v) and isinstance(v.iloc[0], str) and v.iloc[0]:
                    txt.append(v.iloc[0])
        rows.append({case_col: c, **{i: table.at[k, i] for i in ids}, 'realization': table.at[k, 'realization'],
                     'layout_key': table.at[k, 'layout_key'], 'empty': ', '.join(empty.columns[empty.iloc[k].to_numpy()]),
                     'note': '; '.join(dict.fromkeys(txt))})
    return pd.DataFrame(rows, columns=[case_col] + ids + ['realization', 'layout_key', 'empty', 'note'])
