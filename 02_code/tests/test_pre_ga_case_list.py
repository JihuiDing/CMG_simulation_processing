"""Tests for pre_ga_case_list.py (case list of a GA batch from its to_simulate csv)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pre_ga_case_list as ga  # noqa: E402
from pre_parameter_sampling import STRESS_STATE_COLUMNS, stress_state_columns  # noqa: E402

TOP, BOTTOM = 2365.807, 2383.534
WELLS = {'INJ1_I': 57, 'INJ1_J': 93, 'INJ2_I': 57, 'INJ2_J': 118, 'INJ3_I': 67, 'INJ3_J': 94,
         'PRO1_I': 47, 'PRO1_J': 102, 'PRO2_I': 65, 'PRO2_J': 107, 'PRO3_I': 68, 'PRO3_J': 67}
PARAMS = {'P1': ('R_1', 0.30), 'P2': ('R_2', 0.25)}


def ga_table():
    rows = []
    for layout, shift in (('L1', 0), ('L2', 1)):
        for pid, (real, pr) in PARAMS.items():
            r = {'case_id': f'{layout}_{pid}', 'layout_id': layout}
            r.update({k: v + shift if k.endswith('_I') else v for k, v in WELLS.items()})
            r.update({'param_set_id': pid, 'realization': real, 'PR': pr, 'KVKH': 0.1,
                      'SH_MPa/km': -8.68, 'Sh_MPa/km': -5.25, 'Sv_MPa/km': -13.09, 'SH_azi_deg': 160.0})
            rows.append(r)
    return pd.DataFrame(rows)


def test_case_list_columns_files_and_stress(tmp_path):
    for real, _ in PARAMS.values():
        for p in ('PORO', 'PERMX', 'TEMP'):
            (tmp_path / f'{real}_{p}.dat').write_text('x')
    df = ga_table()
    cl = ga.ga_case_list(df, TOP, BOTTOM, property_folder=tmp_path)
    assert cl['case'].tolist() == [1, 2, 3, 4] and cl['case_id'].tolist() == df['case_id'].tolist()
    assert list(cl.columns) == ['case'] + list(df.columns) + ['PORO_file', 'PERMX_file', 'TEMP_file'] + STRESS_STATE_COLUMNS
    assert cl['PERMX_file'].tolist() == ['R_1_PERMX.dat', 'R_2_PERMX.dat'] * 2
    expect = stress_state_columns(df, TOP, BOTTOM)
    assert np.allclose(cl[STRESS_STATE_COLUMNS], expect[STRESS_STATE_COLUMNS])
    # the values of the GA batch (SH azimuth 160, conservative gradients): ordered_real_list_sampled_params_seed5253.csv
    assert np.allclose(cl.loc[0, ['sigma_x_grad', 'tau_xy_grad', 'sigma_x_ref', 'tau_xy_ref']].astype(float),
                       [-5.65123, 1.10238, 13419.8, -2617.79], rtol=1e-5)
    (tmp_path / 'R_2_TEMP.dat').unlink()
    with pytest.raises(ValueError, match='R_2_TEMP.dat'):
        ga.ga_case_list(df, TOP, BOTTOM, property_folder=tmp_path)


def test_given_stress_columns_must_agree():
    df = stress_state_columns(ga_table(), TOP, BOTTOM)
    assert list(ga.ga_case_list(df, TOP, BOTTOM).columns[-10:]) == STRESS_STATE_COLUMNS
    df.loc[1, 'sigma_y_ref'] += 10
    with pytest.raises(ValueError, match='sigma_y_ref'):
        ga.ga_case_list(df, TOP, BOTTOM)


@pytest.mark.parametrize('change, match', [
    (lambda d: d.drop(columns='realization'), 'without the columns'),
    (lambda d: d.assign(case=1), "'case' column"),
    (lambda d: d.assign(case_id=['a', 'a', 'b', 'c']), 'case_id not unique'),
    (lambda d: d.assign(INJ1_J=[93, 94, 93, 93]), 'more than one well set'),
    (lambda d: d.assign(PR=[0.30, 0.25, 0.31, 0.25]), 'more than one realization or parameter'),
    (lambda d: d.assign(realization=['R_1', 'R_2', 'R_2', 'R_2']), 'more than one realization or parameter'),
    (lambda d: d.assign(PRO3_J=248 + 1), 'outside the grid'),
    (lambda d: d.assign(PRO3_I=d['INJ1_I'], PRO3_J=d['INJ1_J']), 'same cell'),
    (lambda d: d.assign(INJ1_I=d['INJ1_I'].astype(float)), 'not integers'),
])
def test_rejects(change, match):
    with pytest.raises(ValueError, match=match):
        ga.ga_case_list(change(ga_table()), TOP, BOTTOM)


def test_compare_with_sampled_params():
    cl = ga.ga_case_list(ga_table(), TOP, BOTTOM)
    ref = cl.drop_duplicates('realization').drop(columns=['case', 'case_id', 'layout_id', 'param_set_id', 'realization'] + list(WELLS))
    assert ga.compare_with_sampled_params(cl, ref).empty
    ref.loc[ref.PORO_file == 'R_2_PORO.dat', 'PR'] = 0.26
    d = ga.compare_with_sampled_params(cl, ref)
    assert d['case_id'].tolist() == ['L1_P2', 'L2_P2'] and (d['column'] == 'PR').all()
    d = ga.compare_with_sampled_params(cl, ref[ref.PORO_file != 'R_1_PORO.dat'])
    assert d.loc[d.realization == 'R_1', 'column'].unique().tolist() == ['(realization not in the file)']
