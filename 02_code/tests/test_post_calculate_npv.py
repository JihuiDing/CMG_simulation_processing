"""Tests for post_calculate_npv.py (grid loading, NPV equation, skipped cases).

The full module was also checked against the economic model and the sim_gen_000
results: 03_results/2026-10-13_npv_review/.

Run from the repo root with:  python -m pytest 02_code/tests
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import post_calculate_npv as npv  # noqa: E402

NI, NJ, NK = 4, 3, 23


def make_grid(path, n_cols=6):
    """Flat layers 50 m apart starting at 2000 m (cell centres), 100 m cells."""
    g = np.full((NI, NJ, NK, n_cols), np.nan)
    ii, jj, kk = np.meshgrid(np.arange(NI), np.arange(NJ), np.arange(NK), indexing='ij')
    g[..., 0], g[..., 1], g[..., 2] = ii * 100.0, jj * 100.0, 2000.0 + kk * 50.0
    np.save(path, g)
    return path


def write_profile(path, years=30, rate_pj=1.0, water=1e6, inj_rate_pj=0.0, inj_water=None):
    dates = pd.date_range('2030-01-01', periods=years + 1, freq='YS')
    t = np.arange(years + 1)
    inj_water = water if inj_water is None else inj_water
    pd.DataFrame({'end_date': dates.strftime('%Y-%m-%d'), 'inj_energy_PJ': inj_rate_pj * t,
                  'pro_energy_PJ': rate_pj * t, 'inj_water_m3': inj_water * t,
                  'pro_water_m3': water * t}).to_csv(path, index=False)


def case_table(n):
    return pd.DataFrame({'case': range(1, n + 1), 'layout_id': 1, 'param_id': range(1, n + 1),
                         'INJ1_I': 1, 'INJ1_J': 1, 'PRO1_I': 3, 'PRO1_J': 2})


def test_load_grid_takes_first_four_columns(tmp_path):
    g = npv.load_grid(make_grid(tmp_path / 'g6.npy', 6))
    assert g.shape == (NI, NJ, NK, 4)
    with pytest.raises(ValueError):
        npv.load_grid(make_grid(tmp_path / 'g3.npy', 3))


def expected_npv(p, flowline_m, net_pj=1.0, produced_water=1e6):
    """Equation (2) by hand for the 2-well test case (facility at (1, 1))."""
    # well lengths by hand: top of layer 5 = 2175 m, base of layer 20 = 2975 m
    inj = 1000 + (2175 - 1000) + (2975 - 2175)
    pro = 1000 + np.hypot(np.hypot(200, 100), 2175 - 1000) + (2975 - 2175)
    capex = (inj + pro) * p.drilling_usd_per_m + p.surface_facility_usd + flowline_m * p.flowline_usd_per_m
    t = np.arange(1, 31)
    cash = net_pj * npv.PJ_TO_KWH * p.energy_price_usd_per_kwh - (
        2 * p.fixed_cost_per_well_usd_per_yr + produced_water * p.water_handling_usd_per_m3
        + p.facility_om_fraction_per_yr * p.surface_facility_usd)
    return inj + pro, -capex + np.sum(cash / (1 + p.discount_rate) ** t)


def test_npv_matches_equation(tmp_path):
    """Default (Vienna, 2026-10-14): one facility, no flowline; produced water; heat sold as is."""
    grid = npv.load_grid(make_grid(tmp_path / 'g.npy'))
    # 1.5 PJ/yr produced, 0.5 PJ/yr re-injected -> 1.0 PJ/yr net heat;
    # 1e6 m3/yr produced, 2e6 m3/yr injected -> only the produced volume is charged
    write_profile(tmp_path / 'case1_energy_water.csv', rate_pj=1.5, inj_rate_pj=0.5,
                  water=1e6, inj_water=2e6)
    p = npv.EconParams()
    assert p.inter_facility_flowline is False
    out = npv.evaluate_folder(grid, tmp_path, case_table=case_table(1), params=p,
                              facility_ij=(1, 1), npv_end_date='2060-01-01', verbose=False)
    r = out.iloc[0]
    length, expected = expected_npv(p, flowline_m=0.0, net_pj=1.0, produced_water=1e6)
    assert r['n_years'] == 30
    assert np.isclose(r['total_well_length_m'], length)
    assert r['flowline_length_m'] == 0 and r['capex_flowline_usd'] == 0
    assert np.isclose(r['capex_total_usd'], length * p.drilling_usd_per_m + p.surface_facility_usd)
    assert np.isclose(r['water_m3'], 30 * 1e6)
    assert np.isclose(r['energy_kwh'], 30 * 1.0 * npv.PJ_TO_KWH)
    assert np.isclose(r['npv_usd'], expected)
    assert r['npv_note'] == ''


def test_inter_facility_flowline_switch(tmp_path):
    """inter_facility_flowline=True reproduces the v1.8 flowline (facility -> well distances)."""
    grid = npv.load_grid(make_grid(tmp_path / 'g.npy'))
    write_profile(tmp_path / 'case1_energy_water.csv')
    p = npv.EconParams(inter_facility_flowline=True)
    out = npv.evaluate_folder(grid, tmp_path, case_table=case_table(1), params=p,
                              facility_ij=(1, 1), npv_end_date='2060-01-01', verbose=False)
    r = out.iloc[0]
    flow = np.hypot(200, 100)            # injector at the facility, producer 200 m x 100 m away
    _, expected = expected_npv(p, flowline_m=flow)
    assert np.isclose(r['flowline_length_m'], flow)
    assert np.isclose(r['capex_flowline_usd'], flow * p.flowline_usd_per_m)
    assert np.isclose(r['npv_usd'], expected)


def test_skip_cases_and_notes(tmp_path):
    grid = npv.load_grid(make_grid(tmp_path / 'g.npy'))
    write_profile(tmp_path / 'case1_energy_water.csv')
    write_profile(tmp_path / 'case2_energy_water.csv')
    write_profile(tmp_path / 'case3_energy_water.csv', years=20)  # stops in 2050
    out = npv.evaluate_folder(grid, tmp_path, case_table=case_table(5), facility_ij=(1, 1),
                              npv_end_date='2060-01-01', verbose=False,
                              skip_cases={'case2': 'sr3 has NUL blocks', 'case5': 'not finished normally'})
    notes = dict(zip(out['case'], out['npv_note']))
    assert out.set_index('case')['npv_usd'].notna().tolist() == [True, False, False, False, False]
    assert notes[1] == ''
    assert notes[2] == 'skipped: sr3 has NUL blocks'
    assert notes[3].startswith('not evaluated: ValueError: profile ends 2050-01-01')
    assert notes[4] == 'no energy/water file'
    assert notes[5] == 'skipped: not finished normally'  # skipped and no file
    assert list(out.columns[-2:]) == ['npv_usd', 'npv_note']


# ---- EMV/CAPEX and PES vs surface-facility cost ----
def make_summary():
    """Two layouts x two parameter sets; facility 100, O&M PV = 0.5 x facility; layout 2 case 4 has no NPV."""
    return pd.DataFrame({
        "case": [1, 2, 3, 4],
        "layout_id": [1, 1, 2, 2],
        "npv_usd": [30.0, -10.0, 50.0, np.nan],
        "capex_wells_usd": [20.0, 20.0, 40.0, 40.0],
        "capex_facility_fixed_usd": [100.0] * 4,
        "capex_flowline_usd": [0.0] * 4,
        "opex_facility_om_pv_usd": [50.0] * 4,
    })


def test_npv_at_facility_cost():
    s = make_summary()
    # at the summary cost the NPV is unchanged; each extra 1 $ of facility costs 1.5 $ (CAPEX + O&M PV)
    np.testing.assert_allclose(npv.npv_at_facility_cost(s, 100.0)[:3], [30.0, -10.0, 50.0])
    np.testing.assert_allclose(npv.npv_at_facility_cost(s, 80.0)[:3], [60.0, 20.0, 80.0])
    assert np.isnan(npv.npv_at_facility_cost(s, 80.0)[3])
    s.loc[0, "capex_flowline_usd"] = 5.0
    with pytest.raises(ValueError, match="flowline"):
        npv.npv_at_facility_cost(s, 80.0)


def test_emv_pes_vs_facility_cost():
    t = npv.emv_pes_vs_facility_cost(make_summary(), [80.0, 100.0]).set_index(["layout_id", "facility_cost_usd"])
    r = t.loc[(1, 100.0)]
    assert r.n_cases == 2 and r.n_no_npv == 0
    assert r.emv_usd == pytest.approx(10.0) and r.capex_usd == pytest.approx(120.0)
    assert r.emv_over_capex == pytest.approx(10.0 / 120.0) and r.pes == pytest.approx(0.5)
    r = t.loc[(1, 80.0)]                                # NPVs 60 and 20
    assert r.emv_usd == pytest.approx(40.0) and r.capex_usd == pytest.approx(100.0) and r.pes == pytest.approx(1.0)
    r = t.loc[(2, 100.0)]                               # case 4 has no NPV: left out and counted
    assert r.n_cases == 1 and r.n_no_npv == 1 and r.emv_over_capex == pytest.approx(50.0 / 140.0)
    # all cases as one group
    a = npv.emv_pes_vs_facility_cost(make_summary(), [100.0], group_col=None).iloc[0]
    assert a.n_cases == 3 and a.emv_usd == pytest.approx(70.0 / 3) and a.pes == pytest.approx(2 / 3)


def test_plot_npv_cdf(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    fig = npv.plot_npv_cdf(make_summary(), 80.0, out_png=str(tmp_path / "cdf.png"))
    assert (tmp_path / "cdf.png").exists()
    labels = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    # layout 1 at facility 80: NPVs 60 and 20 (mean 4e-5 M$), both profitable; layout 2: one case
    assert labels[0].startswith("Layout 1: EMV 0.0 M$, PES 1.00 (n = 2)")
    assert labels[1].endswith("(n = 1)")
