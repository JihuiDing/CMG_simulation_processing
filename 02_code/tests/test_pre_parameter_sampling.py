"""Tests for the importance sampling in pre_parameter_sampling.py.

Run from the repo root with:  python -m pytest 02_code/tests
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pre_parameter_sampling as ps  # noqa: E402

# target distributions hard-coded in IS_SH_azi_SH_uniform
AZI_LOW, AZI_HIGH = 300, 320
SH_LOW, SH_HIGH = 18 * 0.9, 18 * 1.1


def run_is(tmp_path, monkeypatch, n_samples, alpha=0.9, beta=0.9,
           proposal_SH_azi_low=319, proposal_SH_low=18 * 1.05, seed=0):
    """Run IS_SH_azi_SH_uniform and return its array at full precision
    (the csv is written with 4 decimals, too coarse for normalised weights)."""
    captured = {}
    real_savetxt = np.savetxt

    def capture(fname, X, *args, **kwargs):
        captured["X"] = np.array(X, copy=True)
        real_savetxt(fname, X, *args, **kwargs)

    monkeypatch.setattr(ps.np, "savetxt", capture)
    ps.IS_SH_azi_SH_uniform(
        random_seed=seed,
        name_prefix="test",
        output_file_path=Path(tmp_path),
        n_samples=n_samples,
        alpha=alpha,
        beta=beta,
        proposal_SH_azi_low=proposal_SH_azi_low,
        proposal_SH_low=proposal_SH_low,
        show_summary=False,
    )
    X = captured["X"]
    # columns: SH_azi_deg, q_SH_azi, SH_MPa/km (negative), q_SH, weights
    return X[:, 0], X[:, 1], -X[:, 2], X[:, 3], X[:, 4]


def test_proposal_pdf_matches_mixture(tmp_path, monkeypatch):
    alpha, beta, azi_pl, sh_pl = 0.9, 0.8, 319, 18 * 1.05
    azi, q_azi, sh, q_sh, w = run_is(tmp_path, monkeypatch, 500, alpha, beta, azi_pl, sh_pl)

    upper = azi >= azi_pl
    np.testing.assert_allclose(q_azi[upper], alpha / (AZI_HIGH - azi_pl))
    np.testing.assert_allclose(q_azi[~upper], (1 - alpha) / (azi_pl - AZI_LOW))

    upper = sh >= sh_pl
    np.testing.assert_allclose(q_sh[upper], beta / (SH_HIGH - sh_pl))
    np.testing.assert_allclose(q_sh[~upper], (1 - beta) / (sh_pl - SH_LOW))

    assert np.all(w > 0)
    assert np.isclose(w.sum(), 1.0)


def test_weights_recover_target_uniform(tmp_path, monkeypatch):
    # with correct weights, weighted estimates under the proposal match U(target)
    azi_pl, sh_pl = 319, 18 * 1.05
    azi, _, sh, _, w = run_is(tmp_path, monkeypatch, 200_000, 0.9, 0.9, azi_pl, sh_pl)

    assert np.sum(w * azi) == pytest.approx((AZI_LOW + AZI_HIGH) / 2, abs=0.2)
    assert np.sum(w * sh) == pytest.approx((SH_LOW + SH_HIGH) / 2, abs=0.05)
    assert np.sum(w[azi < azi_pl]) == pytest.approx((azi_pl - AZI_LOW) / (AZI_HIGH - AZI_LOW), abs=0.01)
    assert np.sum(w[sh < sh_pl]) == pytest.approx((sh_pl - SH_LOW) / (SH_HIGH - SH_LOW), abs=0.01)


# ---- merge_petrel_and_sampled_parameters ----
PETREL_CSV = """Ensemble name:,'test'
Number of realizations:,3
Number of parameters:,2

Parameter,Temp_grad,LOOP,RESULT(string)
Property id
Unit
JD_geothermal_10,0.0261181951353496,1,Complete
JD_geothermal_11,0.03,2,
JD_geothermal_12,0.0277625690481277,3,Complete
"""
SAMPLED_CSV = """E_kPa,PORO_file
3.45766e+07,JD_GEOTHERMAL_12_PORO.dat
3.15114e+07,JD_GEOTHERMAL_10_PORO.dat
"""


def write_inputs(tmp_path, petrel=PETREL_CSV, sampled=SAMPLED_CSV):
    (tmp_path / "petrel.csv").write_text(petrel)
    (tmp_path / "sampled.csv").write_text(sampled)
    return tmp_path / "petrel.csv", tmp_path / "sampled.csv", tmp_path / "out.csv"


def test_merge_pairs_by_realization_and_keeps_text(tmp_path):
    petrel, sampled, out = write_inputs(tmp_path)
    ps.merge_petrel_and_sampled_parameters(petrel, sampled, out)
    lines = out.read_text().splitlines()
    assert lines[0] == "Parameter,Temp_grad,RESULT(string),E_kPa,PORO_file"
    # order of the sampled file is kept, and digits are not reformatted
    assert lines[1] == "JD_geothermal_12,0.0277625690481277,Complete,3.45766e+07,JD_GEOTHERMAL_12_PORO.dat"
    assert lines[2] == "JD_geothermal_10,0.0261181951353496,Complete,3.15114e+07,JD_GEOTHERMAL_10_PORO.dat"


def test_merge_rejects_failed_or_missing_realization(tmp_path):
    petrel, sampled, out = write_inputs(tmp_path, sampled="E_kPa,PORO_file\n1,JD_GEOTHERMAL_11_PORO.dat\n")
    with pytest.raises(ValueError, match="not Complete"):
        ps.merge_petrel_and_sampled_parameters(petrel, sampled, out)
    petrel, sampled, out = write_inputs(tmp_path, sampled="E_kPa,PORO_file\n1,JD_GEOTHERMAL_99_PORO.dat\n")
    with pytest.raises(ValueError, match="No Petrel parameters"):
        ps.merge_petrel_and_sampled_parameters(petrel, sampled, out)


def test_merge_allows_listed_not_complete_realization(tmp_path):
    sampled = "E_kPa,PORO_file\n1,JD_GEOTHERMAL_11_PORO.dat\n2,JD_GEOTHERMAL_10_PORO.dat\n"
    petrel, sampled, out = write_inputs(tmp_path, sampled=sampled)
    df = ps.merge_petrel_and_sampled_parameters(petrel, sampled, out, allowed_not_complete=[11])
    assert df["Parameter"].tolist() == ["JD_geothermal_11", "JD_geothermal_10"]
    assert out.read_text().splitlines()[1] == "JD_geothermal_11,0.03,,1,JD_GEOTHERMAL_11_PORO.dat"   # RESULT kept as in Petrel
    # a not-Complete realization that is not listed still raises
    with pytest.raises(ValueError, match="not Complete"):
        ps.merge_petrel_and_sampled_parameters(petrel, sampled, out, allowed_not_complete=[12])


def test_merge_keeps_none_text(tmp_path):
    # Petrel writes RESULT 'None' for a failed run; it must not become an empty field
    petrel_csv = PETREL_CSV.replace("JD_geothermal_11,0.03,2,", "JD_geothermal_11,0.03,2,None")
    petrel, sampled, out = write_inputs(tmp_path, petrel=petrel_csv, sampled="E_kPa,PORO_file\n1,JD_GEOTHERMAL_11_PORO.dat\n")
    ps.merge_petrel_and_sampled_parameters(petrel, sampled, out, allowed_not_complete=[11])
    assert out.read_text().splitlines()[1] == "JD_geothermal_11,0.03,None,1,JD_GEOTHERMAL_11_PORO.dat"


def test_merge_rejects_missing_petrel_value(tmp_path):
    petrel_csv = PETREL_CSV.replace("JD_geothermal_11,0.03,2,", "JD_geothermal_11,,2,")
    petrel, sampled, out = write_inputs(tmp_path, petrel=petrel_csv, sampled="E_kPa,PORO_file\n1,JD_GEOTHERMAL_11_PORO.dat\n")
    with pytest.raises(ValueError, match="Missing Petrel parameter values"):
        ps.merge_petrel_and_sampled_parameters(petrel, sampled, out, allowed_not_complete=[11])


def test_merge_allows_all_not_complete(tmp_path):
    sampled = "E_kPa,PORO_file\n1,JD_GEOTHERMAL_11_PORO.dat\n2,JD_GEOTHERMAL_10_PORO.dat\n"
    petrel, sampled, out = write_inputs(tmp_path, sampled=sampled)
    df = ps.merge_petrel_and_sampled_parameters(petrel, sampled, out, allowed_not_complete='all')
    assert df["Parameter"].tolist() == ["JD_geothermal_11", "JD_geothermal_10"]   # 11 is not Complete, used anyway
    # missing Petrel values still raise with 'all'
    petrel_csv = PETREL_CSV.replace("JD_geothermal_11,0.03,2,", "JD_geothermal_11,,2,")
    petrel, sampled, out = write_inputs(tmp_path, petrel=petrel_csv, sampled="E_kPa,PORO_file\n1,JD_GEOTHERMAL_11_PORO.dat\n")
    with pytest.raises(ValueError, match="Missing Petrel parameter values"):
        ps.merge_petrel_and_sampled_parameters(petrel, sampled, out, allowed_not_complete='all')


def _names_csv(tmp_path, n):
    p = Path(tmp_path) / "names.csv"
    names = [f"JD_GEOTHERMAL_{r}_{k}.dat" for r in range(900, 900 + n) for k in ("PERMX", "PORO", "TEMP")]
    p.write_text("\n".join(names) + "\n")
    return p


def test_lhs_fixed_params_constant_and_stress(tmp_path):
    fixed = {"KVKH": 0.1, "SH_MPa/km": -8.68, "Sh_MPa/km": -5.25, "Sv_MPa/km": -13.09, "SH_azi_deg": 178}
    out = ps.latin_hypercube_sampling(
        random_seed=1, name_prefix="t", property_file_names_path=_names_csv(tmp_path, 10), output_file_path=tmp_path,
        n_samples=10, param_names=["PR", "THEXPCOEF_1/C"], lower_bounds=[0.2, 6e-6], upper_bounds=[0.4, 1.1e-5],
        property_list=["PORO", "PERMX", "TEMP"], ref_block_top_depth=2365.807, ref_block_bottom_depth=2383.534,
        show_results=False, fixed_params=fixed)["param_dataframe"]
    for k, v in fixed.items():
        assert (out[k] == v).all()
    assert out["PR"].between(0.2, 0.4).all() and out["PR"].nunique() == 10
    # LHS: one sample per tenth of each sampled range
    assert sorted(np.floor((out["PR"] - 0.2) / 0.02).astype(int)) == list(range(10))
    assert out["PORO_file"].tolist() == [f"JD_GEOTHERMAL_{r}_PORO.dat" for r in range(900, 910)]
    # SH at 178 deg: beta 88, sigma_x close to Sh, sigma_y close to SH (effective, negative), reference at mid depth
    assert np.allclose(out["sigma_z_ref"], 13.09 * (2365.807 + 2383.534) / 2)
    b = np.radians(2 * 88)
    sx = (-8.68 - 5.25) / 2 + (-8.68 + 5.25) / 2 * np.cos(b)
    assert np.allclose(out["sigma_x_grad"], sx)
    # same sampled columns as without the fixed parameters (fixed ones are not in the hypercube)
    ref = ps.latin_hypercube_sampling(
        random_seed=1, name_prefix="t2", property_file_names_path=_names_csv(tmp_path, 10), output_file_path=tmp_path,
        n_samples=10, param_names=["PR", "THEXPCOEF_1/C", "SH_MPa/km", "Sh_MPa/km", "Sv_MPa/km", "SH_azi_deg"],
        lower_bounds=[0.2, 6e-6, -9, -6, -14, 158], upper_bounds=[0.4, 1.1e-5, -8, -5, -12, 178],
        property_list=["PORO", "PERMX", "TEMP"], ref_block_top_depth=2365.807, ref_block_bottom_depth=2383.534,
        show_results=False)["param_dataframe"]
    assert not np.allclose(ref["PR"], out["PR"])  # a 6-d hypercube is a different draw: the seed scan must use d=2


def test_lhs_rejects_param_both_sampled_and_fixed(tmp_path):
    with pytest.raises(ValueError, match="both sampled and fixed"):
        ps.latin_hypercube_sampling(
            random_seed=1, name_prefix="t", property_file_names_path=_names_csv(tmp_path, 5), output_file_path=tmp_path,
            n_samples=5, param_names=["PR"], lower_bounds=[0.2], upper_bounds=[0.4], property_list=["PORO"],
            ref_block_top_depth=1.0, ref_block_bottom_depth=2.0, show_results=False, fixed_params={"PR": 0.3})
