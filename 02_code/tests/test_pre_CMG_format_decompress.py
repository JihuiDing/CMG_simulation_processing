"""Tests for pre_CMG_format_decompress.CMG_format_decompress (CMG 'N*value' run-length format)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pre_CMG_format_decompress import CMG_format_decompress  # noqa: E402


def test_decompress_runs_and_exponents(tmp_path):
    f = tmp_path / 'p.dat'
    f.write_text("** comment line\n*POR *ALL\n3*0 0.12 2*6.566e-05 1.5E-7 4*1 -2.5e+01\n")
    out = CMG_format_decompress(f)
    expected = [0, 0, 0, 0.12, 6.566e-05, 6.566e-05, 1.5e-7, 1, 1, 1, 1, -25.0]
    assert out.dtype == np.float64
    np.testing.assert_allclose(out, expected, rtol=0, atol=0)


def test_decompress_skips_eclipse_and_inline_comments(tmp_path):
    # before 2026-10-26 the Petrel GRDECL header '-- Date : Wednesday, July 08 2026' added 8 and 2026
    f = tmp_path / 'f.GRDECL'
    f.write_text("-- Date        : Wednesday, July 08 2026 16:17:57\n"
                 "FAULTS                                 -- Generated : Petrel\n"
                 "-- Property name in Petrel : Faults\n"
                 "  3*-999 2*1 -999 ** a CMG comment 5\n  1 /\n")
    assert CMG_format_decompress(f).tolist() == [-999, -999, -999, 1, 1, -999, 1]


def test_decompress_regression_exponent_after_star(tmp_path):
    # before 2026-10-21 '2*6.566e-05' was read as 6.566 (the exponent was dropped)
    f = tmp_path / 'p.dat'
    f.write_text("2*6.566e-05\n")
    assert CMG_format_decompress(f).max() < 1e-4
