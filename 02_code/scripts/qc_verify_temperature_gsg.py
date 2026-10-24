"""Verify TEMP property files extracted from the Petrel TEMPERATURE.GSG files.

For each <case>_TEMP.dat:
- active cells must equal the realization's TEMPERATURE.GSG values (placed with ACTID and the
  j reversal done here independently of the pipeline), and Temp_grad * Z + temp_surface
- inactive cells must be 0
Writes one row per realization to out_csv.

Usage:  python qc_verify_temperature_gsg.py <properties_dir> <realizations_dir> <actid_finit> <sampled_params_csv> <coor_npy> <out_csv>
"""
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pre_extract_properties_from_finit import extract_properties_from_finit  # noqa: E402
from pre_extract_properties_from_gsg import read_gsg  # noqa: E402

NI, NJ, NK = 139, 248, 23
TEMP_SURFACE = 11.0


def decompress(path):
    vals = []
    for tok in path.read_text().split():
        if "*" in tok:
            n, v = tok.split("*")
            vals.extend([float(v)] * int(n))
        else:
            vals.append(float(tok))
    return np.array(vals)


def to_cmg_order(petrel_flat):
    # Petrel flat order (i fastest, j north->south, k) -> CMG order (j reversed)
    return petrel_flat.reshape(NK, NJ, NI)[:, ::-1, :].ravel()


def main(prop_dir, real_dir, actid_finit, params_csv, coor_npy, out_csv):
    prop_dir, real_dir = Path(prop_dir), Path(real_dir)
    actid = extract_properties_from_finit(actid_finit, ["ACTID"])["ACTID"].astype(int)
    active_petrel = np.zeros(NI * NJ * NK, dtype=bool)
    active_petrel[actid - 1] = True
    active = to_cmg_order(active_petrel)
    df = pd.read_csv(params_csv, skiprows=4)
    df = df[pd.to_numeric(df["Temp_grad"], errors="coerce").notna()]
    grads = {n.upper(): float(g) for n, g in zip(df["Parameter"], df["Temp_grad"])}
    z = np.load(coor_npy)[..., 2].transpose(2, 1, 0).ravel()          # CMG order

    rows = []
    for f in sorted(prop_dir.glob("*_TEMP.dat"), key=lambda p: int(p.name.split("_")[2])):
        case = f.name[: -len("_TEMP.dat")]
        t = decompress(f)
        row = {"case": case, "nul_bytes": f.read_bytes().count(b"\x00"), "n_values": t.size}
        gsg = read_gsg(real_dir / case / f"{case}_TEMPERATURE.GSG", expected_count=actid.size)
        exp_gsg = np.zeros(NI * NJ * NK)
        exp_gsg[actid - 1] = gsg
        exp_gsg = to_cmg_order(exp_gsg)
        g = grads[case]
        row.update(
            temp_grad=g,
            n_nonzero=int(np.count_nonzero(t)),
            inactive_all_zero=bool(np.all(t[~active] == 0)),
            max_diff_vs_gsg=float(np.abs(t - exp_gsg).max()),
            max_diff_vs_equation_active=float(np.abs(t[active] - (g * z[active] + TEMP_SURFACE)).max()),
            temp_min_active=float(t[active].min()), temp_max=float(t.max()))
        ok = (row["nul_bytes"] == 0 and t.size == NI * NJ * NK and row["n_nonzero"] == actid.size
              and row["inactive_all_zero"] and row["max_diff_vs_gsg"] == 0 and row["max_diff_vs_equation_active"] < 1e-4)
        row["status"] = "OK" if ok else "FAIL"
        rows.append(row)
        print(case, row["status"], f"vs GSG {row['max_diff_vs_gsg']:.1e}, vs equation {row['max_diff_vs_equation_active']:.1e}", flush=True)

    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main(*sys.argv[1:7])
