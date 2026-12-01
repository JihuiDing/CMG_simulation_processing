# Check of the recomputed JD_geothermal_coor_faultid_dip_area.npy (dip, dip azimuth, area)

Question (human, 2026-10-26): the file was recomputed with post1_extract_grid_coor_faultid_dip_area.ipynb (all steps in place, overwrite = True). Is it correct, and are the dips consistent with the statistics?

## File checks
- Shape (139, 248, 23, 7). Columns 0-3 (x, y, z, fault id) are identical to the earlier `JD_geothermal_coor&fault&dip.npy`; dip and dip azimuth differ by at most 3e-14 deg.
- All 7 columns are identical to a separate end-to-end build into a scratch folder.
- Dip, dip azimuth and area are NaN exactly where the fault id is NaN.
- Fault areas: fault0 3.953 km2, fault1 5.956 km2.

## Dip statistics (fault0 / fault1)
| | dip (deg) | dip azimuth (deg) |
|---|---|---|
| `raw/from_Petrel/JD_geothermal_fault_strike_dip.csv` | 38.40 / 43.81 | 107.98 / 80.40 |
| mean over the fault cells (azimuth: circular mean) | 38.36 / 43.78 | 108.06 / 80.43 |
| area-weighted mean over the fault cells | 38.74 / 43.88 | 107.50 / 82.60 |
| mean of the Petrel face records | 38.39 / 43.81 | 107.88 / 80.41 |
| 5th-95th percentile over the cells | 34.0-45.5 / 34.0-55.2 | 94.8-119.6 / 63.0-101.8 |

The csv strikes (17.98, 350.4) equal the dip azimuth - 90.

## Geometry checks
- Local plane fits: a plane fitted to the Petrel fault-surface points within 300 m of each fault cell (at least 20 points; 6382 of 6394 and 9980 of 10028 cells) against the cell's values:

  | | fault0 | fault1 |
  |---|---|---|
  | dip, median difference | +0.06 deg | +0.00 deg |
  | dip, median / P95 of the absolute difference | 0.23 / 1.21 deg | 0.36 / 1.87 deg |
  | azimuth, median difference | -0.05 deg | +0.13 deg |
  | azimuth, median / P95 of the absolute difference | 1.52 / 6.58 deg | 0.82 / 3.04 deg |

  This also confirms that the azimuth is the down-dip direction.
- Distance from a cell centre to the nearest fault-surface point: median 14-15 m (layers 2-22: 13-14 m; k1: 55-61 m; k23: 20-34 m, the thick layers).
- One plane through a whole fault does not fit:
  - fault0: dip 42.5, rms 55 m;
  - fault1: dip 78.8 deg, rms 159 m; its strike turns by about 40 deg (azimuth P5-P95 63-102 deg).
  
  A global plane is therefore no test of the per-cell values. The earlier docstring note in post_delta_cfs.py ("fault 0 cell centres fit a plane dipping 38.0 deg") was replaced by the local check.

## Conclusion
The recomputed file is correct: it reproduces the earlier file, the mean dips and azimuths match the Petrel statistics within 0.1 deg (cell means), and each cell's dip and azimuth agree with the local fault surface.
