# Does the porosity co-kriging surface create an NPV vs I_ΔFST trade-off? (2026-10-26)

Question: `raw/from_Petrel/261026_porosity_trend_map/261026_surface_JD_Output` (Irap classic ASCII, 50 m, 140 x 251 nodes, MGI M34) is the secondary variable used to co-krige porosity in Petrel. Does it make NPV and the area-integrated ΔFST (I_ΔFST) conflict in the well-placement problem; if not, what change would?

## What the surface is
- Values -0.14 to -0.065, defined on 17,165 nodes = the reservoir polygon (the undefined region matches the zero-porosity region of the realizations on 97 % of the cells). It is the negative of a porosity trend: the ensemble mean of 20 realizations (layers 5-20, the reservoir) correlates with it at r = -0.985 (per layer -0.95 to -0.97).
- Pattern: high porosity (0.12-0.14) in the west next to fault0 and in the south, far from both faults; lowest (0.07-0.08) east of fault1. Around the wells it falls from 0.11 (west) to 0.09 at fault1. Mean -porosity by distance to fault1: 0-1 km 0.100, 1-2 km 0.103, 2-5 km 0.120; corr(porosity trend, distance to fault1) = +0.55.
- Permeability follows porosity in the realizations: log10 k = -3.0 + 53 φ (r 0.95), so φ 0.09 → 56 md, 0.11 → 650 md. The porosity trend is therefore also the permeability (and NPV) trend.

## Answer: no trade-off with this surface
The best rock is away from fault1, which is the fault that carries most of the ΔFST. Good rock and low fault loading pull the layout in the same direction, so the two objectives are aligned, as the params2 batch already shows (197 complete sets):

| layout | mean NPV (MM$) | mean I_ΔFST (km²) |
|---|---|---|
| S01 | 83 | 0.015 |
| S02 | 100 | 0.019 |
| S03 | **136** | **0.002** |
| S04 | 27 | 0.002 |

S03 is the best in both. The best-NPV layout is S02 or S03 in every set, the lowest-I layout S03 or S04; S03 is both in 32 % of the sets, and no set has a layout that is best in NPV and worst in I. A GA on this field would find the "far from fault1, in the good rock" corner without a Pareto front (the trivial case discussed in `2026-10-24_dgsa_layout_as_parameter/`).

## Modified surfaces (only V4 is kept as a file, see below)
All variants share the original grid, header and undefined nodes (the Irap grid writer reproduced the original file byte for byte); mean of the defined nodes kept at -0.1055, so the sampled P_mean/P_std still set the porosity level. Only the spatial pattern changes. `-S` below means the porosity trend.

| file | change | corr(φ trend, dist fault1) | φ trend by distance to fault1: 0-0.3 / 0.3-0.6 / 0.6-1 / 1-2 / 2-5 km | comment |
|---|---|---|---|---|
| original | - | +0.55 | 0.100 / 0.101 / 0.100 / 0.103 / 0.120 | good rock away from fault1 |
| `261026_surface_V1_fault1_halo` | original + damage-zone halo along fault1, Gaussian, L 600 m, amplitude 0.03 | -0.04 | 0.120 / 0.110 / 0.098 / 0.095 / 0.112 | the south high (far from both faults) remains, so a GA can still escape the trade-off |
| `261026_surface_V2_fault1_controlled` (**recommended**) | regional trend (1 km smoothing) replaced by exp(-d_fault1 / 1500 m); the small-scale residual kept; std restored to the original 0.0137 | -0.75 | 0.126 / 0.117 / 0.108 / 0.096 / 0.094 | porosity, permeability and NPV all improve toward fault1; the only way to lower I is to give up rock quality |
| `261026_surface_V3_both_faults_controlled` | as V2 with the distance to the nearer of the two faults, L 1200 m | -0.18 (fault1), -0.65 (fault0) | 0.120 / 0.110 / 0.102 / 0.096 / 0.108 | both faults are "good rock"; fault0 becomes part of the trade-off too, the centre between them is the poor rock |
| `261026_surface_V4_asymmetric_damage_zones` | damage zones on both faults, wider and stronger on fault1 (the longer fault): 0.03 exp(-d1/1500 m) + 0.015 exp(-d0/700 m), residual kept, std restored | -0.36 (fault1), -0.52 (fault0) | 0.120 / 0.113 / 0.104 / 0.096 / 0.103 | fault1 zone φ 0.120, fault0 zone 0.113, >1 km from both 0.094: the fault0 zone is an intermediate option on the front, not an escape |

Geological reading of V2/V3: a fault damage zone with fracture-enhanced porosity/permeability, which is a common target for geothermal wells and the classic reason an injector ends up near a fault. V2 is the clearest trade-off. **Files (2026-10-27):** only `261026_surface_V4_asymmetric_damage_zones_points` is kept, with its `.crsmeta.xml` (copy of the original CRS companion). It is in the Irap classic *points* format (x y z, z = +porosity trend = -surface, 17,165 lines, same nodes and order as `raw/from_Petrel/261026_porosity_trend_map/261026_surface_JD_Output2`), because a surface exported from Petrel as an Irap grid does not import back correctly; the surface has to be converted to points in Petrel and exported as Irap points (`notes.txt` in the raw folder; uncheck 'negate z' on import). The writer reproduces the Petrel point export of the original exactly. The grid-format files of V1-V4 and the point files of V1-V3 were removed; `04_modified_surfaces.py` and `05_v4_asymmetric_damage_zones.py` regenerate them if needed.

Why V4: in params2 fault0 carries 3-4x less I than fault1 at the same injector distance (S03/S04: 0.0004 vs 0.0014-0.0019 km²; fault0 dips 38° / azimuth 108°, fault1 44° / 80°), so with equal halos (V3) the GA would take the fault0 zone, the same rock at a quarter of the loading, and the front would be shallow. V4 makes fault1's zone the best rock, which is also what damage-zone scaling with fault length suggests (fault1 5.96 km², fault0 3.95 km²). V2 remains the strongest single trade-off, V4 the most realistic one with a real front; V3 is realistic but shallow. Script `05_v4_asymmetric_damage_zones.py` (computes V4 and writes the point file), maps `surface_V4.png` and `surface_V4_no_wells.png`.

Maps: `surface_maps.png` (original, mean porosity layer 10, faults and S01-S04 wells), `surface_variants.png` (original and the three variants, same colour scale).

## Caveats
- The surface is the trend only; how strongly a realization follows it depends on the co-kriging correlation coefficient set in Petrel and on the sampled P_mean/P_std, AC, AZ. Porosity, not permeability, is co-kriged; permeability follows through the poro-perm transform.
- New realizations mean a new DGSA batch; the params2 responses do not transfer. For a quick check before the full batch, 2 layouts x 20 sets on the new surface (S03 and an injector-near-fault1 variant) are enough to see whether the trade-off appears.
- The trade-off strength is set by the amplitude (0.03 in surface units = 0.03 porosity = about x30 in permeability over the halo) and the decay length; both are inputs in `04_modified_surfaces.py`.

Scripts: `01_surface_vs_porosity.py` (read the Irap grid, interpolate on the model grid, correlation with the realizations), `02_maps.py`, `03_layout_npv_I.py`, `04_modified_surfaces.py` (round-trip check, V1-V3, maps; writes grid files to `OUT`, which points at the session scratchpad). V4's caveat: its 1500 m / 700 m zone widths are 5-10x wider than fracture damage zones (tens to a few hundred m); km-scale fault-related trends in the Vienna Basin are hanging-wall facies/thickness trends and one-sided. Treat V4 as a fault-related reservoir-quality trend built to create the trade-off, defensible if the reservoir is the fractured Triassic carbonate basement, not if it is Miocene clastics (where faults in porous sandstone usually reduce permeability near the core).
