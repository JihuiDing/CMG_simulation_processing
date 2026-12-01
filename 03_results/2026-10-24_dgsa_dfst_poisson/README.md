# Why Poisson's ratio ranks high in the dFST DGSA (DGSA_select_params2)

Question (human, 2026-10-24): physical reasons for Poisson's ratio (PR) to be the second most sensitive parameter of the DGSA on dFST (all layouts).

## Files
- `reproduce_user_dgsa.py` -> `variants_params2.csv`: the human's DGSA package (raw/DGSA-main, Stanford-Mineral-X) with the human's settings on dFST_max of the four layouts, then one setting changed at a time.
- `dgsa_check.py`: first own DGSA (k-medoids, k = 3, on the dFST responses of all layouts; L1 CDF distance / bootstrap 95 % quantile, max over clusters). Run on params2 and, with the paths changed, on DGSA_select_params.
- `cell_mechanism.py` -> `max_dfst_cell_changes.csv`: 12 random usable cases per layout; at the cell of the maximum dFST: change of pressure, temperature, mean horizontal and vertical effective stress, fault normal stress and shear stress (2030 -> 2060), and dFST split into its shear part (dtau / sn0) and its normal part (-FST0 dsn / sn0).

## Results
- Own DGSA, params2: P_mean first (3.6-4.5), then THEXPCOEF (2.1-3.5) and PR (1.65-2.8), whatever the response set (dFST_max per layout, or fault0 + fault1 per layout; raw or standardized). PR's high rank is reproduced. THEXPCOEF differs from the human's chart because of the response scaling (next point), not the labels. On DGSA_select_params (seed 11, v7), PR is lower (0.7-1.5) and THEXPCOEF second (1.8-2.6).
- Human's chart reproduced exactly with the DGSA package (MinMax-scaled responses, Euclidean distance, k-medoids k = 3, n_rep 5, seed 100, quantile L1, mean over clusters, 3000 draws): P_mean 3.55, PR 1.71, Temp_grad 0.80, THEXPCOEF 0.32, with 197 complete parameter sets.
- The THEXPCOEF rank depends on the response scaling: 0.32 (rank 19) with MinMax, 1.49 (rank 2) on raw responses, 1.84 (rank 2) on z-scores, 1.46 (rank 3) with MinMax and k = 4. Max instead of mean over clusters does not change it (0.38); the clustering seed has no effect. PR stays in the top 3 in every variant (1.24-2.99).
- Cause: S01/S02 dFST_max have long tails (max 0.17 / 0.27 vs medians 0.04), so MinMax shrinks their variance share from 0.31 / 0.64 (raw) to 0.14 / 0.11, while S03 / S04 (range 0.03 / 0.02) rise from 0.03 / 0.02 to 0.28 / 0.46. THEXPCOEF acts mainly in S01/S02 (Spearman +0.45 / +0.38, vs +0.21 / +0.11 in S03 / S04), so with MinMax the clusters hardly differ in THEXPCOEF (cluster medians 8.3-8.7e-6), whereas on raw responses they do (7.7-9.3e-6). PR separates the MinMax clusters (medians 0.23 / 0.30 / 0.32) because the low-porosity cluster with high S03/S04 dFST also has low PR.
- Spearman of PR with dFST_max: S01 +0.30, S02 +0.26, S03 +0.09, S04 -0.25 (partial on P_mean rank similar). The sign depends on the layout, which a cluster-based DGSA over all layouts picks up as sensitivity.
- 24 of 48 maximum cells are in the overburden (k 1-4, PR fixed at 0.25 there), with zero pressure change and |dT| < 0.3 C. Their dFST comes from stress transfer from the reservoir below: the normal stress falls by 0.2-1.6 MPa. At the same cell, dFST rises with the reservoir PR: 90-73-2 (S03/S04, n = 11) Spearman 0.71, mean 0.0041 (low-PR half) vs 0.0084 (high-PR half); 79-108-3 (S01/S02, n = 6) Spearman 0.93, 0.037 vs 0.056.
- Reservoir cells reached by the cold front (S01/S02, k 12-19, dT -5 to -22 C) hold the largest dFST (0.05-0.15), with the mean horizontal effective stress falling by 1-3.8 MPa.
- In S04 the maximum switches between a depleting reservoir-top cell near a producer (71-148-5, dp -1 to -2.6 MPa) in the low-PR cases and the overburden cell 90-73-2 in the high-PR cases; that switch gives the negative S04 correlation. Its mechanism is not pinned down.

## Interpretation
- Lateral roller boundaries make the reservoir deform close to uniaxial strain. A temperature change dT then gives a horizontal stress change E beta dT / (1 - PR) and a vertical strain beta dT (1 + PR) / (1 - PR). Over PR 0.2-0.4, these factors grow by x1.33 and x1.56. The pore-pressure stress path PR / (1 - PR) grows by x2.7.
- E spans only 30-35 GPa (+-8 %), so its factor varies little and E ranks low. The rank reflects the sampled range as much as the physics.
- The overburden cells feel the reservoir's contraction through the cap rock, which explains why their dFST grows with the reservoir PR although nothing changes locally.

## Open
- Choose the response scaling for the dFST DGSA: the four columns share one unit, so raw responses (weight where dFST is large) or z-scores (each layout equal) avoid MinMax's dependence on the single most extreme case per layout.
- Decide whether the overburden fault cells (k 1-4) belong in the objective; `k_range` of the dFST scripts restricts the layers.

## Response choice: per fault or maximum of the two faults (`faults_vs_max.py` -> `faults_vs_max_params2.csv`)
- Fault1 holds the maximum in 100 / 100 / 95 / 94 % of the sets (S01-S04), so dFST_max is almost fault1 alone. Fault0 is small (median 0.002-0.006 vs fault1 0.042-0.045 in S01/S02) and partly controlled by other parameters (S01 fault0: P_mean -0.50, fault1: +0.60).
- DGSA top 4 (P_mean, THEXPCOEF, PR, Temp_grad) are the same for the 8 per-fault columns under every scaling and for the 4 max columns with raw or z scaling; only max + MinMax differs (THEXPCOEF rank 19). Below rank 4 the values sit near 1 and the order shifts with the choice.
- With raw responses, the per-fault set gives nearly the max-set values (fault0 adds little variance); with MinMax or z, fault0 gets the same weight as fault1 although it rarely sets the objective.
- Recommendation: the maximum per layout, raw (one unit), as it is the quantity the optimization minimizes; per-fault DGSA, run separately per fault, as a diagnostic of what loads each fault.

## Added 2026-10-26: where the maxima sit by layer (all 797 usable params2 runs)
- Max dFST cell, fault0: underburden k21-23 56 % (32 % in k=23, the layer on the fixed bottom boundary), reservoir 23 %, overburden 21 %.
- Max dFST cell, fault1: overburden 55 %, reservoir 41 %, underburden 4 %; 21 % at the k=4/5 reservoir-overburden interface.
- Max FST cell: k=1 (top layer, free top face) in 99 % (fault0) and 39 % (fault1) of runs.
- With over- and underburden in the objective (human's design choice), the boundary layers k=1 and k=23 carry many maxima. A domain-extension test (more layers above and below) is needed before trusting them, or the boundary layers are left out of the metric.

## Added 2026-10-26: lateral sides and cell sizes
- No fault cell lies within 22 cells of a lateral side: fault0 spans i 23-43, j 76-195; fault1 i 41-93, j 52-218. Max-dFST cells sit >= 1.1 km (fault0) and >= 2.3 km (fault1) from the nearest side; max-FST cells >= 0.88 km (fault0, west side) and >= 1.6 km (fault1).
- Layers 1 and 23 are thick (cell-centre spacing to the next layer 194 m and 84 m, vs 9-15 m inside); the lateral cell size varies (dx 15-113 m, dy 45-54 m), so cell counts are not fault areas.

## Added 2026-10-26: area-integrated dFST, worked example (`area_integral_example.py` -> `area_integral_example.csv`)
- I = sum over fault cells of max(dFST, 0) x a, with dFST below 1e-4 set to 0, and fault area per cell a = V / (|nx| dx + |ny| dy + |nz| dz) (mean plane area per crossed cell; dx, dy, dz from sr3 `GRID/BLOCKSIZE`, interleaved per cell, all cells).
- Layer thickness at i 50, j 100: k1 366 m, k2-4 13.6 m, reservoir 15.1 m, k21-22 8.9 m, k23 160 m.
- Fault area from the formula: fault0 3.95 km2, fault1 5.95 km2. Layer 1 holds 13-14 % and layer 23 12-14 % of each fault's area.
- Cases 59 (S01), 235 (S02), 430 (S03), 606 (S04):
  - Fault1 I: 0.0156, 0.0321, 0.0016, 0.0019 km2. Same layout order as the max dFST, but a wider spread between S01/S02 and S03/S04.
  - Share of I in layers 1 + 23: fault1 5-29 %, fault0 17-63 % (k23 alone up to 40 %).
  - The max dFST is not in k1/k23 in these four cases.
- Excluding k1 and k23 removes most of the confining rock on the faults: only about 41 m of overburden (k2-4) and 18 m of underburden (k21-22) remain. If slip in over- and underburden is to be assessed, these layers need refining (and the domain extending), not only excluding.
- Not yet checked: whether the Petrel fault zone is one cell wide per crossing (the area formula assumes it). Compare the fault area with the Petrel fault surface area.

## Added 2026-10-26: I vs I / loaded area, noise floor 1e-5 to 1e-2 (layers 2-22; `area_integral_eps.py` -> `area_integral_eps_noise_floor.csv`)
- I changes by <= 15 % between floors 1e-5 and 1e-3 (fault1 S01 0.0144 -> 0.0143 km2, S03 0.0015 -> 0.0013).
- I / loaded area depends strongly on the floor. Fault1 S03 goes 0.0015 (1e-5), 0.0016 (1e-4), 0.0031 (1e-3), 0.0133 (1e-2); S04 behaves the same. At 1e-2, S03/S04 (0.013) almost equal S01 (0.015), from a loaded patch of 0.006-0.013 km2.
- I / loaded area is not monotone: loading extra fault area at small dFST lowers it. I = (I / loaded area) x loaded area, so I keeps both intensity and extent.
