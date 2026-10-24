# Why the SH azimuth ranks 3rd in the DGSA of DGSA_select_params

Date: 2026-10-22. Inputs: `0_DGSA_select_params_DGSA_params_responses.csv`. Script: `shazi_check.py` (responses, initial stress on the faults); the confounding check is summarized below.

## Facts
- `SH_azi_deg` is sampled over 158-178 deg only (20 deg). Fault 1 (median strike 351 deg, dip 44) is 7-13 deg from SH; fault 0 (strike 19, dip 38) 21-41 deg.
- Initial effective shear-to-normal stress on the median fault planes (mid-reservoir, from the sampled gradients): fault 1 0.34-0.42, fault 0 0.26-0.34 (mu = 0.55). It does not correlate with the dCFS of either fault in any layout (|Spearman| <= 0.12).
- Raw Spearman of SH_azi with NPV/energy: +0.17 to +0.23 (all layouts); with max dCFS: -0.16 to +0.16.
- In this 200-set design SH_azi is correlated by chance with P_mean (Spearman +0.17; next HCAP +0.14). The lowest SH_azi quintile has median P_mean 0.087 vs 0.102 for the rest. P_mean is the dominant input (Spearman with NPV 0.85-0.89).
- Rank regression of each response on all 22 inputs: SH_azi coefficient for NPV +0.06 (t = 2.0) S01, +0.05 (t = 1.8) S02, about 0 in S03/S04; for max dCFS +0.02/+0.02/-0.05 (|t| <= 1.2) in S01-S03 and -0.15 (t = -2.3) in S04 (that model explains only 35 % of the S04 dCFS ranks).

## Interpretation (revised 2026-10-22)
- SH_azi is the input most correlated with P_mean (+0.175; next PRES_init -0.099, Zmin +0.098). For 200 sets and 231 pairs this size is expected by chance (largest chance |rho| about 0.21), so the design is not faulty; it matters only because P_mean dominates the responses.
- Control: the distribution shift between the lowest-P_mean third and the rest (Kolmogorov-Smirnov distance, a proxy for DGSA's cluster-wise comparison) is about the same for PMax (0.186) as for SH_azi (0.193), yet PMax scores about 0.49 in the human's DGSA vs 1.05 for SH_azi. Confounding with P_mean therefore does not explain all of SH_azi's score.
- The rank regression finds small direct SH_azi effects (NPV S01/S02 t about 2; max dCFS S04 t = -2.3). A DGSA pooled over NPV and dCFS of four layouts can add such small consistent effects.
- Conclusion: SH_azi's score is probably a mix of a small direct effect and an inherited part from P_mean; these data cannot apportion it. (An earlier version of this note said "mostly a sampling artifact"; that was too strong.) Physically a large effect is still not expected: the 20 deg range barely changes the initial shear ratio on the faults, and porosity depends on mean stress (`*GCOUPLING 2`), which the azimuth does not change.

## Checks to confirm
- Stratified permutation test (decisive): shuffle SH_azi within about 10 P_mean groups, rerun DGSA 200 times; the observed score above the 95th percentile of that null means a direct effect.
- Outer bootstrap of the 200 sets for confidence intervals of every score.
- Conditional DGSA / interactions with P_mean, or DGSA on the residual responses after removing the P_mean effect.
- A design with more sets, or one that decorrelates the inputs (a Latin hypercube optimised for low correlation), reduces such chance correlations.

## Can the SH azimuth act on NPV physically? (2026-10-22, `azi_init_check.py`, `initial_state_vs_SH_azi.csv`)

The human's separate DGSA runs give SH_azi 0.93 (CI 0.75-1.12) on NPV and 0.73 on dCFS, so the signal is in NPV. Paths checked in the model:
- Rock model is linear elastic in practice (`*COHESION 1E+10` kPa, no yield), so the stress change from pressure and temperature does not depend on the initial stress, and the azimuth of the initial stress cannot change it.
- Porosity (`*GCOUPLING 2`) depends on the total mean stress, which is invariant to rotating the horizontal stresses; permeability is not stress-coupled; the fault transmissibility multipliers are fixed inputs.
- Initial state (30 S03 cases spanning 158-178 deg): pressure at the reference depth equals PRES_init within 0.3 kPa in every case (hydrostatic gradient 9.5-9.6 kPa/m), initial POROS/input porosity = 1.0003-1.0005 in every case, mean reservoir stress rho = +0.09 with SH_azi, injector rate rho = +0.12.

Conclusion: in this model there is no physical path from SH_azi to flow or heat, hence none to NPV. Its NPV sensitivity (0.93, interval crossing 1) is statistical: the chance correlation with P_mean and noise. The only physical channel is the shear resolved on the faults (dCFS), where the 20 deg sampled range gives 0.73, below the threshold.

## Physical effect of SH_azi on dFST (2026-10-22, `azi_dfst_rotation.py`, `dfst_vs_rotated_SH_azi.csv`)

dFST = FST(S0 + dS) - FST(S0). The stress change dS does not depend on the initial stress (linear-elastic rock), but dFST does, through the initial state: to first order dFST = (s0 . dtau - FST0 x dsigma_n') / sigma_n0', with s0 the initial shear direction on the plane, FST0 the initial ratio and sigma_n0' the initial effective normal stress, all of which rotate with SH. Fault 1 strikes 351 deg, within 7-13 deg of SH, so small rotations change s0 and FST0 there.

Test: for 5 cases (S01 x2, S02, S03, S04), the initial tensors of every fault cell were rotated about the vertical axis to SH_azi = 158, 163, 168, 173, 178 deg, the simulated dS kept, and the max dFST recomputed (the value at each case's own azimuth reproduces the dFST summary).
- Max dFST changes by 0-6 % of its value over the full 158-178 deg range in S01, S02 and S04, and by 13 % in S03; it increases with azimuth in all five. Over the same range the max FST0 of fault 1 falls by about 0.01 and that of fault 0 rises by about 0.03.
- For comparison, the P10-P90 spread of max dFST across the 200 parameter sets is 93-209 % of the median; Spearman of max dFST with SH_azi is +0.14 / +0.16 / +0.06 / -0.11 (S01-S04).

Conclusion: the azimuth has a real but small physical effect on dFST (a few percent, up to about 13 % in S03), much smaller than the effect of the other inputs; a DGSA score above 1 for dFST would therefore again be mostly statistical. A wider sampled azimuth range would make the effect larger.
