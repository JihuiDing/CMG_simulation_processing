# DGSA_select_params2 (two-way recycling run): the 3 runs that did not finish

Date: 2026-10-24. Check (Sherlock job 49298276): 797 of 800 usable; all sr3 intact. Largest mismatch of a finished case 3.96 % (S02); the S04 mismatch problem of the one-way run is gone. Script `params2_failed.py`.

| case | layout | realization (P_mean pct, perm pct) | failed | field rate at failure (inj / prod, m3/d) | wells at failure | last time steps |
|---|---|---|---|---|---|---|
| 317 | S02 | 358 (15, 18) | 2046-04 | 16,820 / 16,840 | injectors 1 and 3 at max BHP, INJ2 at the 10,000 m3/d cap | 365-day steps, 1 Newton iteration each, then failure |
| 601 | S04 | 242 (3, 1) | 2044-08 | 2,290 / 2,290 | all producers at min BHP, injectors below max | 8-46-day steps, 1-4 iterations |
| 746 | S04 | 387 (8, 9) | 2051-02 | 3,470 / 3,470 | all producers at min BHP, injectors below max | 288-365-day steps, 1 iteration each |

All three: FATAL "Too many consecutive timestep cuts. Convergence not achieved." (same as cases 601/783 of the first DGSA batch). Cumulative injection and production balanced at failure (mismatch in the check comes from the 2030 FIELD block only). The same parameter sets ran to 2060 in the three other layouts (mismatch <= 0.6 %). Realization 242 failed in layout S04 in both DGSA batches, with different CMG parameters (seed 11 and seed 968).

Interpretation: tight realizations (P_mean percentile 3-15); the failures come suddenly on large time steps (288-365 days) with calm wells, no gradual collapse, so a Newton divergence of the coupled flow-geomechanics step is the likely cause rather than a physical event. Candidate remedy (untested): a smaller `*DTMAX` (e.g. 90-180 days instead of 365) for these cases, checked on 1-2 good cases for unchanged results; or exclude 3 of 800 (they are among the poorest cases, so excluding biases the low end slightly).
