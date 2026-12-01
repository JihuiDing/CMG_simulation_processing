# GA batch GA_run01_stage0_gen002, case62: well-control change for this case only (2026-11-04)

case62 = `L00107_P212` (layout L00107, realization JD_GEOTHERMAL_753). The template
(`JD_geothermal_base_model_v8.dat`) and every other case are unchanged.

## Problem

First run (job 51117272_62, 14:16): INJ1 (48, 100) at its max BHP (32101.3 kPa) from day 1 (~2,400 m3/d), PRO2 (63, 105)
at its min BHP. From timestep 19 (day 9.5) the two group targets, each recycling the other group's rate of the previous
step (`GCONP 'PRO-GRP' *RECYCLE` from INJ-GRP and `GCONI 'INJ-GRP' *RECYCLE` from PRO-GRP), swapped every timestep:
production / injection 2.07e4 / 2.23e4, then 2.23e4 / 2.07e4 m3/d. Each swap changed the pressure by ~500 kPa
(= `*NORM *PRESS 500`), so the timestep stayed at ~0.03 day. Cancelled at the 2 h limit (16:16) at day 36, step 884.
The other 4 realizations of L00107 (cases 61, 63-65) finished normally (57-72 steps, all wells at 10,000 m3/d).

## Change (case62.dat only, lines 323-325)

Removed the injector group target:

    **injectors also follow the producers
    *WPRODGROUP 'INJ-GRP' *FROM 'PRO-GRP'
    *GCONI 'INJ-GRP' *RECYCLE *WATER 1.0

(replaced by a 4-line comment). The producer group still recycles the injection (`*VRI_GROUP 'PRO-GRP' *FROM 'INJ-GRP'`,
`*GCONP 'PRO-GRP' *RECYCLE *WATER 1.0`), so production = injection; the injectors run on their own limits (max STW 10000,
max BHP). Expected: INJ1 at max BHP, INJ2/INJ3 up to 10,000 m3/d, producers ~2.2e4 m3/d in total.

Files: `case62_original.dat` (md5 b26c378deeed08a272d564a0683c855c, as generated), `case62_fixed.dat`
(md5 2fd766ae8d5e281bc2cc777d77bcea2b) = `GA_run01_stage0_gen002_dat_files/case62.dat` now.

To check after the rerun: Normal Termination, production = injection at every step, timestep count close to the other cases.
The batch setup check (`check_GA_batch.py`) will now report case62 as differing from the template: expected.

## Rerun (job 51135045, 16:34-16:48, with case172; post1 check job 51135050, 16:54)

- case62: Normal Termination after 15 min, 64 timesteps (cases 61/63 of the same layout: 56/68), 2030-01-01 -> 2060-01-01.
  Production = injection: 2.40e4 m3/d at the start, 2.21-2.23e4 in the first weeks, 1.99e4 m3/d in 2060 (injectors
  BHP-limited, injectivity falls as the reservoir cools); per-step difference at most 1.4% (first days), cumulative
  mismatch 0.05% (median of the batch 0.075%). One rate swap left (no oscillation). Wells at a limit: INJ1 from the start,
  INJ2 later at max BHP; PRO1, PRO2 at min BHP, PRO3 takes the rest.
- case172 (CMG license failure in the first run; dat unchanged): job 51133536 cancelled at 16:31 before finishing, job
  51135045 Normal Termination after 15 min, 71 timesteps; no overlap of the two runs.
- Post1 check: 200 of 200 cases usable, case62 / case172 sr3 readable, grid output to 2060-01-01.
