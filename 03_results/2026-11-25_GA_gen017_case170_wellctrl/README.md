# GA batch GA_run01_stage3_gen017, case170: well-control change for this case only (2026-11-25)

case170 = `L00638_P274` (layout L00638, realization JD_GEOTHERMAL_815). The template and every other case are unchanged.
This is the same fix as `03_results/2026-11-04_GA_gen002_case62_wellctrl/`.

## Problem

Post1 (53631698): 2999 of 3000 usable; case170 not finished (end date 2030-01-01, last grid output 2030-01-01).
Run 53598328 (array task 53585988_170) was cancelled at the 1:00 limit (2026-11-24 17:13) at day 18.3, step 408.
INJ1 switches to its BHP limit at the start. From step 22 (day 8) the two group targets, each recycling the other
group's rate of the previous step (`GCONP 'PRO-GRP' *RECYCLE` from INJ-GRP and `GCONI 'INJ-GRP' *RECYCLE` from PRO-GRP),
swap every timestep: production / injection 2.12e4 / 2.20e4, then 2.20e4 / 2.12e4 m3/d. Each swap changes the pressure
by about 500 kPa (= `*NORM *PRESS 500`), so the timestep stays at about 0.024 day.

## Change (case170.dat only, lines 323-325)

Removed the injector group target:

    **injectors also follow the producers
    *WPRODGROUP 'INJ-GRP' *FROM 'PRO-GRP'
    *GCONI 'INJ-GRP' *RECYCLE *WATER 1.0

(replaced by a 4-line comment). The producer group still recycles the injection (`*VRI_GROUP 'PRO-GRP' *FROM 'INJ-GRP'`,
`*GCONP 'PRO-GRP' *RECYCLE *WATER 1.0`), so production = injection. The injectors run on their own limits (max STW 10000,
max BHP).

Files: `case170_original.dat` (md5 f62709478434426c2c0f184b48b9614d, as generated) and `case170_fixed.dat`
(md5 9ceaf76a25be999c6047e46b58daece2; CRLF, 478 lines). The batch folder has not been changed. The human copies the
fixed file over `case170.dat` and reruns the case.

To check after the rerun:
- Normal Termination;
- production = injection at every step;
- a timestep count close to the other cases.
`check_GA_batch.py` will then report case170 as differing from the template: expected.

## Rerun (job 53672840, 2026-11-25, ended 08:32; post1 check job 53672841)

- case170.dat in the batch = `case170_fixed.dat` (md5 9ceaf76a25be999c6047e46b58daece2).
- Normal Termination after 20 min (1187 s), 75 timesteps, 2030-01-01 -> 2060-01-01, no rate swap.
- Production = injection: 2.37e4 m3/d at the start, 1.76e4 in 2060; per-step difference at most 2.4% (first weeks, 9
  steps above 1%); cumulative mismatch 0.14% (batch median 0.008%, max 1.01%).
- Post1 check: 3000 of 3000 cases usable. NPV 52.4 MM$. Checked in `03_results/2026-11-25_GA_gen017_results_check/`.
