# Why the initial pressure ranks 4th in the DGSA of DGSA_select_params

Date: 2026-10-22. Inputs: `DGSA_select_params_dat_files/0_DGSA_select_params_DGSA_params_responses.csv`, sr3 initial pressure of 24 cases. Script: `pres_init_check.py`.

## Facts
- `PRES_init_kPa` is written as `*REFPRES` at `*REFDEPTH 2497.17` m with `*VERTICAL *BLOCK_CENTER` (hydrostatic equilibrium). Sampled range 24.0-25.0 MPa.
- The injectors are capped at 30 MPa BHP (`*OPERATE *MAX *BHP 30000`), a fixed value for every case.
- Initial pressure at the perforations (layers 5-20; `injector_headroom.csv`): S01/S02 injectors 24.3-30.0 MPa; S03/S04 injectors 26.5-32.2 MPa. At S03/S04 INJ3 the headroom between the top perforation and the cap is 0.16-1.15 MPa, and the reservoir pressure at the lower perforations exceeds 30 MPa (the wellbore pressure also rises down the well by the gravity head, *HEAD-METHOD default *GRAVITY, so the headroom is about the same in every perforated layer).
- The headroom falls 1:1 with `PRES_init` at every injector (slope -1.00 to -1.04). A 1 MPa change in `PRES_init` is about the whole headroom of S03/S04 INJ3 and half of S03 INJ1.
- Injection rate vs `PRES_init` (12 parameter sets): Spearman -0.26 to -0.48 for the S01 injectors, -0.59 to -0.67 for the S03 injectors.
- Responses (`response_correlations.csv`, 200 sets; partial = `P_mean` held fixed): NPV and energy -0.20 to -0.22 in S01/S02, -0.43 to -0.48 in S03/S04; max dCFS -0.21 to -0.23 in S01/S02, -0.32 to -0.34 in S03/S04. Same sign for every response and layout. `P_mean`: +0.85 to +0.89 on NPV/energy.
- `PRES_init` is nearly independent of the other inputs (|Spearman| <= 0.18, largest with E).

## Interpretation
The initial pressure matters because the injection limit is a fixed absolute pressure. The injectors are pressure-limited from the start, so the injection rate scales with the headroom 30 MPa minus the initial pressure, and `PRES_init` shifts that headroom one for one. More water means more energy (NPV) and a larger pressure and cooling disturbance (dCFS), so `PRES_init` acts on both responses in the same direction in all four layouts, which DGSA aggregates into a consistent signal. The effect is about twice as strong for the deeper S03/S04 injectors (2.7-3.3 km), whose headroom is smallest.

In the DGSA chart the initial pressure has a standardized sensitivity of about 0.87, below the significance threshold of 1: it ranks 4th but is not formally sensitive.

## Consequence
The ranking partly reflects the well constraint, not only the geology. If the injection limit were defined relative to the initial pressure (a maximum overpressure) or to the fracture/minimum horizontal stress at each well, `PRES_init` would matter much less. Whether 30 MPa absolute is the intended constraint is a human decision.
