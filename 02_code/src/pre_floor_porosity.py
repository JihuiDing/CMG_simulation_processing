"""Floor the porosity of active cells before the property files are written.

Petrel realizations can hold active cells with porosity near 0 (ensemble 261027: 15 of 200 realizations have
active cells below 1e-3, up to 1454 cells). STARS keeps such cells active; in realizations with many of them
the coupled runs failed with timestep cuts, and one finished run had an anomalous energy budget that changed
the fault loading (03_results/2026-10-28_params3_failed_cases/). A floor of 1e-3 fixed every such run
(DECISIONS 2026-10-28); 1e-7 did not.

The floor is applied to the active-cell arrays read from the GSG (or FINIT) files, before
generate_full_properties fills the inactive cells with 0, so inactive cells are not affected.
"""
import numpy as np


def floor_active_porosity(porosity, floor=1e-3):
    """
    Return a copy of the active-cell porosity array with every value below `floor` set to `floor`,
    and the number of cells changed. `floor` None or 0 returns the array unchanged.
    """
    values = np.asarray(porosity, dtype=np.float64)
    if not floor:
        return values.copy(), 0
    if floor < 0:
        raise ValueError(f'floor must be >= 0, got {floor}')
    low = values < floor
    floored = values.copy()
    floored[low] = floor
    return floored, int(low.sum())
