"""
Pseudo-infinite (constant-pressure) lateral boundary for CMG STARS via *VOLMOD.

The blocks on the outer lateral edge of the active model (the "ring") get a large bulk
volume multiplier, so their pressure and temperature hardly change: they act as an open,
approximately constant-pressure and constant-temperature boundary. Because the multiplier
applies to bulk volume (rock + pore volume), heat is held as well, and each ring block
keeps its own hydrostatic initial pressure and initial temperature.

STARS manual 2024.20 (`01_data/geothermal_Vienna/raw/CMG_resources/`):
  - *VOLMOD (Reservoir Description): bulk volume multipliers, default 1; values may
    exceed 1; 0 makes a block null; values from repeated specifications multiply.
  - "The use of very large block volume modifier to model a constant-pressure boundary may
    have subtle negative side effects": *CONVERGE *TOTRES (the default) averages residuals
    over the reservoir volume, which the large blocks then dominate; use *CONVERGE *MAXRES
    or *VARONLY instead (Numerical section).

Ring definition: an active block in the selected layers with at least one lateral (i or j)
neighbour that is outside the grid or inactive AND connected to the outside of the model in
that layer. Inactive holes inside the model (e.g. along faults) do not create ring blocks.
"""

from pathlib import Path

import numpy as np
from scipy import ndimage

from pre_CMG_format_compress import CMG_format_compress


def active_from_sr3(sr3_path):
    """(n_i, n_j, n_k) boolean mask of the simulator's active blocks, from an sr3 file."""
    import h5py
    with h5py.File(sr3_path, 'r') as f:
        grid = f['SpatialProperties/000000/GRID']
        n_i, n_j, n_k = (int(grid[k][0]) for k in ('IGNTID', 'IGNTJD', 'IGNTKD'))
        flat = np.zeros(n_i * n_j * n_k, bool)
        flat[grid['IPSTCS'][:].astype(np.int64) - 1] = True
    return flat.reshape(n_k, n_j, n_i).transpose(2, 1, 0)


def active_from_gridfiles(null_path, pinch_path, shape):
    """Active mask from the *NULL and *PINCHOUTARRAY include files (1 = active)."""
    def read(path):
        values = []
        for line in Path(path).read_text().splitlines():
            if line.lstrip().startswith('**'):
                continue
            for token in line.split():
                if '*' in token:
                    n, v = token.split('*')
                    values.extend([float(v)] * int(n))
                else:
                    values.append(float(token))
        n_i, n_j, n_k = shape
        return np.array(values).reshape(n_k, n_j, n_i).transpose(2, 1, 0)
    return (read(null_path) == 1) & (read(pinch_path) == 1)


def outer_ring(active, k_top=5, k_bot=20):
    """
    Boolean mask of the outer lateral edge of the active model in layers k_top..k_bot
    (1-based, inclusive).
    """
    ring = np.zeros_like(active)
    four = ndimage.generate_binary_structure(2, 1)        # i/j neighbours only
    for k in range(k_top - 1, k_bot):
        a = active[:, :, k]
        padded = np.pad(~a, 1, constant_values=True)      # inactive + a frame outside the grid
        labels, _ = ndimage.label(padded, structure=four)
        outside = (labels == labels[0, 0])[1:-1, 1:-1]   # inactive cells connected to the frame
        out_pad = np.pad(outside, 1, constant_values=True)
        touches = (out_pad[:-2, 1:-1] | out_pad[2:, 1:-1] | out_pad[1:-1, :-2] | out_pad[1:-1, 2:])
        ring[:, :, k] = a & touches
    return ring


def volmod_array(ring, multiplier):
    """Flat *VOLMOD *ALL array in CMG order (i fastest): `multiplier` on the ring, 1 elsewhere."""
    v = np.where(ring, float(multiplier), 1.0)
    return v.transpose(2, 1, 0).ravel()


def write_volmod_include(ring, multiplier, save_dir, save_name):
    """
    Write the *VOLMOD values as a compressed include file
    <save_dir>/<save_name>_VOLMOD.dat (values only; the dat file must contain
    `*VOLMOD *ALL` followed by `*include '<file>'`). Returns the path.
    """
    CMG_format_compress(volmod_array(ring, multiplier), keyword='VOLMOD',
                        save_dir=save_dir, save_name=save_name)
    return Path(save_dir) / f"{save_name}_VOLMOD.dat"


def boundary_dat_text(dat_text, volmod_include, convergence='*CONVERGE *MAXRES 1.0e-3'):
    """
    Turn a dat file with the boundary aquifer into the *VOLMOD boundary version:
      - comment out the *AQUIFER block (closed boundary otherwise)
      - add `*VOLMOD *ALL` + include after the *PINCHOUTARRAY include
      - add a *NUMERICAL section with `convergence` before *GEOMECH
    Raises if a marker is not found, so a changed template is noticed.
    """
    lines = dat_text.splitlines()
    out, in_aq, done_vol, done_num = [], False, False, False
    after_pinch = False                    # previous keyword line was *PINCHOUTARRAY
    for line in lines:
        s = line.strip()
        if s.upper().startswith('*AQUIFER'):
            in_aq = True
        elif in_aq and not (s.upper().startswith('*AQ') or s.upper().startswith('*HFPROP')):
            in_aq = False
        if in_aq:
            out.append('**' + line + '   ** removed: replaced by the *VOLMOD boundary')
            continue
        if s.upper().startswith('*GEOMECH') and not done_num:
            out += ['** Large boundary blocks dominate the default *TOTRES average (STARS manual, *CONVERGE)',
                    '*NUMERICAL', convergence, '']
            done_num = True
        out.append(line)
        if after_pinch and s.lower().startswith('*include') and not done_vol:
            out += ['', '** Pseudo-infinite lateral boundary: large bulk volume multiplier on the outer ring of active blocks',
                    '*VOLMOD *ALL', f"*include '{volmod_include}'"]
            done_vol = True
        if s and not s.startswith('**'):
            after_pinch = s.upper().startswith('*PINCHOUTARRAY')
    if not (done_vol and done_num):
        raise ValueError(f"markers not found: *PINCHOUTARRAY include {done_vol}, *GEOMECH {done_num}")
    if any(l.strip().upper().startswith('*AQUIFER') for l in out):
        raise ValueError("an *AQUIFER line is still active")
    return '\n'.join(out) + '\n'
