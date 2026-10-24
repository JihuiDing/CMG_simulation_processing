"""
Parameters and responses of a simulated ensemble, as one table for a distance-based
generalized sensitivity analysis (DGSA).

The table is built from the wide table of `post_representative_sets.assemble_params_responses`
(one row per parameter set; every sampled parameter, then the responses of each layout):

    param_id | DGSA parameters (inputs) | responses of each layout | note of each layout

- Parameters: by default the independently sampled uncertain inputs (DGSA_PARAMETERS), i.e.
  the Petrel ensemble parameters of the realization (PETREL_PARAMETERS) and the CMG Latin-
  hypercube parameters (CMG_PARAMETERS). Columns derived from them (DERIVED_COLUMNS: the
  stress-orientation terms and the reference stresses written into the dat files) and the
  property file names are left out, because a deterministic function of other inputs is
  not a separate input of the sensitivity analysis.
- Responses: NPV (MM$), optionally net energy (PJ) and water (Mm3), the maximum delta CFS of
  each fault and the maximum over the faults (MPa), per layout (columns `<response>_L<layout>`).
- Parameter sets without a response in a layout keep an empty value and the reason in
  `note_L<layout>`; `complete_cases` lists the sets usable for one layout.

Functions: `dgsa_table`, `complete_cases`, `parameter_correlations`.
"""

import numpy as np
import pandas as pd

PETREL_PARAMETERS = ('Temp_grad', 'P_std', 'P_mean', 'AC', 'Zmin', 'Zmax', 'PV', 'PMax', 'AZ')
CMG_PARAMETERS = ('KVKH', 'PRES_init_kPa', 'FTM0', 'FTM1', 'HCAP_res_J/m3-C', 'THCOND_res_J/m-day-C',
                  'THEXPCOEF_1/C', 'E_kPa', 'PR', 'SH_MPa/km', 'Sh_MPa/km', 'Sv_MPa/km', 'SH_azi_deg')
DGSA_PARAMETERS = PETREL_PARAMETERS + CMG_PARAMETERS
# functions of the sampled parameters, written into the dat files; not DGSA inputs
DERIVED_COLUMNS = ('beta', 'cos_2beta', 'sin_2beta', 'sigma_x_grad', 'sigma_y_grad', 'tau_xy_grad',
                   'sigma_x_ref', 'sigma_y_ref', 'sigma_z_ref', 'tau_xy_ref')
FILE_COLUMNS = ('PORO_file', 'PERMX_file', 'TEMP_file')


def dgsa_table(params_responses, parameters=DGSA_PARAMETERS, response_cols=None, id_col='param_id'):
    """
    DGSA table from the wide table of `assemble_params_responses`.

    parameters    : DGSA input columns; each must exist, be numeric, and vary (raises otherwise)
    response_cols : response columns (e.g. from `response_columns`); None = every column that
                    starts with one of the response prefixes
    Returns param_id, the parameters, the responses, and the note column of each layout.
    """
    from post_representative_sets import response_columns
    missing = [c for c in parameters if c not in params_responses.columns]
    if missing:
        raise ValueError(f"parameter column(s) not in the table: {missing}")
    derived = [c for c in parameters if c in DERIVED_COLUMNS + FILE_COLUMNS]
    if derived:
        raise ValueError(f"derived or file-name column(s) given as parameters: {derived}")
    X = params_responses[list(parameters)]
    not_numeric = [c for c in parameters if not pd.api.types.is_numeric_dtype(X[c])]
    if not_numeric:
        raise ValueError(f"non-numeric parameter column(s): {not_numeric}")
    if X.isna().any().any():
        raise ValueError(f"missing parameter values in {X.columns[X.isna().any()].tolist()}")
    constant = [c for c in parameters if X[c].nunique() < 2]
    if constant:
        raise ValueError(f"constant parameter column(s): {constant}")
    if params_responses[id_col].duplicated().any():
        raise ValueError(f"duplicated {id_col}")
    if response_cols is None:
        response_cols = response_columns(params_responses)
    response_cols = list(response_cols)
    layouts = list(dict.fromkeys(c.rsplit('_L', 1)[1] for c in response_cols))
    notes = [f'note_L{l}' for l in layouts if f'note_L{l}' in params_responses.columns]
    out = params_responses[[id_col] + list(parameters) + response_cols + notes].copy()
    for c in notes:
        out[c] = out[c].fillna('')
    return out.sort_values(id_col).reset_index(drop=True)


def complete_cases(table, layout, response_cols=None, id_col='param_id'):
    """param_ids with every response of `layout` present (response_cols: None = all of the layout)."""
    cols = [c for c in (response_cols or table.columns) if c.endswith(f'_L{layout}') and not c.startswith(('note_', 'case_'))]
    if not cols:
        raise ValueError(f"no response columns for layout {layout!r}")
    return table.loc[table[cols].notna().all(axis=1), id_col].tolist()


def parameter_correlations(table, parameters=DGSA_PARAMETERS, method='spearman', threshold=0.3):
    """
    Pairs of parameters with |rank correlation| >= threshold, largest first. A Latin hypercube
    and an independent Petrel ensemble give values near zero (about +-0.15 for 200 sets); a large
    value means the two inputs are not independent and their DGSA sensitivities are confounded.
    """
    c = table[list(parameters)].corr(method=method)
    iu = np.triu_indices(len(parameters), 1)
    pairs = pd.DataFrame({'parameter_1': [parameters[i] for i in iu[0]],
                          'parameter_2': [parameters[j] for j in iu[1]],
                          'correlation': c.to_numpy()[iu]})
    pairs['abs'] = pairs['correlation'].abs()
    return (pairs[pairs['abs'] >= threshold].sort_values('abs', ascending=False)
            .drop(columns='abs').reset_index(drop=True))
