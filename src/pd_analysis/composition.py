import numpy as np
import pandas as pd


def harmonize_labels(series, mapping):
    """Cast to str and remap values via `mapping`; values not in mapping pass through unchanged."""
    return series.astype(str).map(lambda x: mapping.get(x, x))


def compute_subtype_proportions(obs, group_cols, subtype_col, parent_col, parent_value,
                                 subtype_order=None, min_cells=None):
    """
    Per-group proportion of each subtype within a parent population (e.g. proportion
    of AR1 among Astrocytes only), not among all cells.

    obs: DataFrame with subtype_col, parent_col, and group_cols.
    group_cols: e.g. ['Subject', 'region_code'] or ['sample'].
    subtype_order: explicit list of subtype categories to force zero-fill for groups
        where a subtype has zero cells (otherwise groupby silently drops zero-count
        subtypes, which would bias downstream correlations toward co-occurring pairs).
    min_cells: if given, groups whose parent-population total < min_cells get their
        proportion set to NaN (kept in output for QC transparency, dropped later).
    """
    sub = obs.loc[obs[parent_col] == parent_value].copy()
    totals = (sub.groupby(group_cols, observed=True).size()
                 .rename('n_cells_parent').reset_index())
    counts = (sub.groupby(group_cols + [subtype_col], observed=True).size()
                 .rename('n_cells_subtype').reset_index())

    subtypes = subtype_order if subtype_order is not None else sorted(sub[subtype_col].unique())
    grid = totals.merge(pd.DataFrame({subtype_col: subtypes}), how='cross')
    out = grid.merge(counts, on=group_cols + [subtype_col], how='left')
    out['n_cells_subtype'] = out['n_cells_subtype'].fillna(0)
    out['proportion'] = out['n_cells_subtype'] / out['n_cells_parent']

    if min_cells is not None:
        out.loc[out['n_cells_parent'] < min_cells, 'proportion'] = np.nan
    return out
