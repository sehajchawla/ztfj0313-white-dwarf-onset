"""Minimal loader for the J0313 scripts (the full census module is not included)."""
import numpy as np
from astropy.table import Table
def load(sid):
    t = Table.read(f'data/lc/{sid}.ecsv', format='ascii.ecsv').to_pandas()
    return t[np.isfinite(t.g_flux) & np.isfinite(t.g_flux_error) & (t.g_n_obs > 0)].sort_values('g_obs_time').reset_index(drop=True)
