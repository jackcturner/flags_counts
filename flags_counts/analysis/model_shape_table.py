"""
Compute a table of chi-squared values comparing model predictions to 
observed number counts when allowing for a renormalisation factor.
"""

import h5py
import numpy as np
from astropy.table import Table
from scipy.optimize import minimize_scalar

from flags_counts import config

bands = config.flags_bands

obs_catalogue = config.counts_path
model_catalogue = config.model_path
sims = config.sims

# The magnitude range over which to compute the chi2.
mag_cut = (18, 28.5)

def chi2_asymmetric(amp, counts_mod, counts_obs, sigma_l, sigma_u):
    """ 
    Compute a chi-2 for a given amplitude, using asymmetric errors. 
    """
    delta = amp * counts_mod - counts_obs
    sigma = np.where(delta < 0, sigma_l, sigma_u)
    return np.sum((delta / sigma) ** 2)


def fit_amplitude(counts_mod, counts_obs, sigma_l, sigma_u):
    """
    Find the amplitude that minimises the chi2.
    """
    # Analytic solution using the mean uncertainty as the starting point.
    w = 1.0 / (0.5 * (sigma_l + sigma_u)) ** 2
    amp0 = np.sum(w * counts_mod * counts_obs) / np.sum(w * counts_mod ** 2)

    res = minimize_scalar(
        chi2_asymmetric,
        bounds=(0.0, max(2.0 * amp0, 1.0)),
        method='bounded',
        args=(counts_mod, counts_obs, sigma_l, sigma_u),
    )
    return res.x, res.fun

rows = []
with h5py.File(model_catalogue, 'r') as sim_data, h5py.File(obs_catalogue, 'r') as obs_data:

    for sim in sims:

        row = {'model': sim}

        # Keep track of the total chi2 across all filters.
        chi2_total = 0.0
        ndof_total = 0

        for band in bands:

            # Load observed counts.
            path = f'{band}/fiducial'

            if f'{path}/bin_centres' not in obs_data:
                continue
            if f'{sim}/{band}/N' not in sim_data:
                continue

            centres_obs = obs_data[f'{path}/bin_centres'][:]
            s_ = (centres_obs >= mag_cut[0]) & (centres_obs <= mag_cut[1])

            log_counts_obs = obs_data[f'{path}/N'][s_]
            log_sigma_u = obs_data[f'{path}/N_u'][s_]
            log_sigma_l = obs_data[f'{path}/N_l'][s_]

            # Select the model counts in the same magnitude range.
            centres_mod = sim_data[f'{sim}/centres'][:]
            s = (centres_mod >= mag_cut[0]) & (centres_mod <= mag_cut[1])

            log_counts_mod = sim_data[f'{sim}/{band}/N'][s]

            # Keep only valid bins.
            s = (np.isfinite(log_counts_mod) & np.isfinite(log_counts_obs)
                 & np.isfinite(log_sigma_l) & (log_sigma_l > 0)
                 & np.isfinite(log_sigma_u) & (log_sigma_u > 0))

            # Convert to linear counts to get a multiplicative amplitude.
            counts_mod = 10.0 ** log_counts_mod[s]
            counts_obs = 10.0 ** log_counts_obs[s]
            sigma_l = counts_obs * (1.0 - 10.0 ** (-log_sigma_l[s]))
            sigma_u = counts_obs * (10.0 ** log_sigma_u[s] - 1.0)

            # Fit the amplitude and compute the minimum chi2.
            amp, chi2 = fit_amplitude(counts_mod, counts_obs, sigma_l, sigma_u)

            # One degree of freedom is used up by the fitted amplitude.
            ndof = np.sum(s) - 1

            band_key = band.split('.')[-1]
            row[f'amp_{band_key}'] = amp
            row[f'chi2_{band_key}'] = chi2
            row[f'chi2_red_{band_key}'] = chi2 / ndof

            # Update totals.
            chi2_total += chi2
            ndof_total += ndof

        row['chi2_total'] = chi2_total
        row['chi2_total_red'] = chi2_total / ndof_total

        rows.append(row)

chi2_table = Table(rows=rows)
chi2_table.write(f'{config.data_dir}/model_shape_chi2_table.fits', overwrite=True)