"""
Compute a table of chi-squared values comparing model predictions to 
observed number counts.
"""

import h5py
import numpy as np
from astropy.table import Table

from flags_counts import config

bands = config.flags_bands

obs_catalogue = config.counts_path
model_catalogue = config.model_path
sims = config.sims

# The magnitude range over which to compute the chi2.
mag_cut = (18, 28.5)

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

            counts_obs = obs_data[f'{path}/N'][s_]
            sigma_u = obs_data[f'{path}/N_u'][s_]
            sigma_l = obs_data[f'{path}/N_l'][s_]

            # Select the model counts in the same magnitude range.
            centres_mod = sim_data[f'{sim}/centres'][:]
            s = (centres_mod >= mag_cut[0]) & (centres_mod <= mag_cut[1])

            counts_mod = sim_data[f'{sim}/{band}/N'][s]

            # Compute the difference with observations.
            delta = counts_mod - counts_obs

            s = (np.isfinite(counts_mod) & (np.isfinite(counts_obs)) & np.isfinite(sigma_l) & 
                (sigma_l > 0) & np.isfinite(sigma_u) & (sigma_u > 0))

            # Compute chi2 using the appropriate uncertainty.
            s_neg = s & (delta < 0)
            s_pos = s & (delta >= 0)

            chi2_l = np.sum((delta[s_neg] ** 2) / (sigma_l[s_neg] ** 2))
            chi2_u = np.sum((delta[s_pos] ** 2) / (sigma_u[s_pos] ** 2))
            chi2 = chi2_l + chi2_u
            ndof = np.sum(s)
        
            band_key = band.split('.')[-1]
            row[f'chi2_{band_key}'] = chi2
            row[f'chi2_red_{band_key}'] = chi2 / ndof

            # Update totals.
            chi2_total += chi2
            ndof_total += ndof

        row['chi2_total'] = chi2_total
        row['chi2_total_red'] = chi2_total / ndof_total

        rows.append(row)

chi2_table = Table(rows=rows)
chi2_table.write(f'{config.data_dir}/model_counts_chi2_table.fits', overwrite=True)
