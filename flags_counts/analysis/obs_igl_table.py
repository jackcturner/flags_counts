"""
Compute the IGL from the observed number counts, using a GAM spline to 
fit and extrapolate. Uncertainties are estimated by resampling the counts
within their asymmetric uncertainties.
"""

import h5py
import numpy as np

from astropy.table import Table
from scipy.integrate import quad
from pygam import LinearGAM, s

from flags_counts import config
from flags_counts.utils import _wav, _resample_counts

bands = config.flags_bands
rng = np.random.default_rng(config.random_seed)

# GAM spline configuration parameters.

target_edf = 10  # effective degrees of freedom.
splines = 20  # number of splines.
k = 3  # spline order.
lams = np.linspace(0, 500, 500)  # smoothing parameters to test.

# Number of resamples to use for uncertainty estimation.
n_resamples = 3000

# Create a row in the IGL table for each band.
with h5py.File(config.counts_path, 'r') as cat:

    rows = []
    for band in bands:
        print(f'Working on {band}...')

        row = {'band': band}

        # Extract the counts with uncertainties.
        path = f'{band}/fiducial'
        centres = cat[f'{path}/bin_centres'][:]
        counts = cat[f'{path}/N'][:]
        log_total = np.vstack([cat[f'{path}/N_l'][:], cat[f'{path}/N_u'][:]])
    
        # Construct a smoothing spline from the informative data.
        s_ = (np.isfinite(counts)) & (counts > 0)

        x = centres[s_]
        y = counts[s_]

        # Weight by the averaged variance.
        log_total = np.vstack([cat[f'{path}/N_l'][:], cat[f'{path}/N_u'][:]])
        sigma = np.mean(log_total, axis=0)
        w = 1 / (sigma[s_]**2)

        # Find smoothing parameter corresponding to the target EDF.            
        best_gam = None
        best_diff = np.inf

        for lam in lams:

            gam = LinearGAM(s(0, n_splines=splines, spline_order=k, lam=lam, 
                              constraints="monotonic_inc", penalties='derivative'),
                              max_iter=10000).fit(x, y, weights=w)
            
            diff = abs(gam.statistics_['edof'] - target_edf)
            if diff < best_diff:
                best_diff = diff
                best_gam = gam

        best_lam = best_gam.lam

        # Compute data limited and extrapolated IGL.
        def intergrand(m):
            return (10**best_gam.predict(m)) * 3631 * np.power(10, -0.4*m) / 1e26

        dIGL = quad(intergrand, np.min(centres[s_]), np.max(centres[s_]), epsabs=1e-50)[0]
        eIGL = quad(intergrand, -100, 100, epsabs=1e-50)[0]

        # Convert to standard EBL units.
        wav = _wav(band) / 1e6
        dEBL = dIGL * 3282.1 * 1e9 * (3e8/wav) / 0.5
        eEBL = eIGL * 3282.1 * 1e9 * (3e8/wav) / 0.5

        # Compute the extrapolated energy IQR.
        fit_x = np.linspace(-100, 100, 2000)
        energy_dist = intergrand(fit_x)
        cdf = np.cumsum(energy_dist / np.sum(energy_dist))
        iqr = np.interp(0.75, cdf, fit_x) - np.interp(0.25, cdf, fit_x)

        # Add these fiducial values to the table row.
        row['wavelength'] = wav * 1e6
        row['dIGL'] = dEBL
        row['eIGL'] = eEBL
        row['eIGL_IQR'] = iqr
        
        # Resample from binwise errors to estimate uncertainty.
        if n_resamples > 0:

            dIGL_samples = []
            eIGL_samples = []
            eIGL_IQR_samples = []

            err_l = log_total[0, s_]
            err_u = log_total[1, s_]

            # Resample randomly for each iteration.
            for _ in range(n_resamples):
                y_resampled = _resample_counts(y, err_l, err_u, rng)

                # Add zeropoint uncertainty.
                mag_offset = rng.normal(0, 0.011)
                x_resampled = x + mag_offset

                # Fit a new spline using the same smoothing.
                resampled_gam = LinearGAM(s(0, n_splines=splines, spline_order=k, lam=best_lam,
                                            constraints="monotonic_inc", penalties='derivative'),
                                            max_iter=10000).fit(x_resampled, y_resampled, weights=w)

                # Compute data limited and extrapolated IGL.
                def intergrand_resampled(m):
                    return (10**resampled_gam.predict(m)) * 3631 * np.power(10, -0.4*m) / 1e26

                dIGL_data_resampled = quad(intergrand_resampled, np.min(x_resampled), 
                                           np.max(x_resampled), epsabs=1e-50)[0]
                eIGL_resampled = quad(intergrand_resampled, -100, 100, epsabs=1e-50)[0]

                dEBL_resampled = dIGL_data_resampled * 3282.1 * 1e9 * (3e8/wav) / 0.5
                eEBL_resampled = eIGL_resampled * 3282.1 * 1e9 * (3e8/wav) / 0.5

                # Also compute the IQR.
                energy_dist = intergrand_resampled(fit_x)
                cdf = np.cumsum(energy_dist / np.sum(energy_dist))
                iqr = np.interp(0.75, cdf, fit_x) - np.interp(0.25, cdf, fit_x)

                eIGL_samples.append(eEBL_resampled)
                dIGL_samples.append(dEBL_resampled)
                eIGL_IQR_samples.append(iqr)

            # Compute the percentile ranges and add ti the table.
            dIGL_samples = np.array(dIGL_samples)
            dmed, dp16, dp84 = np.percentile(dIGL_samples, [50, 16, 84])

            eIGL_samples = np.array(eIGL_samples)
            emed, ep16, ep84 = np.percentile(eIGL_samples, [50, 16, 84])

            eIGL_IQR_samples = np.array(eIGL_IQR_samples)
            iqr_med, iqr_p16, iqr_p84 = np.percentile(eIGL_IQR_samples, [50, 16, 84])

            row['dIGL_p50'] = dmed
            row['dIGL_p16'] = dp16
            row['dIGL_p84'] = dp84
            row['eIGL_p50'] = emed
            row['eIGL_p16'] = ep16
            row['eIGL_p84'] = ep84
            row['eIGL_IQR_p50'] = iqr_med
            row['eIGL_IQR_p16'] = iqr_p16
            row['eIGL_IQR_p84'] = iqr_p84

        rows.append(row)

# Save to a table.
data = Table(rows=rows)
data.write(f'{config.data_dir}/flags_igl_table.fits', overwrite=True)