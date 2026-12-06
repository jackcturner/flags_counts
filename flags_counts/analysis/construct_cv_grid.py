"""
Construct a grid of cosmic variance as a function of magnitude and area.
Requires the different realisations of the SCSAM lightcones available 
on FlatHUB.
"""

import gc
import numpy as np
from scipy.optimize import minimize

from astropy.table import Table
from astropy.coordinates import SkyCoord

from flags_counts import config
from flags_counts.utils import poisson_confidence_interval

from flags_counts import config

def poisson_errors(counts):
    """
    Convert asymmetric Poisson limits to upper and lower errors.
    
    Arguments
    ---------
    counts (array-like)
        The counts for which to compute the Poisson errors.

    Returns
    -------
    upper_error (array-like)
        The upper Poisson error for each count.
    lower_error (array-like)
        The lower Poisson error for each count.
    """

    limits = poisson_confidence_interval([counts])
    upper_error = limits[0][1] - counts
    lower_error = counts - limits[0][0]

    return upper_error, lower_error

def chi_squared_asymmetric(params, counts_data, model):
    """
    Compute a reduced chi-squared value for a model given the data and 
    asymmetric errors. Intended to be minimised to compute a CV grid.
    
    Arguments
    ---------
    params (list)
        A list containing the percentage error to be added to the 
        Poisson errors.
    counts_data (array)
        The counts measured from multiple realisations.
    model (float)
        The median of the realisations.

    Returns
    -------
    diff (float)
        The difference between the reduced chi-squared and 1, squared.
    """

    # Get the percentage error.
    percentage_error = params[0]
    
    chi2 = 0
    for count in counts_data:
        C_model = model
        
        # Get the asymmetric upper and lower Poisson errors
        sigma_plus, sigma_minus = poisson_errors(count)
        
        if C_model > count:
            sigma_poisson = sigma_plus
        else:
            sigma_poisson = sigma_minus
        
        # Combine the error contributions.
        sigma_percentage = percentage_error * count
        sigma_total = np.sqrt(sigma_poisson**2 + sigma_percentage**2)
        
        # Accumulate chi-squared
        chi2 += ((C_model - count) / sigma_total) ** 2
    
    # Compute the difference between the reduced chi-squared and 1.
    dof = len(counts_data) - 1 
    chi2_red = chi2 / dof
    diff = (chi2_red - 1) ** 2

    return diff

# Assuming minimal CV variance between bands, so use this one.
band = f'NIRCam_F277W_dust'

bins = config.bins
centres = (bins[1:] + bins[:-1])/2   

# The areas within which to compute the CV.
areas = np.linspace(0.002, 0.07, 100)

# The realisations and fields to use. Former are stored in separate 
# files, each contains multiple fields.
realisations = np.arange(0,8)
fields = [3, 4]

# The counts in each realisation as a function of magnitude and area.
count_rel = np.zeros([len(realisations)*len(fields), len(centres), len(areas)])

# The CV grid to be filled.
cv_grid = np.zeros([len(areas), len(centres)+1])

idx = 0

# Load each field.
for realisation in realisations:
    
    data = Table.read(f'{config.data_dir}/sim/sam-jwst-wide_r{realisation}.csv')

    for field in fields:
        
        # Find the median RA and DEC.
        ra = data['ra']
        dec = data['dec'] 
        coords_catalog = SkyCoord(ra=ra, dec=dec, unit='deg')

        ra_median = np.median(ra[data['field'] == field])
        dec_median = np.median(dec[data['field'] == field])
        median_coord = SkyCoord(ra=ra_median, dec=dec_median, unit='deg')

        # Find the closest galaxy to that median.
        separations_median = coords_catalog.separation(median_coord)
        central_index = np.argmin(separations_median)

        ra_central = ra[central_index]
        dec_central = dec[central_index]

        # For each area.
        for a_idx, area in enumerate(areas):

            # Find the RA and DEC of search bounds around the centre.
            side_length_deg = np.sqrt(area)

            ra_min = ra_central - side_length_deg / 2
            ra_max = ra_central + side_length_deg / 2
            dec_min = dec_central - side_length_deg / 2
            dec_max = dec_central + side_length_deg / 2

            # Compute the number counts.
            mask = (ra >= ra_min) & (ra <= ra_max) & (dec >= dec_min) & (dec <= dec_max)

            values, edges = np.histogram(data[band][mask], bins = bins)
            values = values.astype('float64')

            count_rel[idx, :, a_idx] += values

        idx += 1

    del data
    gc.collect()

# Get the median count in each bin across realisations.
median_values = np.median(count_rel, axis=0)

# Get the median counts for each area.
for a_idx in np.arange(0, len(areas)):

    medians_ = median_values[:, a_idx]
    cv = [areas[a_idx]]

    # For each magnitude bin, find the additional percentage error that
    # makes all realisations consistent with the median.
    for cen in np.arange(0, len(centres)):

        counts = count_rel[:, cen, a_idx]
        result = minimize(chi_squared_asymmetric, x0=0.1, args=(counts, median_values[cen, a_idx]))

        cv.append(result.x[0])
        
    cv_grid[a_idx, :] += np.array(cv)

# Save the CV grid.
np.save(f'{config.data_dir}/cv_grid.npy', cv_grid)