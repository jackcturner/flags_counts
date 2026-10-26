import numpy as np
import scipy
from scipy.interpolate import UnivariateSpline

def poisson_confidence_interval(counts, p=0.68):
    """
    Compute the asymmetric Poisson confidence intervals for a set of 
    counts using the Garwood+1936 method.

    Arguments
    ---------
    counts (array-like)
        The counts for which to compute the confidence intervals.
    p (float)
        The confidence level to use (0.68 for 1-sigma).

    Returns
    -------
    intervals (numpy.ndarray)
        A 2D array of shape (len(counts), 2) containing the lower 
        and upper confidence intervals.
    """

    lower = []
    upper = []

    for n in counts:

        # Use the percent point function if n > 0, otherwise use the CDF.
        if n>0:   
            interval=(
                scipy.stats.chi2.ppf((1.-p)/2.,2*n)/2.,scipy.stats.chi2.ppf(p+(1.-p)/2.,2*(n+1))/2.)       
        
        else:       
            ul=(1.-p)/2.
            
            prev=1.0
            for a in np.arange(0.,5.0,0.001):
            
                cdf=scipy.stats.poisson.cdf(n,a)
            
                if cdf<ul and prev>ul:
                    i=a
            
                prev=cdf
            
            interval=(0.,i)
        
        lower.append(interval[0])
        upper.append(interval[1])
    
    intervals = np.column_stack([lower, upper])
    
    return intervals

def get_cv_from_grid(grid, area, bins, factor=0.5, ignore_last=5):
    """
    Get a CV distribution smoothed and extrapolated with a polynomial.
    
    Arguments
    ---------
    grid (numpy.ndarray)
        2D array defining CV as a function of magnitude and sky area.
    area (float)
        The sky area for which to calculate the cosmic variance.
    bins (array-like)
        The magnitude bin edges used to construct the grid.
    factor (float)
        CV must increase with brighter magnitudes within this factor.
        Used to stabalise the extrapolation.
    ignore_last (int)
        Ignore the last 'ignore_last' bins when fitting. 
        Also used to stabalise the extrapolation.

    Returns
    -------
    cv (numpy.ndarray)
        1D array of CV values at the provided area. 
    """

    grid = np.array(grid, copy=True)
    centres = (bins[1:] + bins[:-1])/2

    # For each area, apply the first smoothing, requiring that in 
    # general, the CV increases at bright magnitudes.
    for row in grid:

        # Iterate backwards over the magnitudes.
        last_valid_value = row[-1]        
        for i in range(len(row) -ignore_last -1, 0, -1):

            # If this value is less than some factor of the last valid 
            # value, set to zero.
            if row[i] < last_valid_value * factor:
                row[i] = 0 
            # Otherwise, the point is acceptable.
            else:
                last_valid_value = row[i]

    # Find the areas that enclose the target area.
    closest_index = np.argmin(np.abs(grid[:,0] - area))

    if grid[closest_index, 0] > area:
        idx_1 = closest_index - 1  
        idx_2 = closest_index  
    else:
        idx_1 = closest_index  
        idx_2 = closest_index + 1 

    # If desired area is outside the bounds, use the last avilable area.
    idx_1 = max(idx_1, 0)  
    idx_2 = min(idx_2, len(grid[:, 0]) - 1) 

    # Fit both distributions with polynomials.
    s = (grid[idx_1, 1:] > 0) & (grid[idx_1, 1:] != 0.1) & (centres < centres[-ignore_last])
    spline_1 = UnivariateSpline(centres[s], grid[idx_1, 1:][s], k=2)
    cv_1 = spline_1(centres)

    if idx_1 == idx_2:
        cv = cv_1 

    else:  

        s = (grid[idx_2, 1:] > 0) & (grid[idx_2, 1:] != 0.1) & (centres < centres[-ignore_last])
        spline_2 = UnivariateSpline(centres[s], grid[idx_2, 1:][s], k=2)
        cv_2 = spline_2(centres)

        # Get the values of the areas used.
        area_1 = grid[idx_1, 0]
        area_2 = grid[idx_2, 0]

        # Calculate the weightings of each area.
        wht_1 = (area_2 - area) / (area_2 - area_1)
        wht_2 = (area - area_1) / (area_2 - area_1)

        # Calculate the CV at the desired area.
        cv = wht_1 * cv_1 + wht_2 * cv_2

    cv[list(cv).index(np.min(cv)):] = np.min(cv)

    return cv

def _wav(band):
    """
    Convert a JWST filter code to central wavelength in microns.
    """
    return float(band.split(".")[1][1:-1]) / 100

def _resample_counts(y, y_lo, y_up, rng):
    """
    Resample log counts within their uncertainties.

    Arguments
    ---------
    y (array-like)
        The log counts to resample.
    y_lo (array-like)
        The lower uncertainties on the log counts.
    y_up (array-like)
        The upper uncertainties on the log counts.
    rng (numpy.random.Generator)
        The random number generator to use for resampling.

    Returns
    -------
    y_resampled (array-like)
        The resampled log counts.
    """
    z = rng.standard_normal(size=y.shape)
    sigma = np.where(z >= 0, y_up, y_lo)
    return y + z * sigma