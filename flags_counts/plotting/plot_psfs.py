"""
Construct Figure 2 of FLAGS-I, showing the PSF cutouts, their curve of 
growth for each band and a comparison between the empirical and 
simulated PSFs.
"""

import numpy as np
from astropy.io import fits
import matplotlib.pyplot as plt
import cmasher

from crest.utils import measure_curve_of_growth, Gaussian2D, get_PSF_FWHM
from flags_counts import config

psf_dir = f'{config.data_dir}/surveys/uds/internal/psfs'

flags_bands = [band.split('.')[-1].lower() for band in config.flags_bands]
cmap=plt.get_cmap('cmr.pride')

# Plot PSF cutouts for these bands.
cutout_bands = ['f090w', 'f150w', 'f277w', 'f444w']
cutout_size = 101

# Setup the plot.
fig = plt.figure(figsize=(3.78, 4.5))

# Format the cutouts to be flush with one another and the middle axis.
left, right = 0.12, 0.98
bottom, top = 0.08, 0.98
gap = 0.0

fig_w = fig.get_figwidth()
fig_h = fig.get_figheight()
cutout_w = (right - left) / 4.0
cutout_h = cutout_w * (fig_w / fig_h)
cutout_y = top - cutout_h

remaining_h = cutout_y - bottom - gap
ax_h = remaining_h / 2.0
ax0 = fig.add_axes([left, bottom + ax_h + gap, right - left, ax_h])
ax1 = fig.add_axes([left, bottom, right - left, ax_h], sharex=ax0)

# Define some convenience functions.
def extract_cutout(img, size):
    """
    Extract a square cutout from the centre of an image.
    
    Arguments
    ---------
    img (array-like)
        The image to extract the cutout from.
    size (int)
        The size of the square cutout to extract.

    Returns
    -------
    cutout (array-like)
        The extracted cutout.
    """

    h, w = img.shape
    cy, cx = h // 2, w // 2
    half = size // 2
    return img[cy - half:cy + half + 1, cx - half:cx + half + 1]

def log_norm_99(cutout):
    """
    Compute a log normalisation based on the 1st and 99th percentiles.
    
    Arguments
    ---------
    cutout (array-like)
        The cutout to normalise.

    Returns
    -------
    norm (matplotlib.colors.LogNorm)
        The log normalisation.
    vmin (float)
        The minimum value for the normalisation.
    """

    cutout = np.where(np.isfinite(cutout), cutout, 0.0)

    pos = cutout[cutout > 0]
    if pos.size == 0:
        return None, np.nanpercentile(cutout, 1)
    
    vmin = np.percentile(pos, 1)
    vmax = np.percentile(pos, 99)
    norm = plt.matplotlib.colors.LogNorm(vmin=vmin, vmax=vmax, clip=True)
    return norm, vmin

# Create an axis for each cutout.
for i, band in enumerate(cutout_bands):

    axc = fig.add_axes([left + i * cutout_w, cutout_y, cutout_w, cutout_h])

    # Normalise and plot it.
    psf = fits.getdata(f'{psf_dir}/hlsp_primer_jwst_nircam_uds_{band}_v1.0_sci_merged_EPSF.fits')
    cutout = extract_cutout(psf, cutout_size)
    norm, vmin = log_norm_99(cutout)

    cutout = np.where(np.isfinite(cutout) & (cutout > 0), cutout, vmin)
    axc.imshow(cutout, origin='lower', cmap='magma', norm=norm)
    axc.text(0.5, 1.14, band.upper(), transform=axc.transAxes, ha='center', va='top', fontsize=8)
    axc.set_xticks([])
    axc.set_yticks([])
    axc.set_aspect('equal')

radii = np.arange(0.01, 50, 0.1)

# Extract empirical and stpsf PSFs for each band.
for i, band in enumerate(flags_bands):

    empirical = fits.getdata(f'{psf_dir}/hlsp_primer_jwst_nircam_uds_{band}_v1.0_sci_merged_EPSF.fits')
    stpsf = fits.getdata(f'{psf_dir}/stpsf_{band.upper()}_30mas.fits')

    # Measure COGs.
    _, cog_e = measure_curve_of_growth(empirical, radii)
    _, cog_s = measure_curve_of_growth(stpsf, radii)

    # Plot empirical COG and ratio of the two.
    ax0.plot(radii, cog_e, label=band.upper(), color=cmap(i/len(flags_bands)))
    ax1.plot(radii, cog_s/cog_e, color=cmap(i/len(flags_bands)), label=band.upper())

# Tidy up the plot.
ax0.axhline(1, color='k', ls='--', zorder=0, linewidth=1)
ax1.axhline(1, color='k', ls='--', zorder=0, linewidth=1)

ax0.set_xscale('log')
ax0.set_ylim(0.01, 1.1)
ax0.set_ylabel(r'$F(<r)$')

ax1.set_xlim(0.5, 50)
ax1.set_ylim(0.9, 1.99)
ax1.set_xlabel(r'$r \ / \ \mathrm{pixels}$')
ax1.set_ylabel(r'$F_{\mathrm{STPSF}}(<r) \ / \ F(<r)$')
ax1.set_xscale('log')

ax1.legend(ncol=2, fontsize=9, loc='upper right')

if config.save:
    fig.savefig(f'{config.plots_dir}/psf_comparison.pdf')
    fig.savefig(f'{config.plots_dir}/psf_comparison.png')
plt.show()