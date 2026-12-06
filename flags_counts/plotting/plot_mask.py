"""
Plot Figure 4 of FLAGS-I, an example masked region from COSMOS-Web, 
overlain on the S/N image.
"""

import numpy as np

from astropy.io import fits
from astropy.wcs import WCS
from astropy.nddata import Cutout2D

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

from flags_counts import config

# Load data.
survey_path = f'{config.data_dir}/obs/surveys/cosmos_web/internal/A1'
sci, hdr = fits.getdata(f'{survey_path}/intermidiates/cosmos_web_A1_internal_sn_det.fits', 
                        header=True)
wcs = WCS(hdr)

mask = fits.getdata(f'{survey_path}/cosmos_web_A1_internal_combined_mask.fits')

# Create a cutout at a position that displays the mask well.
x_center = 17200
y_center = 19600
side_length = 3000

position = (x_center, y_center)
size = (side_length, side_length)

sci_cutout = Cutout2D(sci, position, size, wcs=wcs, mode='trim')
mask_cutout = Cutout2D(mask, position, size, wcs=wcs, mode='trim')

# Extract data.
data = sci_cutout.data
mask_data = mask_cutout.data
wcs_cutout = sci_cutout.wcs

# Set up the plot.
fig = plt.figure(figsize=(3.78, 3.78))
ax = plt.subplot(projection=wcs_cutout)

# Plot the S/N image and overlay the mask.
vmin, vmax = 0, 7.5

ax.imshow(data, origin='lower', cmap='gray', vmin=vmin, vmax=vmax)
ax.imshow(np.ma.masked_where(mask_data == 0, mask_data), origin='lower', vmin=1, vmax=1, 
          cmap=ListedColormap(['red']), alpha=0.5)

# Tidy up the plot.
ax.coords[0].set_ticks_visible(False)
ax.coords[1].set_ticks_visible(False)
ax.coords[0].set_ticklabel_visible(False)
ax.coords[1].set_ticklabel_visible(False)

if config.save:
    fig.savefig(f'{config.plots_dir}/mask_overlay.png')
    fig.savefig(f'{config.plots_dir}/mask_overlay.pdf')
plt.show()