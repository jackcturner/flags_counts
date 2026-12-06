"""
Construct Figure 3 of FLAGS-I, displaying a random selection of bright, 
intermediate and faint galaxies in GOODS-S, with their segmented areas 
and Kron apertures.
"""

import h5py
import numpy as np

from astropy.io import fits
from astropy.visualization import ImageNormalize, AsinhStretch

import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Rectangle

from flags_counts import config

# Load the science image and segmentation map that we want to use.
sci = f'{config.data_dir}/surveys/gds/internal/images/hlsp_jades_jwst_nircam_goods-s_f444w_v5.0_sci_merged.fits'

sci_img = fits.getdata(sci)

segmap = fits.getdata(sci.replace('.fits', '_segmap.fits'))

catalogue = f'{config.data_dir}/obs/gds_photometry_single.hdf5'
band = 'JWST/NIRCam.F444W'

# Extract all of the data we need from the catalogue.
with h5py.File(catalogue, 'r') as f:


    s = ((f[f'photometry/{band}/FLAGS'][:] < 8) & 
        (f[f'photometry/{band}/EDGE_MASK'][:] == 0) &
        (f[f'photometry/{band}/STAR_MASK'][:] == 0) &
        (f[f'photometry/{band}/FWHM_RATIO'][:] > 0.9))
    
    # Position.
    x = f[f'photometry/{band}/X_IMAGE'][s]
    y = f[f'photometry/{band}/Y_IMAGE'][s]

    # Aperture.
    a_image = f[f'photometry/{band}/A_IMAGE'][s]
    b_image = f[f'photometry/{band}/B_IMAGE'][s]
    theta_image = f[f'photometry/{band}/THETA_IMAGE'][s]
    kron_radius = f[f'photometry/{band}/KRON_RADIUS'][s]

    # Flux.
    flux = f[f'photometry/{band}/FLUX_AUTO'][s]
    flux_err = f[f'photometry/{band}/FLUXERR_AUTO'][s]
    sn = flux / flux_err

# Define the different galaxy populations.
mag = np.full(flux.shape, np.nan, dtype=float)
valid_flux = np.isfinite(flux) & (flux > 0)
mag[valid_flux] = -2.5 * np.log10(flux[valid_flux]/1e9) + 8.90

criteria = {
    'Bright': (mag < 20) & (sn > 10),
    'Intermediate': (mag >= 20) & (mag < 25) & (sn > 10),
    'Faint': (mag >= 25) & (mag < 30) & (sn > 10),
}

# Some plot formatting
n_per_criterion = 14
images_per_row = 2
rows_per_criterion = n_per_criterion // images_per_row
rng = np.random.default_rng(config.random_seed)

columns_per_group = images_per_row + 1
total_plot_columns = columns_per_group * len(criteria) - 1
group_gap = 0.1

width_ratios = []
for group in range(len(criteria)):
    width_ratios.extend([1, 1])
    if group < len(criteria) - 1:
        width_ratios.append(group_gap)

fig, axes = plt.subplots(
    rows_per_criterion, total_plot_columns,
    figsize=(1.5 * (2 * len(criteria) + group_gap * (len(criteria) - 1)), 1.5 * rows_per_criterion),
    squeeze=False,
    gridspec_kw={'width_ratios': width_ratios},
)
fig.subplots_adjust(wspace=0, hspace=0)

# and image formatting.
cutout_sizes = {
    'Bright': 400,
    'Intermediate': 200,
    'Faint': 100,
}

height, width = sci_img.shape

vmin, vmax = np.nanpercentile(sci_img, (0.5, 99.5))
norm = ImageNormalize(sci_img, vmin=vmin, vmax=vmax, stretch=AsinhStretch())

# Extract the segmentation labels for each object.
object_labels = np.zeros(len(x), dtype=segmap.dtype)
valid_positions = (np.isfinite(x) & np.isfinite(y) & (x >= 0) & (x < width) & 
                   (y >= 0) & (y < height))
valid_indices = np.flatnonzero(valid_positions)

x_pixels = np.rint(x[valid_indices]).astype(int)
y_pixels = np.rint(y[valid_indices]).astype(int)
object_labels[valid_indices] = segmap[y_pixels, x_pixels]

# Add spacing columns between groups of cutouts.
for spacer_column in range(images_per_row, total_plot_columns, columns_per_group):
    for spacer_axis in axes[:, spacer_column]:
        spacer_axis.set_visible(False)

# For each criterion.
for column, (criterion_name, criterion_mask) in enumerate(criteria.items()):
    cutout_size = cutout_sizes[criterion_name]
    half_size = cutout_size // 2

    # Get a random selection of galaxies.
    candidates = np.flatnonzero(
        criterion_mask & valid_positions & (object_labels > 0) & (x >= half_size) & 
        (x < width - half_size) & (y >= half_size) & (y < height - half_size))
    selected = rng.choice(candidates, size=n_per_criterion, replace=False)

    # For each object.
    for image_number, index in enumerate(selected):

        row = image_number // images_per_row
        image_column = image_number % images_per_row
        plot_column = columns_per_group * column + image_column
        ax = axes[row, plot_column]

        # Extract and plot the science cutout.
        xc, yc = int(round(x[index])), int(round(y[index]))
        sci_cutout = sci_img[yc - half_size:yc + half_size, xc - half_size:xc + half_size]
        ax.imshow(sci_cutout, cmap='Greys', norm=norm, origin='lower', interpolation='none')

        # Overlay the segmentation outline.
        seg_cutout = segmap[yc - half_size:yc + half_size, xc - half_size:xc + half_size]
        object_label = object_labels[index]
        ax.contour(seg_cutout == object_label, levels=[0.5], colors='lime', linewidths=1.0)

        # Overlay the Kron ellipse.
        kron_ellipse = Ellipse(
            (half_size - 0.5, half_size - 0.5),
            width=kron_radius[index] * a_image[index] * (3.5/2.5),
            height=kron_radius[index] * b_image[index] * (3.5/2.5),
            angle=theta_image[index],
            fill=False,
            edgecolor='red',
            linewidth=1.0,
        )
        ax.add_patch(kron_ellipse)

        # Do some axis formatting.
        ax.set_xlim(-0.5, cutout_size - 0.5)
        ax.set_ylim(-0.5, cutout_size - 0.5)
        ax.axis('off')

        ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, fill=False, edgecolor='black',
                               linewidth=plt.rcParams['axes.linewidth'], clip_on=True, zorder=10))

    # Finish up the plot.
    axes[0, columns_per_group * column].set_title(
        f'{criterion_name}\n{cutout_size} x {cutout_size} pixels',
        x=1.0,
    )

if config.save:
    fig.savefig(f'{config.plots_dir}/example_cutouts.png')
    fig.savefig(f'{config.plots_dir}/example_cutouts.pdf')
plt.show()