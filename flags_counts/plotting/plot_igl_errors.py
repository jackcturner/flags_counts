
"""
Construct Figure 9 of FLAGS-I, showing the distribution of eIGL values 
when sampling from each uncertainty component.
"""

import pickle
import numpy as np
import matplotlib.pyplot as plt
from astropy.table import Table

from flags_counts import config
from flags_counts.utils import _wav

# The three components to plot. Eddington excluded as it is very small.
components = ['Poisson', 'CV', 'ZP']
colours = ['green', 'pink', 'orange']

rng = np.random.default_rng(config.random_seed)
lams = np.linspace(0, 500, 500)

catalogue = config.counts_path
samples_path = f'{config.data_dir}/obs/eigl_samples'

# The bands to plot and their median eIGL values.
bands = ['JWST/NIRCam.F090W', 'JWST/NIRCam.F277W']

flags_table = f'{config.data_dir}/flags_igl_table.fits'
flags_data = Table.read(flags_table)
medians = [flags_data[flags_data['band'] == band]['eIGL_p50'][0] for band in bands]

fig, ax = plt.subplots(2, 3, figsize=(8, 5))

for b, band in enumerate(bands):
    wav = _wav(band) / 1e6

    # Compute the range over which to bin samples.
    eIGL_samples = pickle.load(
        open(f'{samples_path}/ZP_eIGL_samples_{band.split(".")[1].lower()}.pkl', 'rb'))
    median = np.median(eIGL_samples)

    min_ = median - (0.3 * median)
    max_ = median + (0.3 * median)
    lim = 0.3 * median

    # Bin and plot the samples from each component.
    for i, component in enumerate(components):

        eIGL_samples = pickle.load(
            open(f'{samples_path}/{component}_eIGL_samples_{band.split(".")[1].lower()}.pkl', 'rb'))
        emed, ep16, ep84 = np.percentile(eIGL_samples, [50, 16, 84])

        ax[b, i].hist(eIGL_samples, bins=50, alpha=0.9, range=(min_, max_), color=colours[i], density=True)
        ax[b, i].axvline(emed, color='k', linestyle='--', alpha=0.7)
        ax[b, i].axvline(ep16, color='k', linestyle=':', alpha=0.5)
        ax[b, i].axvline(ep84, color='k', linestyle=':', alpha=0.5)

        ax[b, i].set_xlim(medians[b] - lim, medians[b] + lim)
        ax[b, i].set_ylim(0.01, None)

        # Show the approximate percentage error in the top left.
        percent_error = 100 * (ep84 - ep16) / (2 * emed)

        box = dict(facecolor='white', alpha=1, edgecolor='white', boxstyle='square,pad=0.05')
        label = f'$\\sigma \\sim {percent_error:.1f}\%$'
        ax[b, i].text(0.04, 0.95, label, transform=ax[b, i].transAxes, ha='left',
                      va='top', bbox=box)

        # Tidy up the plot.
        title = component
        if component == 'CV':
            title = 'Cosmic Variance'
        if component == 'ZP':
            title = 'Zero-point'

        if b == 0:
            ax[b, i].set_title(title, fontsize=10)
            ax[b, i].set_xticks([7, 8, 9, 10, 11])
        else:
            ax[b, i].set_xlabel(
                r'$\mathrm{eIGL} \ / \ \mathrm{nW}\,\mathrm{m}^{-2}\,\mathrm{sr}^{-1}$')
            ax[b, i].set_xticks([5.5, 6.5, 7.5, 8.5])

        if i == 0:
            label = band.split(".")[1]
            ax[b, i].set_ylabel(fr'$\rho_{{\mathrm{{{label}}}}}$')

fig.tight_layout()

if config.save:
    fig.savefig(f'{config.plots_dir}/ebl_errors.png')
    fig.savefig(f'{config.plots_dir}/ebl_errors.pdf')
plt.show()