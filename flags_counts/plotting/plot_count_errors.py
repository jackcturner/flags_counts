"""
Construct Figure 6 of FLAGS-I, showing the magnitude dependent cosmic 
variance for a selection of surveys, and the relative contribution of 
each uncertainty term to the total counts.
"""

import h5py
import numpy as np

import matplotlib.pyplot as plt
import cmasher

from flags_counts import config
from flags_counts.utils import get_cv_from_grid

band = 'JWST/NIRCam.F277W'
surveys = ['ngdeep', 'sapphires', 'ceers', 'gdn', 'cosmos_web']
cmap=plt.get_cmap('cmr.ember_r')

# Set up the plot.
fig, ax = plt.subplots(2,1, figsize = (3.78, 5.5), sharex=True)
fig.subplots_adjust(hspace=0.05)

# Plot each error contribution relative to the total counts.
with h5py.File(config.counts_path, 'r') as f:
    path = f'{band}/fiducial'

    centres = f[f'{path}/bin_centres'][()]
    counts = 10**f[f'{path}/n'][()] * f[f'{path}/area'][()]

    # Poisson.
    err_p = np.vstack([f[f'{path}/poisson_l'][()], f[f'{path}/poisson_u'][()]])
    ax[1].errorbar(centres, counts/counts, err_p/counts, zorder=1, fmt='none', linewidth=1, 
                   capsize=1.5, label='Poisson Uncertainty', color='tab:blue')

    # CV.
    ax[1].errorbar(centres-0.2, counts/counts, f[f'{path}/cv'][()]/counts, zorder=2, fmt='none', 
                   linewidth=1, capsize=1.5, label='Cosmic Variance', color='tab:orange')

    # Eddington bias.
    ax[1].errorbar(centres+0.2, counts/counts, f[f'{path}/eddington'][()]/counts, zorder=3, 
                   fmt='none', linewidth=1, capsize=1.5, label='Eddington Bias', color='tab:green')
    
    ax[1].axhline(1, color='grey', alpha=0.5, zorder=0)
    ax[1].axhspan(0.95, 1.05, color='grey', alpha=0.25, zorder=0, linewidth=0)
    ax[1].axhspan(0.9, 1.1, color='grey', alpha=0.2, zorder=0, linewidth=0)

# Load the CV grid and survey info.
grid = np.load(config.cv_grid_path)

with h5py.File(config.info_path, 'r') as f:
        
    # Plot the CV associated with each survey.
    for i, survey in enumerate(surveys):
        area = f[f'{survey}/{band}/area'][()]
        cv = get_cv_from_grid(grid, area, bins=config.bins)

        # Format the label.
        if survey == 'gdn':
            label = 'JADES (GOODS-N)'
        elif survey == 'ceers':
            label = 'CEERS'
        elif survey == 'ngdeep':
            label = 'NGDEEP'
        elif survey == 'sapphires':
            label = 'SAPPHIRES'
        elif survey == 'cosmos_web':
            label = 'COSMOS-Web'
        else:
            label = survey
        
        ax[0].plot(centres, cv, label=label, color=cmap(i/len(surveys)))

# Tidy up the plot.
code = band.split('.')[-1]
ax[1].set_xlabel(f'$m_{{\\mathrm{{{code}}}}}$')
ax[1].set_ylabel(r'$(\mathrm{N} \pm \sigma_{i})\ / \ \mathrm{N}$')
ax[0].set_ylabel('$\\sigma_{\\mathrm{CV}}\'$')

ax[1].set_xlim(14.5,30.5)
ax[1].set_xticks([15, 20, 25, 30])

ax[0].set_ylim(0.03, 0.65)
ax[1].set_ylim(0.41,2.1)
ax[1].set_yticks([0.5, 1, 1.5, 2])

ax[1].legend(loc=1, fontsize=9)
ax[0].legend(loc=1, fontsize=9)

if config.save:
    fig.savefig(f'{config.plots_dir}/count_errors.pdf')
    fig.savefig(f'{config.plots_dir}/count_errors.png')
plt.show()