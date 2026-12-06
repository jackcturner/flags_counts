"""
Construct Figure 5 of FLAGS-I, showing the magnitude dependent 
completeness for a selection of surveys.
"""

import h5py
import numpy as np
import matplotlib.pyplot as plt
import cmasher

from flags_counts import config

# Use full list of surveys for consistent colouring.
all_surveys = config.surveys
cmap = plt.get_cmap('cmr.lavender_r')

# Plot the completeness in this band for these surveys.
band = 'JWST/NIRCam.F277W'
surveys = ['ngdeep', 'gds', 'ceers', 'uds', 'cosmos_web']

# Set up the plot.
fig, ax = plt.subplots(1, 1, figsize=(3.78, 3.25))

# Extract the completeness of each survey from the info file.
with h5py.File(config.info_path, 'r') as f:

    for survey in surveys:
        colour = cmap(surveys.index(survey) / len(surveys))

        # Format the label.
        if survey == 'cosmos_web':
            label = 'COSMOS-Web'
        elif survey == 'gds':
            label = 'JADES (GOODS-S)'
        elif survey == 'uds':
            label = 'PRIMER (UDS)'
        else:
            label = survey.upper()

        cen = f[f'{survey}/{band}/bin_centres'][:]
        c = f[f'{survey}/{band}/completeness'][:]
        c_u = f[f'{survey}/{band}/completeness_u'][:]
        c_l = f[f'{survey}/{band}/completeness_l'][:]
        
        # Plot and shade uncertainty band.
        ax.plot(cen, c, label=label, color=colour, alpha=0.8)
        ax.fill_between(cen, c_l, c_u, color=colour, alpha=0.2, linewidth=0)

        # Indicate 5-sigma depth.
        depth = -2.5 * np.log10(f[f'{survey}/{band}/depth'][()]/1e9) + 8.90
        ax.axvline(depth, color=colour, linestyle='dotted', alpha=0.5)

# Tidy up the plot.
ax.axhline(0.8, color='grey', linestyle='dashed', zorder=0, alpha=0.8)

code = band.split('.')[-1]
ax.set_xlabel(f'$m_{{\\mathrm{{{code}}}}}$')
ax.set_ylabel('Completeness')
ax.set_xlim(24.5, 31.5)
ax.set_ylim(0.05, 1.05)

ax.legend(fontsize=9, handlelength=1.5)

if config.save:
    fig.savefig(f'{config.plots_dir}/completeness.pdf')
    fig.savefig(f'{config.plots_dir}/completeness.png')
plt.show()