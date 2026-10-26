import numpy as np
from astropy.table import Table

import cmasher
import matplotlib.pyplot as plt

from flags_counts import config

def _extract_year(ref):
    """
    Extract the year from a reference string.
    """
    try:
        return int(ref.rsplit('(', 1)[1].rstrip(')'))
    except (IndexError, ValueError):
        return 9999

bands = config.flags_bands

# The FLAGS IGL measurements.
flags_table = f'{config.data_dir}/flags_ebl_table.fits'
flags_data = Table.read(flags_table)

# The literature measurements.
obs_table = f'{config.data_dir}/ebl_measurements_v2610.fits'
ebl_data = Table.read(obs_table, format='ascii.ecsv')

cmap = plt.get_cmap('cmr.tropical')
datasets=list(np.arange(1,10))
markers = ['v', '^', 's', 'D', 'p', 'H', 'P', 'X', '*'] 

# Set up the plot.
fig, ax = plt.subplots(1, 1, figsize=(8, 3.5))

# Plot FLAGS IGL measurements for each band.
for i, band in enumerate(bands):
    if i == 0:
        label = f'FLAGS-I'
    else:
        label = None

    data_row = flags_data[flags_data['band'] == band][0]

    # Extrapolated IGL.
    errors = [[data_row['eIGL_p50'] - data_row['eIGL_p16']], 
                [data_row['eIGL_p84'] - data_row['eIGL_p50']]] 
    
    ax.scatter(data_row['wavelength'], data_row['eIGL_p50'], color='black', s=30, marker='o', 
               label=label, zorder=20)
    ax.errorbar(data_row['wavelength'], data_row['eIGL_p50'], yerr=errors, fmt='none', 
                color='black', linewidth=1, capsize=1.5, zorder=19)

    # Data limited IGL.
    errors = [[data_row['dIGL_p50'] - data_row['dIGL_p16']], 
              [data_row['dIGL_p84'] - data_row['dIGL_p50']]]
    
    ax.scatter(data_row['wavelength'], data_row['dIGL_p50'], color='black', s=30, marker='o', 
               facecolor='white', zorder=18)
    ax.errorbar(data_row['wavelength'], data_row['dIGL_p50'], yerr=errors, fmt='none', 
                color='black', linewidth=1, capsize=1.5, zorder=17)

# Plot the literature sources in year order.
sources_sorted = sorted(set(ebl_data['reference']), key=_extract_year)
for source in sources_sorted:

    source_data = ebl_data[ebl_data['reference'] == source]
    id = source_data['unique_id'][0]
    
    colour = cmap(datasets.index(id)/len(datasets))
    facecolor = colour
    marker = markers[datasets.index(id) % len(markers)]

    # Plot data limited measurements as unfilled markers.
    if source_data['type'][0] == 'IGL':
        facecolor = 'none'

    errors = [source_data['EBL_L'], source_data['EBL_U']]
    ax.errorbar(source_data['wavelength'], source_data['EBL'], yerr=errors, fmt='none',
                capsize=1.5, linewidth=1, color=colour, zorder=len(sources_sorted)-id)
    ax.scatter(source_data['wavelength'], source_data['EBL'], label=source, marker=marker, 
               s=25, facecolor=facecolor, edgecolor=colour, zorder=len(sources_sorted)-id)

# Tidy up the plot.
ax.set_xlabel('Wavelength / $\\mu$m')
ax.set_ylabel('IGL / nW m$^{-2}$ sr$^{-1}$')
ax.set_xlim(0.7, 4.7)
ax.set_ylim(2.5, 17.5)
ax.legend(ncol=2, fontsize=9, loc='upper right')

if config.save:
    fig.savefig(f'{config.plots_dir}/ebl_obs.pdf')
    fig.savefig(f'{config.plots_dir}/ebl_obs.png')
plt.show()