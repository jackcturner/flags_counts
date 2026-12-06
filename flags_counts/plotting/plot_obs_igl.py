"""
Construct Figure 8 of FLAGS-I, comparing the measured IGL measurements to
 those from the literature, including VHE EBL.
"""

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
flags_table = f'{config.data_dir}/flags_igl_table.fits'
flags_data = Table.read(flags_table)

# The literature measurements.
obs_table = f'{config.data_dir}/igl_measurements_v1611.fits'
igl_data = Table.read(obs_table, format='ascii.ecsv')

cmap = plt.get_cmap('cmr.tropical')
datasets=list(np.arange(1,9))
markers = ['v', '^', 's', 'D', 'p', 'H', 'P', 'X', '*'] 

# Set up the plot.
fig, ax = plt.subplots(1, 1, figsize=(8, 3.5))
vhe_handles = []
other_handles = []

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
    
    ax.scatter(np.log10(data_row['wavelength']), data_row['eIGL_p50'], color='black', s=30, marker='o', 
               label=label, zorder=20)
    if label is not None:
        other_handles.append(ax.collections[-1])
    ax.errorbar(np.log10(data_row['wavelength']), data_row['eIGL_p50'], yerr=errors, fmt='none', 
                color='black', linewidth=1, capsize=1.5, zorder=19)

    # Data limited IGL.
    errors = [[data_row['dIGL_p50'] - data_row['dIGL_p16']], 
              [data_row['dIGL_p84'] - data_row['dIGL_p50']]]
    
    ax.scatter(np.log10(data_row['wavelength']), data_row['dIGL_p50'], color='black', s=30, marker='o', 
               facecolor='white', zorder=18)
    ax.errorbar(np.log10(data_row['wavelength']), data_row['dIGL_p50'], yerr=errors, fmt='none', 
                color='black', linewidth=1, capsize=1.5, zorder=17)

# Plot the literature sources in year order.
sources_sorted = sorted(set(igl_data['reference']), key=_extract_year)
for source in sources_sorted:

    source_data = igl_data[igl_data['reference'] == source]
    id = source_data['unique_id'][0]
    m_type = source_data['type'][0]
    
    colour = cmap(datasets.index(id)/len(datasets))
    facecolor = colour
    marker = markers[datasets.index(id) % len(markers)]

    # Plot EBL measurements in grey.
    if m_type == 'VHE':

        errors = [source_data['EBL_L'], source_data['EBL_U']]
        ax.errorbar(np.log10(source_data['wavelength']), source_data['EBL'], yerr=errors, fmt='none',
                    capsize=1.5, linewidth=1, color='grey', zorder=len(sources_sorted)-id)
        ax.scatter(np.log10(source_data['wavelength']), source_data['EBL'], label=source, marker=marker, 
            s=25, facecolor='grey', edgecolor='grey', zorder=len(sources_sorted)-id)
        vhe_handles.append(ax.collections[-1])

    else:
        if m_type == 'IGL':
            facecolor = 'none'

        errors = [source_data['EBL_L'], source_data['EBL_U']]
        ax.errorbar(np.log10(source_data['wavelength']), source_data['EBL'], yerr=errors, fmt='none',
                    capsize=1.5, linewidth=1, color=colour, zorder=len(sources_sorted)-id)
        ax.scatter(np.log10(source_data['wavelength']), source_data['EBL'], label=source, marker=marker, 
            s=25, facecolor=facecolor, edgecolor=colour, zorder=len(sources_sorted)-id)
        other_handles.append(ax.collections[-1])

# Tidy up the plot.
ax.set_xlabel(r'$\log_{10}(\lambda \ / \ \mu\mathrm{m})$')
ax.set_ylabel('IGL / nW m$^{-2}$ sr$^{-1}$')
ax.set_ylim(2.5, 17.5)

fig.subplots_adjust(bottom=0.32)
legend_handles = other_handles + vhe_handles
legend_labels = [handle.get_label() for handle in legend_handles]
fig.legend(legend_handles, legend_labels, ncol=4, fontsize=8,
           loc='lower center', bbox_to_anchor=(0.5, 0.03))

if config.save:
    fig.savefig(f'{config.plots_dir}/igl_obs.pdf')
    fig.savefig(f'{config.plots_dir}/igl_obs.png')
plt.show()