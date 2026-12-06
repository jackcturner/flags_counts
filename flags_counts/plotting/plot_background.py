"""
Construct Figure 1 of FLAGS-I, comparing the background RMS in the raw 
and background subtracted science images.
"""

import matplotlib.pyplot as plt
import cmasher

from crest.imaging import block_validate
from flags_counts import config

survey_dir = f'{config.data_dir}/obs/surveys'

# Plot these bands.
bands = ['f115w', 'f150w', 'f200w', 'f277w', 'f356w', 'f444w']

# Use full list of bands for consistent colouring.
flags_bands = [band.split('.')[-1].lower() for band in config.flags_bands]
cmap = plt.get_cmap('cmr.pride')

# Set up the plot.
fig, ax = plt.subplots(1, 1, figsize=(3.78, 3.25))

# Perform and plot block validation for each band.
for band in bands:

    colour_index = flags_bands.index(band)+1
    colour = cmap(colour_index/(len(flags_bands)+1))

    N_vals, std_per_N_merged, std_per_N, ideal_rms = block_validate(
        f'{survey_dir}/ngdeep/internal/images/ngdeep_nrc_combined_{band}_v1_sci.fits',
        f'{survey_dir}/ngdeep/internal/images/ngdeep_nrc_combined_{band}_v1_sci_merged.fits',
        f'{survey_dir}/ngdeep/internal/images/ngdeep_nrc_combined_{band}_v1_err.fits', 
        f'{survey_dir}/ngdeep/internal/images/ngdeep_internal_nircam_mask.fits',
        max_block=81)
    
    ax.plot(N_vals, std_per_N_merged/ideal_rms, label=band.upper(), color=colour, ls='-')
    ax.plot(N_vals, std_per_N/ideal_rms, color=colour, ls='--')

# Tidy up the plot.
ax.axhline(1, color='grey', ls=':', linewidth=1)

ax.set_ylim(0.1, 37)
ax.set_xlim(2, 82.5)
ax.set_xlabel(r"$N \ / \ \mathrm{pixels}$")
ax.set_ylabel(r'$\sigma_{N} \ / \ \sigma_{\gamma}$')

ax.legend(fontsize=9)

if config.save:
    fig.savefig(f'{config.plots_dir}/background_block_rms.pdf')
    fig.savefig(f'{config.plots_dir}/background_block_rms.png')
plt.show()