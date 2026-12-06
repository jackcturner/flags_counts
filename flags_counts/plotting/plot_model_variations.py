"""
Construct Figure 15 of FLAGS-I, showing the difference between the 
fiducial EAGLE counts and those produced when varying the forward 
modelling assumptions.
"""

import h5py
import numpy as np

import matplotlib.pyplot as plt
import cmasher
cmap = plt.get_cmap('cmr.tropical_r')

from flags_counts import config

# Only show the variations in two bands.
bands = ['F090W', 'F444W']

# Set up the plot.
fig, ax = plt.subplots(3, 2, figsize=(8, 5.2), sharex=True, sharey='row')
fig.subplots_adjust(wspace=0, hspace=0)

# The model variations and their fiducial values.
variations = {'SPS Models': ['FSPS', 'BC03', 'M13'], r'$\alpha_{\mathrm{IMF}}$': ['IMF_2p0', 'IMF_2p7'], 
              'Reprocessing': ['Calzetti', 'MW', 'LMC', 'SMC', 'Reprocessed', 'NONEB']}
fiducials = ['BPASS', -2.3, r'$\tau \propto \lambda^{-1}$']

with h5py.File(config.model_path, 'r') as f:

    for j, band in enumerate(bands):

        # Get the fiducial counts for this band.
        centres = f[f'EAGLE/centres'][:]
        fiducial = 10**f[f'EAGLE/JWST/NIRCam.{band}/N'][:]

        ax[2, j].set_xlabel(f'$m_{{\mathrm{{{band}}}}}$', fontsize=10)

        # Plot the ratio of each variation to the fiducial.
        for i, variation in enumerate(variations):

            ax[i, j].axhline(0, color='k', alpha=0.8, zorder=0)

            for k, val in enumerate(variations[variation]):
                
                values = 10**f[f'EAGLE_{val}/JWST/NIRCam.{band}/N'][:]

                y = np.log10(values/fiducial)

                # Use a nice label.
                label = val
                linestyle = '-'
                if 'IMF' in label:
                    label = label.replace('p', '.').replace('IMF_', '-')
                if label == 'Reprocessed':
                    label = '$A_{\\mathrm{V}}=0$'
                    linestyle = '--'
                if label == 'Incident':
                    label = 'None'
                    linestyle = ':'
                if label == 'NONEB':
                    label = '$f_{\\mathrm{esc}}=1$'
                    linestyle = '-.'
                    
                ax[i, j].plot(centres, y, label=f'{label}', color=cmap(k/len(variations[variation])), linestyle=linestyle)
                ax[i, j].set_xlim(17.5, 29)

                # Tidy up the plot.
                if i == 0:
                    ax[i, j].set_ylim(-0.99, 0.25)
                    ax[i, j].set_yticks([-0.9, -0.6, -0.3, 0])
                    ncol=2
                elif i == 1:
                    ax[i, j].set_ylim(-0.35, 0.15)
                    ncol=2
                else:
                    ax[i, j].set_ylim(-0.099, 0.25)
                    ncol=2

            if j == 1:
                ax[i, j].legend(ncol=ncol, title=f'{variation} ({fiducials[i]})',
                                fontsize=9, title_fontsize=9, labelspacing=0.3, columnspacing=1)

fig.text(0.055, 0.5, r'$\log_{10}(\mathrm{N_{var}} \ / \ \mathrm{N_{fiducial}})$', va='center',
         rotation='vertical', fontsize=10)

if config.save:
    fig.savefig(f'{config.plots_dir}/sim_variations.pdf')
    fig.savefig(f'{config.plots_dir}/sim_variations.png')
plt.show()