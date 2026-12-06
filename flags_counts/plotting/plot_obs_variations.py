"""
Construct Figure 14 of FLAGS-I, showing the effect of varying the 
Source Extractor photometry parameters on the observed counts.
"""

import h5py
import numpy as np
import matplotlib.pyplot as plt
import cmasher

from flags_counts import config

# The source extraction variations to plot and their fiducial values.
params = ['BACKPHOTO_THICK', 'MASK_TYPE','KRON_FACTOR', 'MIN_RADIUS']
fiducial = ['18', 'BLANK', '2.5', '1.5']
cmap = plt.get_cmap('cmr.tropical')

# The two bands in which to show the effect of the variations.
bands = ['JWST/NIRCam.F115W', 'JWST/NIRCam.F444W']

# Set up the plot.
fig, ax = plt.subplots(len(params), 2, figsize=(8, 1.7*len(params)), sharey=True, sharex=True)
fig.subplots_adjust(wspace=0.0, hspace=0.0)
if len(params) == 1:
    ax = np.array([ax])

with h5py.File(config.variations_path, 'r') as cat:
    
    # For each parameter.
    for p, param in enumerate(params):

        for i, band in enumerate(bands):

            # Extract fiducial counts to plot the uncertainty range.
            path = f'{band}/fiducial'

            centres = cat[f'{path}/bin_centres'][:]
            counts = cat[f'{path}/n'][:]
            s = np.isfinite(counts) & (counts > 0)

            counts_u = counts + cat[f'{path}/n_u'][:]
            counts_l = counts - cat[f'{path}/n_l'][:]
        
            ax[p, i].axhline(0, color='black', zorder=0)
            ax[p, i].fill_between(centres[s], -cat[f'{path}/n_l'][:][s], cat[f'{path}/n_u'][:][s], 
                                  zorder=0, facecolor='0.9', edgecolor='none', linewidth=0)

            # For each variation of the parameter.
            vars = list(cat[f'{band}/variations/{param}'].keys())
            for j, var in enumerate(vars):

                # Plot the ratio where both sets of counts are finite.
                path = f'{band}/variations/{param}/{var}'
                var_counts = cat[f'{path}/n'][:]

                s_ = s & np.isfinite(var_counts) & (var_counts > 0)
                ax[p, i].plot(centres[s_], np.log10(10**(var_counts[s_])/10**(counts[s_])), label=var, zorder=1000,
                              color=cmap(j/len(vars)))

            ax[p, i].set_ylim(-0.35, 0.35)
            ax[p, i].set_xlim(16.5, 29.5)
            
        # Tidy up this row.
        ncols = 2
        if len(vars) >= 4:
            ncols = 3
        ax[p, 1].legend(title=f'{param} ({fiducial[p]})', fontsize=8, ncol=ncols, loc='upper right', 
                        title_fontsize=8, labelspacing=0.3)

        if p == len(params) - 1:
            ax[p, 0].set_xlabel(f'$m_{{\\mathrm{{{bands[0].split(".")[1]}}}}}$')
            ax[p, 1].set_xlabel(f'$m_{{\\mathrm{{{bands[1].split(".")[1]}}}}}$')

fig.text(0.06, 0.5, r'$\log_{10}(\mathrm{N_{var}} \ / \ \mathrm{N_{fiducial}})$', va='center', 
         rotation='vertical', fontsize=11)

if config.save:
    fig.savefig(f'{config.plots_dir}/counts_variations.png')
    fig.savefig(f'{config.plots_dir}/counts_variations.pdf')
plt.show()