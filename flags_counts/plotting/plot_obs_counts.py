"""
Construct Figure 7 of FLAGS-I, showing the observed counts and their 
uncertainties for each band.
"""

import h5py
import numpy as np
from astropy.table import Table
from pygam import LinearGAM, s

import matplotlib.pyplot as plt
import cmasher

from flags_counts import config

# The literature filter associated with each filter.
bands = {'JWST/NIRCam.F090W':'z', 'JWST/NIRCam.F115W':'y', 'JWST/NIRCam.F150W':'h', 
         'JWST/NIRCam.F200W':'k', 'JWST/NIRCam.F277W':None, 'JWST/NIRCam.F356W':'IRAC-1', 
         'JWST/NIRCam.F410M':None, 'JWST/NIRCam.F444W':'IRAC-2'}

datasets = list(np.arange(1,7))  # unique literature datasets.
markers = ['s', 'D', '^', 'v', '*', 'X']
cmap = plt.get_cmap('cmr.tropical')

# GAM spline configuration parameters.

target_edf = 10  # effective degrees of freedom.
splines = 20  # number of splines.
k = 3  # spline order.
lams = np.linspace(0, 500, 500)  # smoothing parameters to test.
cmap_splines=plt.get_cmap('cmr.pride')

# Set up the plot.
fig, ax = plt.subplots(3,3, figsize = (15, 13), sharex=True, sharey=True)
fig.subplots_adjust(hspace=0.0, wspace=0.0)
ax = ax.flatten()

# Get the counts data for each filter.
with h5py.File(config.counts_path, 'r') as cat:

    for i, band in enumerate(bands.keys()):
        path = f'{band}/fiducial'

        centres = cat[f'{path}/bin_centres'][:]
        counts = cat[f'{path}/N'][:]
        log_total = np.vstack([cat[f'{path}/N_l'][:], cat[f'{path}/N_u'][:]])
        label = f'JWST {band.split(".")[1]} \n FLAGS-I'
    
        # Plot it.
        ax[i].scatter(centres, counts, s=30, color='black', marker='o', edgecolors='black',
                      label=label, zorder=1000)
        ax[i].errorbar(centres, counts, yerr=log_total, fmt='none', capsize=2, 
                       color='black', lw=1, zorder=1000)
        
        # Construct a smoothing spline from the informative data.
        s_ = (np.isfinite(counts)) & (counts > 0)

        x = centres[s_]
        y = counts[s_]

        # Weight by the averaged variance.
        log_total = np.vstack([cat[f'{path}/N_l'][:], cat[f'{path}/N_u'][:]])
        sigma = np.mean(log_total, axis=0)
        w = 1 / (sigma[s_]**2)

        # Find smoothing parameter corresponding to the target EDF.            
        best_gam = None
        best_diff = np.inf

        for lam in lams:

            gam = LinearGAM(s(0, n_splines=splines, spline_order=k, lam=lam, 
                              constraints="monotonic_inc", penalties='derivative'),
                              max_iter=10000).fit(x, y, weights=w)

            diff = abs(gam.statistics_['edof'] - target_edf)
            if diff < best_diff:
                best_diff = diff
                best_gam = gam

        # Plot the smoothed and extrapolated spline.
        fit_x = np.linspace(min(centres)-1, max(centres)+1, 1000)
        y_pred = best_gam.predict(fit_x)

        plot_s = (fit_x < np.max(centres[s_])) & (fit_x > np.min(centres[s_]))

        ax[i].plot(fit_x[plot_s], y_pred[plot_s], color='black', zorder=1)
        ax[i].plot(fit_x, y_pred, color='black', zorder=0, linestyle='--')

        # Add to last panel.
        ax[-1].plot(fit_x[plot_s], y_pred[plot_s], color=cmap_splines((i+1)/(len(bands)+1)), 
                    zorder=1, label=band.split(".")[1])
        ax[-1].plot(fit_x, y_pred, color=cmap_splines((i+1)/(len(bands)+1)), zorder=0,
                    linestyle='--') 

        # Get literature data if available.
        if bands[band] != None:
            obs_data = Table.read(f'{config.data_dir}/obs/lit_counts/{bands[band]}counts.csv')

            # Select good data belonging to each unique dataset.
            for id in set(obs_data['unique_id']):

                obs_data_ = obs_data[obs_data['unique_id']==id]
                obs_data_ = obs_data_[obs_data_['good_point']==0]

                obs_label = f'{obs_data_["survey"][0]} \n {obs_data_["author"][0]}'
                colour = cmap(datasets.index(id)/len(datasets))
                marker = markers[datasets.index(id) % len(markers)]

                # Plot.
                error_up = (np.log10(obs_data_['counts']+obs_data_['error']) - 
                            np.log10(obs_data_['counts']))
                error_low = (np.log10(obs_data_['counts']) - 
                             np.log10(obs_data_['counts']-obs_data_['error']))
                obs_error = np.vstack([error_low, error_up])

                ax[i].scatter(obs_data_['agmag'], np.log10(obs_data_['counts']), s=25, 
                              color='none', marker=marker, label=obs_label, edgecolors=colour)
                ax[i].errorbar(obs_data_['agmag'], np.log10(obs_data_['counts']), 
                               yerr=obs_error, fmt ='none', capsize=2,  lw=1, color=colour)
                
        ax[i].legend(loc='lower right', fontsize=10)

        # Tidy up the plot.
        ax[i].set_ylim(-0.55, 6.5)
        ax[i].set_xlim(13.5, 31.5)
        ax[i].tick_params(labelsize=12)

        if i in [0, 3, 6]:
            label = 'log$_{10}\\bigl(\\mathrm{N} \ / \ \\mathrm{deg}^{-2}\\bigr)\ \\delta_{\\mathrm{m}}$'
            ax[i].set_ylabel(label, fontsize=13, labelpad=10)
        if i in [6,7,8]:
            ax[i].set_xlabel('Apparent Magnitude', fontsize=13)

ax[-1].set_xlabel('Apparent Magnitude', fontsize=13)
ax[-1].set_xlim(13.5, 31.5)
ax[-1].set_ylim(-0.55, 6.5)
ax[-1].tick_params(labelsize=12)
ax[-1].legend(ncols=2, fontsize=10, title='FLAGS-I', loc='lower right')

if config.save:
    fig.savefig(f'{config.plots_dir}/obs_counts.png')
    fig.savefig(f'{config.plots_dir}/obs_counts.pdf')
plt.show()
