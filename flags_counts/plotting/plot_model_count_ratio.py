"""
Construct Figure 11 of FLAGS-I, showing the ratio of model to observed 
counts for each band.
"""

import h5py
import matplotlib.pyplot as plt
import cmasher

from flags_counts import config

bands = config.flags_bands
obs_catalogue = config.counts_path

# The models and how to plot them.
model_catalogue = config.model_path
sims = config.sims
styles = ['-', '--', '-.', ':', '-', '--', '-.', ':', '-']
cmap = plt.get_cmap('cmr.tropical')

# Set up the plot.
fig, ax = plt.subplots(3, 3, figsize=(15, 13), sharex=True, sharey=True)
fig.subplots_adjust(wspace=0.0, hspace=0.0)
ax = ax.flatten()

model_handles = {}
for i, band in enumerate(bands):

    with h5py.File(obs_catalogue, 'r') as cat:

        path = f'{band}/fiducial'
        if f'{path}/bin_centres' not in cat:
            continue

        # Load the observed data and plot the error ranges.
        centres = cat[f'{path}/bin_centres'][:]
        counts = cat[f'{path}/N'][:]

        ax[i].axhline(0, color='black', linestyle='--', alpha=0.5)
        ax[i].fill_between(centres, -cat[f'{path}/N_l'][:], cat[f'{path}/N_u'][:], 
                           facecolor='0.9', edgecolor='none', linewidth=0)

    with h5py.File(model_catalogue, 'r') as sim_data:

        # Extract the counts for each model.
        for j, sim in enumerate(sims):

            if f'{sim}/{band}/N' not in sim_data:
                continue

            counts_mod = sim_data[f'{sim}/{band}/N'][:]

            # Plot with a nice label.
            if '_' in sim:
                label = sim.replace('_', '$_{\\mathrm{') + '}}$'
            else:
                label = sim

            line = ax[i].plot(centres, counts_mod - counts, color=cmap(j / len(sims)), alpha=0.8, 
                              linestyle=styles[j], label=label)
            
            if label not in model_handles:
                model_handles[label] = line[0]

    # Tidy up the plot.
    show_y = i in [0, 3, 6]
    show_x = i in [5, 6, 7, 8]

    ax[i].set_ylim(-0.75, 0.75)
    ax[i].set_xlim(17.5, 29)

    ax[i].tick_params(labelleft=show_y, labelbottom=show_x, labelsize=11)
    ax[i].text(0.95, 0.95, band, transform=ax[i].transAxes, ha='right', va='top', fontsize=12,
               backgroundcolor='white')

    if show_y:
        label = 'log$_{10}(\\mathrm{N}_{\\mathrm{model}} / \\mathrm{N}_{\\mathrm{FLAGS-I}})$'
        ax[i].set_ylabel(label, fontsize=13, labelpad=7)
    if show_x:
        ax[i].set_xlabel('Apparent Magnitude', fontsize=13)

# Add common legend in unoccupied subplot.
ax[-1].axis('off')
handles = [model_handles[label] for label in model_handles]
labels = [label for label in model_handles]
ax[-1].legend(handles, labels, ncols=2, fontsize=12, bbox_to_anchor=(0.5, 0.45), title='Models',
              title_fontsize=13, loc='center')

if config.save:
    fig.savefig(f'{config.plots_dir}/model_ratios.pdf')
    fig.savefig(f'{config.plots_dir}/model_ratios.png')
plt.show()