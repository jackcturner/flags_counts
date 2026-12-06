"""
Construct Figure A1 of FLAGS-I, showing the difference between the 
observed counts and those produced by EAGLE when varying the forward 
modelling assumptions.
"""

import h5py
import matplotlib.pyplot as plt
import cmasher

from flags_counts import config

bands = config.flags_bands
obs_catalogue = config.counts_path
model_catalogue = config.model_path

# Available variations and how to plot them.
sps_vars = {'BPASS (fiducial)': 'EAGLE', 'FSPS': 'FSPS', 
                  'BC03': 'BC03', 'M13': 'M13'}
styles = ['--', '-.', ':', '-']

# Ensure fiducial BPASS matches its original colour.
cmap = plt.get_cmap('cmr.tropical')
orig_sims = config.sims
bpass_colour = cmap(orig_sims.index('EAGLE') / len(orig_sims))

colours = [bpass_colour] + [cmap((k) / len(sps_vars)) for k, i in enumerate(sps_vars) if i != 'BPASS (fiducial)']

# Set up the plot.
fig, ax = plt.subplots(3, 3, figsize=(15, 12), sharex=True, sharey=True)
fig.subplots_adjust(wspace=0.0, hspace=0.0)
ax = ax.flatten()

model_handles = {}

# For each band.
for i, band in enumerate(bands):

    # Load the observed counts and plot the uncertainty range.
    with h5py.File(obs_catalogue, 'r') as cat:

        path = f'{band}/fiducial'
        if f'{path}/bin_centres' not in cat:
            continue

        centres = cat[f'{path}/bin_centres'][:]
        counts = cat[f'{path}/N'][:]

        ax[i].axhline(0, color='black', linestyle='--', alpha=0.5)
        ax[i].fill_between(centres, -cat[f'{path}/N_l'][:], cat[f'{path}/N_u'][:], 
                           facecolor='0.9', edgecolor='none', linewidth=0)

    # Plot the ratio of each model variation to the fiducial counts.
    with h5py.File(model_catalogue, 'r') as sim_data:

        for label, sim_key in sps_vars.items():

            j = list(sps_vars.keys()).index(label)

            if f'{sim_key}/{band}/N' not in sim_data:
                continue

            counts_mod = sim_data[f'{sim_key}/{band}/N'][:]

            line = ax[i].plot(
                centres, counts_mod - counts,
                color=colours[j], alpha=0.8,
                linestyle=styles[j], label=label, linewidth=2
            )

            # Use a single label for each model.
            if label not in model_handles:
                model_handles[label] = line[0]

    # Tidy up the plot.
    ax[i].text(0.95, 0.95, band, transform=ax[i].transAxes, ha='right', va='top', fontsize=12, backgroundcolor='white')

    ax[i].set_ylim(-0.75, 0.75)
    ax[i].set_xlim(17.5, 29)

    show_y = i in [0, 3, 6]
    show_x = i in [5, 6, 7, 8]

    if show_y:
        label = 'log$_{10}(\\mathrm{N}_{\\mathrm{EAGLE}} / \\mathrm{N}_{\\mathrm{FLAGS-I}})$'
        ax[i].set_ylabel(label, fontsize=13, labelpad=7)
    if show_x:
        ax[i].set_xlabel('Apparent Magnitude', fontsize=13)
    ax[i].tick_params(labelleft=show_y, labelbottom=show_x, labelsize=11)

ax[-1].axis('off')
handles = [model_handles[label] for label in model_handles]
labels = [label for label in model_handles]
ax[-1].legend(handles, labels, ncols=2, fontsize=12, bbox_to_anchor=(0.5, 0.45),
              title='EAGLE Variations', title_fontsize=13, loc='center')

if config.save:
    fig.savefig(f'{config.plots_dir}/eagle_sps_variations.pdf')
    fig.savefig(f'{config.plots_dir}/eagle_sps_variations.png')
plt.show()