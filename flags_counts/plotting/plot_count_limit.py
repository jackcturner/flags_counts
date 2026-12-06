"""
Construct Figure 10 of FLAGS-I, determining and plotting the magnitude 
limit at which the faint end of the counts diverges from a power-law.
"""

import h5py
import numpy as np
import matplotlib.pyplot as plt
import cmasher

from flags_counts import config

# The models to plot.
sims = ['EAGLE', 'SCSAM']
sims_all = config.sims
cmap = plt.get_cmap('cmr.tropical')

# Set up the plot.
fig, ax = plt.subplots(figsize=(3.78, 3.25))

with h5py.File(config.model_path, 'r') as f:

    for sim in sims:

        # Plot the counts for each model.
        x = f[f'{sim}/centres'][:]
        y = f[f'{sim}/JWST/NIRCam.F444W/N'][:]

        ax.plot(x, y, label=sim, color=cmap(sims_all.index(sim)/len(sims_all)), linewidth=2)

        # Fit and plot over the 21-25 magnitude range.
        fit_mask = (x >= 21) & (x <= 25)
        m, c = np.polyfit(x[fit_mask], y[fit_mask], 1)

        yfit = m * x + c
        ax.plot(x, yfit, '--', color=cmap((sims_all.index(sim)+1)/len(sims_all)), linewidth=1.5)

        # Find where the predictions diverge from power-law by >1%.
        delta = np.log10(0.99)
        search_mask = x > 25

        diff = y[search_mask] - yfit[search_mask]
        below = diff < delta

        if np.any(below):
            mag99 = x[search_mask][below][0]
            print(f"First 99% crossing at magnitude = {mag99:.2f}")
        else:
            print("No 99% crossing found in the plotted range.")

# Indicate fit region and fiducial SCSAM limit.
ax.axvspan(21, 25, color='grey', alpha=0.1)
ax.axvline(28.25, color='grey', linestyle=':', alpha=0.5, zorder=0)

# Tidy up the plot.
ax.set_ylim(3.55, 6.25)
ax.set_xlim(19, 31.5)

ax.set_xlabel('$m_{\mathrm{F444W}}$')
label = 'log$_{10}\\bigl(\\mathrm{N} \ / \ \\mathrm{deg}^{-2}\\bigr)\ \\delta_{\\mathrm{m}}$'
ax.set_ylabel(label)

ax.legend(fontsize=9)

if config.save:
    fig.savefig(f'{config.plots_dir}/faint_limit_fit.png')
    fig.savefig(f'{config.plots_dir}/faint_limit_fit.pdf')
plt.show()