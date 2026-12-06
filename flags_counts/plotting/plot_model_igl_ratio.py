"""
Construct Figure 13 of FLAGS-I, showing the ratio of model to observed 
IGL for each band.
"""

import h5py
import numpy as np
import matplotlib.pyplot as plt
import cmasher

from flags_counts import config
from flags_counts.utils import _wav, _resample_counts

def _igl_from_counts(mag, log_counts, wav_microns):
    """
    Compute simple IGL from individual magnitude bins.

    Arguments
    ---------
    mag (array-like)
        The magnitude bin centres.
    log_counts (array-like)
        The log counts in each bin.
    wav_microns (float)
        The central wavelength of the band in microns.
    
    Returns
    -------
    igl (float)
        The estimated IGL in nW m^-2 sr^-1.
    """

    flux_si = 3631e-26 * np.power(10.0, -0.4 * mag)
    igl = np.sum(np.power(10.0, log_counts) * flux_si)
    igl = igl * 3282.1 * 1e9 * (3e8 / (wav_microns * 1e-6))

    return igl

seed = config.random_seed
rng = np.random.default_rng(seed)

bands = config.flags_bands
obs_catalogue = config.counts_path

# The sims and how to plot them.
model_catalogue = config.model_path
sims = config.sims
markers = ['o', 's', '^', 'v', 'D', 'p', 'H', 'P', 'X']
cmap = plt.get_cmap('cmr.tropical')

# Magnitude range over which to compute the IGL.
mag_cut = (18, 28.5)

# Set up the plot.
fig, ax = plt.subplots(1, 1, figsize=(8, 3.5))

# Number of resamples to use for observational uncertainty estimation.
n_mc = 3000

obs_median = {}
obs_low = []
obs_high = []

with h5py.File(obs_catalogue, 'r') as cat:

    # Extract the observed counts in each band.
    for band in bands:
        wav = _wav(band)

        path = f'{band}/fiducial'
        if f'{path}/bin_centres' not in cat:
            continue

        centres = cat[f'{path}/bin_centres'][:]
        counts = cat[f'{path}/N'][:]
        counts_lo = cat[f'{path}/N_l'][:]
        counts_up = cat[f'{path}/N_u'][:]

        # Select bins in the defined magnitude range.
        s_ = (centres > mag_cut[0]) & (centres < mag_cut[1])

        centres = centres[s_]
        counts = counts[s_]
        counts_lo = counts_lo[s_]
        counts_up = counts_up[s_]

        samples = []
        for _ in range(n_mc):

            # Resample counts within their uncertainties and compute 
            # the corresponding IGL.
            counts_resampled = _resample_counts(counts, counts_lo, counts_up, rng)

            mag_offset = rng.normal(0, 0.011)
            x_resampled = centres + mag_offset

            samples.append(_igl_from_counts(x_resampled, counts_resampled, wav))

        samples = np.array(samples)

        # Compute the median with uncertainty ranges.
        med = np.median(samples)
        obs_median[band] = med
        obs_low.append(np.percentile(samples, 16))
        obs_high.append(np.percentile(samples, 84))

med = list(obs_median.values())

# Add some fill values for plotting nicely.
wavs = [_wav(band) for band in obs_median]
wavs.append(10)
wavs.insert(0, 0.5)

obs_low.insert(0, obs_low[0])
obs_low.append(obs_low[-1])
obs_high.insert(0, obs_high[0])
obs_high.append(obs_high[-1])
med.insert(0, med[0])
med.append(med[-1])

med = np.array(med)
obs_low = np.array(obs_low)
obs_high = np.array(obs_high)

# Plot the uncertainty on the observed IGL.
ax.axhline(0, color='grey', linestyle='--', linewidth=1, zorder=0)
ax.fill_between(wavs, np.log10(obs_low/med), np.log10(obs_high/med), color='gray', alpha=0.5, zorder=0)

rows = []
with h5py.File(model_catalogue, 'r') as sim_data:

    # For each model and band,
    for i, sim in enumerate(sims):

        wavs = []
        vals = []

        for band in bands:

            if f'{sim}/{band}/N' not in sim_data:
                continue
            if band not in obs_median:
                continue

            # get the wavelength and observed data.
            wav = _wav(band)
            obs_igl = obs_median[band]

            # Compute model IGL over the same magnitude range.
            centres_mod = sim_data[f'{sim}/centres'][:]
            s = (centres_mod >= mag_cut[0]) & (centres_mod <= mag_cut[1])

            counts_mod = sim_data[f'{sim}/{band}/N'][s]
            centres_mod = centres_mod[s]

            model_igl = _igl_from_counts(centres_mod, counts_mod, wav)

            vals.append(np.log10(model_igl / obs_igl))
            wavs.append(wav)

        # Plot the IGL ratio for this model.
        label = sim.replace('_', '$_{\\mathrm{') + '}}$' if '_' in sim else sim
        ax.scatter(wavs, vals, label=label, marker=markers[i], color=cmap((i+1)/(len(sims)+1)), s=35, alpha=1)

# Tidy up the plot.
ax.set_xlim(0.7, 4.64)
ax.set_ylim(-0.19, 0.55)
ax.set_xlabel('Wavelength / $\\mu$m')
ax.set_ylabel(r'$\log_{10}(\mathrm{IGL}_{\mathrm{model}} / \mathrm{IGL}_{\mathrm{obs}})$')

ax.legend(ncols=3, loc='upper right', columnspacing=0.75)

if config.save:
    fig.savefig(f'{config.plots_dir}/model_igl_ratio.png')
    fig.savefig(f'{config.plots_dir}/model_igl_ratio.pdf')
plt.show()
