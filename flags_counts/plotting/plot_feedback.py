"""
Construct Figure 12 of FLAGS-I, showing the stellar mass, SNe mass loading 
factors and ejected gas fractions for SAGE and SC-SAM as a function of 
halo mass.
"""

import h5py
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

from astropy.table import Table

from flags_counts import config

# Define some functions to help with plotting.
def binned_stats(x, y, bins):
    """
    Compute the percentiles of y in bins of x.

    Arguments
    ---------
    x (array-like)
        The x values to bin.
    y (array-like)
        The y values to compute percentiles of.
    bins (array-like)
        The bin edges to use for binning x.

    Returns
    -------
    xc (array-like)
        The bin centres.
    p16, med, p84 (array-like)
        The 16th, 50th (median), and 84th percentiles of y in each bin.
    """

    xc = (bins[:-1] + bins[1:]) / 2

    p16 = np.full(len(xc), np.nan)
    med = np.full(len(xc), np.nan)
    p84 = np.full(len(xc), np.nan)

    for i in range(len(bins) - 1):
        s = (x >= bins[i]) & (x < bins[i + 1])

        if np.sum(s) > 0:
            p16[i] = np.percentile(y[s], 16)
            med[i] = np.percentile(y[s], 50)
            p84[i] = np.percentile(y[s], 84)

    return xc, p16, med, p84


def plot_binned(ax, x, y, bins, color, label):
    """
    Plot the median and 1-sigma range of y in bins of x.
    
    Arguments
    ---------
    ax (matplotlib.axes.Axes)
        The axes to plot on.
    x (array-like)
        The x values to bin.
    y (array-like)
        The y values to compute percentiles of.
    bins (array-like)
        The bin edges to use for binning x.
    color (str)
        The color to use for the median line and shaded region.
    label (str)
        The label to use for the median line in the legend.
        
    Returns
    -------
    line (matplotlib.lines.Line2D)
        The line object for the median line.
    """

    # Compute the binned statistics.
    xc, p16, med, p84 = binned_stats(x, y, bins)

    # Plot the shaded 1-sigma band and the median line.
    ax.fill_between(xc, p16, p84, color=color, alpha=0.2, linewidth=0, zorder=2)
    line, = ax.plot(xc, med, color=color, linewidth=2, label=label, zorder=3)

    return line

# The prescriptions for SNe feedback.
def scsam_loading(Vmax):
    """
    Compute the mass loading factor using the SC-SAM prescription.
    """
    return 1.7 * ((200 / Vmax) ** 2.8)
def sage_loading(Vvir):
    """
    Compute the mass loading factor using the SAGE prescription.
    """
    return (0.3 * (630 **2)/(Vvir ** 2))

def scsam_eject_frac(Vvir):
    """
    Compute the fraction of gas ejected using the SC-SAM prescription.
    """
    return (1 + ((Vvir/120)**6))**(-1)
def sage_eject_frac(Vvir):
    """
    Compute the fraction of gas ejected using the SAGE prescription.
    """
    meject = (0.3 * (630 **2)/(Vvir ** 2)) - 3.0
    mreheat = 3.0
    return meject / (meject + mreheat)

# Set up the plot.
fig, ax = plt.subplots(3, 1, figsize=(3.78, 10.75), sharex=True)
fig.subplots_adjust(hspace=0.0)

# The halo mass bins to use.
bins = np.linspace(9.8, 13, 35)

sage_color = "#1F77B4"
scsam_color = "#D62728"

# Start with SAGE.
with h5py.File(f"{config.data_dir}/sim/sage_flags_counts.hdf5", "r") as data:

    # Extract stellar mass, classification and halo properties.
    mass = np.log10(data["Total_Stellar_Mass"][:] * 1e10 / 0.678)
    central = data["Galaxy_Classification"][:]

    mvir = np.log10(data["Mvir"][:] * 1e10 / 0.678)
    vmax = data["Vmax"][:]
    vvir = data["Vvir"][:]

    # Use only central galaxies and match the SCSAM cuts.
    s = (mass > 7.0) & (mvir > 10.0) & (central == 0)

    # Plot the stellar-halo mass relation.
    plot_binned(ax[0], mvir[s], mass[s], bins, sage_color, "SAGE")

    # Plot loading factors using the SCSAM and fiducial 
    # SAGE prescriptions.
    scsam_loadings = scsam_loading(vmax)
    sage_loadings = sage_loading(vvir)

    plot_binned(ax[1], mvir[s], sage_loadings[s], bins, sage_color, "SAGE (Fiducial SNe)")
    plot_binned(ax[1], mvir[s], scsam_loadings[s], bins, scsam_color, "SAGE (SC-SAM SNe)" )

    # Plot the fraction of gas ejected using both prescriptions.
    scsam_eject = scsam_eject_frac(vvir)
    sage_eject = sage_eject_frac(vvir)

    plot_binned(ax[2], mvir[s], sage_eject[s], bins, sage_color, "SAGE (Fiducial SNe)")

    plot_binned(ax[2], mvir[s], scsam_eject[s], bins, scsam_color, "SAGE (SC-SAM SNe)")

# Also plot the stellar-halo mass relation for SC-SAM.
data = Table.read(f"{config.data_dir}/sim/sam-jwst-wide.fits")

mass = np.log10(data["mstar"] * 1e10)
mvir = np.log10(data["m_vir"] * 1e10)
gal_type = data["gal_type"]

s = (mass > 7.0) & (gal_type == 0) & (mvir > 10.0)

plot_binned(ax[0], mvir[s], mass[s], bins, '#2CA02C', "SC-SAM")

# Tidy up the plot.
ax[0].set_xlim(10.05, 11.99)
ax[2].set_xticks([10.2, 10.6, 11.0, 11.4, 11.8])

ax[0].set_ylim(7.01, 10.75)
ax[1].set_ylim(1.5, 95)
ax[2].set_ylim(0.5, 1.025)

ax[0].set_ylabel(r'$\log_{10}(M_\star/\mathrm{M}_\odot)$')
ax[1].set_ylabel(r'$\dot{m}_{\mathrm{heat}} \ / \ \dot{m}_{\ast}$')
ax[2].set_ylabel(r'$f_{\mathrm{eject}}$')
ax[2].set_xlabel(r'$\log_{10}(M_{\rm vir}\ / \ \mathrm{M}_\odot)$')

ax[0].legend(fontsize=9)
ax[1].legend(fontsize=9)

if config.save:
    fig.savefig(f'{config.plots_dir}/feedback_comparison.png')
    fig.savefig(f'{config.plots_dir}/feedback_comparison.pdf')
plt.show()