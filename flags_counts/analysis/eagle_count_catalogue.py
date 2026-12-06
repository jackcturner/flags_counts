"""
Measure the smooth galaxy number counts from a set of EAGLE snapshot 
photometry.
"""

import re
import h5py
from glob import glob

import numpy as np
from scipy.integrate import quad

from astropy.table import Table
from astropy import units as u
from astropy.cosmology import FlatLambdaCDM

from flags_counts import config

bands = config.flags_bands

bins = config.bins
centres = (bins[:-1] + bins[1:]) / 2

# EAGLE cosmology.
cosmo = FlatLambdaCDM(Om0=0.307, H0=67.77, Ob0=0.04825)

# The simulation volume to use.
volume="L0100N1504"
sim_vol = (100 * u.Mpc) ** 3

# Total and observed sky areas.
sky_area = 41253 * u.deg**2
obs_area = 1 * u.deg**2
area_factor = obs_area / sky_area

# The minimum stellar mass requirement [Msol].
mass_cut = 1e7

# The location of the photometry data and appropriate label.
label = 'bpass_fiducial'

folder_loc=f"{config.data_dir}/sim/Eagle"
variation = f'{volume}_bpass-2.2.1-bin_chabrier03-0.1,300.0_cloudy-c23.01-sps'
phot_loc= f"{folder_loc}/{variation}/PE/REFERENCE/data/"

phot_type = 'stellar_total'

# If true, remove the nebular contribution from the photometry.
no_neb = False

# List of available redshift snapshots.
snap_refs = ['photometry_002_z009p993',  'photometry_003_z008p988', 'photometry_004_z008p075', 
             'photometry_005_z007p050', 'photometry_006_z005p971', 'photometry_007_z005p487', 
             'photometry_008_z005p037', 'photometry_009_z004p485', 'photometry_010_z003p984', 
             'photometry_011_z003p528', 'photometry_012_z003p017', 'photometry_013_z002p478',
             'photometry_014_z002p237', 'photometry_015_z002p012', 'photometry_016_z001p737',  
             'photometry_017_z001p487', 'photometry_018_z001p259', 'photometry_019_z001p004',
             'photometry_020_z000p865', 'photometry_021_z000p736', 'photometry_022_z000p615', 
             'photometry_023_z000p503', 'photometry_024_z000p366', 'photometry_025_z000p271',
             'photometry_026_z000p183', 'photometry_027_z000p101', 'photometry_028_z000p000']

snap_zs = [float(re.search(r'z(\d{3})p(\d{3})', tag).group(1) + '.' + 
                 re.search(r'z(\d{3})p(\d{3})', tag).group(2)) for tag in snap_refs]
snap_zs = list(reversed(snap_zs))
snap_refs = list(reversed(snap_refs))

# Construct the table.
names = ['filter'] + [f'N_{mag_}' for mag_ in centres]
dtype = [str] + [float]*len(centres)
eagle_table = Table(names=names, dtype=dtype) 

count = 0

# For each band.
for band  in bands:

    phot_dataset = f"Galaxies/Stars/Photometry/Fluxes/{phot_type}/{band}"
    mass_dataset = f"Galaxies/Mstar"

    # Store counts in each magnitude bin at each redshift.
    z_mag = np.zeros(shape = (len(centres), len(snap_zs)))

    # Collect all the files for each snapshot.
    for snap in np.arange(len(snap_zs)):
        snap_path = f'{phot_loc}/{snap_refs[snap]}'
        file_paths = glob(f'{snap_path}/*.hdf5')

        mass = []
        mag = []
        for path in file_paths:

            with h5py.File(path, 'r') as f:

                try:
                    # Get the fluxes and magnitudes of each galaxy.
                    if no_neb == True:
                        rep_dataset = f"Galaxies/Stars/Photometry/Fluxes/stellar_reprocessed/{band}"
                        in_dataset = f"Galaxies/Stars/Photometry/Fluxes/stellar_incident/{band}"
                        flux = f[phot_dataset][:] + f[in_dataset][:] - f[rep_dataset][:]
                    else:
                        flux = f[f'{phot_dataset}'][:]
                        
                    mag += list(-2.5 * np.log10(flux/1e9) + 8.90)
                    mass += list(f[mass_dataset][:])

                # Some files are empty. Keep track of this just in case.
                except:
                    count += 1
                    continue

        mass = np.array(mass)
        mag = np.array(mag)

        # Apply mass cut and bin.
        s = mass > mass_cut

        # Bin by magnitude.
        values, edges = np.histogram(mag[s], bins=bins)
        values = values.astype(float)

        # Scale to density of sources in simulation volume.
        z_mag[:, snap] += values / sim_vol.value

    # Now for each magnitude bin.
    N_mag = []
    for i in np.arange(len(centres)):

        # Interpolate to get the smooth redshift evolution of the bin.
        p_z = z_mag[i, :]
        interp_p_z = lambda x: np.interp(x, snap_zs, p_z)

        # Define the integration function.
        def int_func(z):
            v_uni = (cosmo.differential_comoving_volume(z) * (4 * np.pi * u.sr)).value
            return interp_p_z(z) * v_uni

        # Integration gives total galaxies observed in that bin at z=0.
        N, Nerr = quad(int_func, min(snap_zs), max(snap_zs), limit=500, epsrel=1e-20)
        N_mag.append(N * area_factor)

    # Store full number count distribution in the table.
    row = [f'EAGLE_{band}'] + N_mag
    eagle_table.add_row(row)

eagle_table.write(f'{config.data_dir}/sim/EAGLE_{label}.fits', overwrite=False)
