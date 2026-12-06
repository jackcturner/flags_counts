"""
Measure and combine the number counts and energy densities from different 
models into a single catalogue. See Section 2.2 in the FLAGS-I paper
for directions to the original data sources.
"""

import h5py
import numpy as np
from astropy.table import Table
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d

from flags_counts import config

bins = config.bins
centres = (bins[1:] + bins[:-1])/2 

# Save to the catalogue, or just see the plot?
save = True

cat_path = config.model_path

# Each block generally follows the same structure.
# Indicate the bands available for this model and the sky area.
# Compute the counts and energies in each bin and save to the 
# combined catalogue.

bands = ['F090W', 'F115W', 'F150W', 'F200W', 'F277W', 'F356W', 'F410M', 'F444W']
area = 10 * (11 * 11)/3600

# Open the combined catalogue.
with h5py.File(cat_path, 'a') as f:

    # Create a new group for this model.
    if save:
        f.require_group('JAGUAR')
        f.require_group('JAGUAR/JWST')
        if 'JAGUAR/centres' in f:
            del f['JAGUAR/centres']
        f['JAGUAR/centres'] = centres

    f['JAGUAR'].attrs['Reference'] = 'arXiv:1802.05272'

    # Read the model data.
    data = Table.read(f'{config.data_dir}/sim/gds_jaguar.fits')
    data = data[data['mStar'] > 6.0]

    # Save the counts and energies in each band.
    for band in bands:

        mag = -2.5 * np.log10(data[f'NRC_{band}_fnu']/1e9) + 8.90

        values, _ = np.histogram(mag, bins = bins)
        values = values.astype('float64')
        values /= area

        centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
        energies = np.log10(values * centres_en)

        if save:
            path = f'JAGUAR/JWST/NIRCam.{band}'
            if path in f:
                del f[path]
                
            f[f'{path}/N'] = np.log10(values)
            f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
            f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

            f[f'{path}/E'] = energies
            f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
            f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'
        
        # Plot the counts to check they look reasonable.
        plt.plot(centres, np.log10(values), label=band)

plt.title('JAGUAR')
plt.xlabel('$m_{\\mathrm{AB}}$')
plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
plt.legend()
plt.show()

bands = ['f090', 'f115', 'f150', 'f200', 'f277', 'f356', 'f444'] 
area = 1.0

with h5py.File(cat_path, 'a') as f:

    if save:
        f.require_group('DREaM')
        f.require_group('DREaM/JWST')
        if 'DREaM/centres' in f:
            del f['DREaM/centres']
        f['DREaM/centres'] = centres

    f['DREaM'].attrs['Reference'] = 'arXiv:2110.10703'

    data = Table.read(f'{config.data_dir}/sim/DREaM_main.fits')
    data = data[np.log10(data['M_gal']) > 6.0]

    for band in bands:

        mag = data[band]
        values, _ = np.histogram(mag, bins=bins)
        values = values.astype('float64')
        values /= area

        centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
        energies = np.log10(values * centres_en)

        if save:
            path = f'DREaM/JWST/NIRCam.{band.upper()}W'
            if path in f:
                del f[path]

            f[f'{path}/N'] = np.log10(values)
            f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
            f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

            f[f'{path}/E'] = energies
            f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
            f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'

        plt.plot(centres, np.log10(values), label=band)

plt.title('DREaM')
plt.xlabel('$m_{\\mathrm{AB}}$')
plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
plt.legend()
plt.show()

bands = ['F090W', 'F115W', 'F150W', 'F200W', 'F277W', 'F356W', 'F410M', 'F444W']
area = 46/3600

with h5py.File(cat_path, 'a') as f:

    if save:
        f.require_group('SPRITZ_1')
        f.require_group('SPRITZ_1/JWST')
        if 'SPRITZ_1/centres' in f:
            del f['SPRITZ_1/centres']
        f['SPRITZ_1/centres'] = centres

    f['SPRITZ_1'].attrs['Reference'] = 'arXiv:2111.11453'

    data = Table.read(f'{config.data_dir}/sim/gds_spritz_1_po-1_2p.fits')
    data = data[data['M'] > 6.0]

    for band in bands:

        mag = -2.5 * np.log10(data[f'JWST_NIRCam_{band}']/1e6) + 8.90

        values, _ = np.histogram(mag, bins = bins)
        values = values.astype('float64')
        values /= area

        centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
        energies = np.log10(values * centres_en)

        if save:
            path = f'SPRITZ_1/JWST/NIRCam.{band}'
            if path in f:
                del f[path]
            f[f'{path}/N'] = np.log10(values)
            f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
            f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

            f[f'{path}/E'] = energies
            f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
            f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'

        plt.plot(centres, np.log10(values), label=band)

plt.title('Spritz_1')
plt.xlabel('$m_{\\mathrm{AB}}$')
plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
plt.legend()
plt.show()

bands = ['F090W', 'F115W', 'F150W', 'F200W', 'F277W', 'F356W', 'F410M', 'F444W']
area = 46/3600

with h5py.File(cat_path, 'a') as f:

    if save:
        f.require_group('SPRITZ_4')
        f.require_group('SPRITZ_4/JWST')
        if 'SPRITZ_4/centres' in f:
            del f['SPRITZ_4/centres']
        f['SPRITZ_4/centres'] = centres

    f['SPRITZ_4'].attrs['Reference'] = 'arXiv:2111.11453'

    data = Table.read(f'{config.data_dir}/sim/gds_spritz_1_po-4_2p.fits')
    data = data[data['M'] > 6.0]

    for band in bands:

        mag = -2.5 * np.log10(data[f'JWST_NIRCam_{band}']/1e6) + 8.90

        values, _ = np.histogram(mag, bins = bins)
        values = values.astype('float64')
        values /= area

        centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
        energies = np.log10(values * centres_en)

        if save:
            path = f'SPRITZ_4/JWST/NIRCam.{band}'
            if path in f:
                del f[path]
            f[f'{path}/N'] = np.log10(values)
            f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
            f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

            f[f'{path}/E'] = energies
            f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
            f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'

        plt.plot(centres, np.log10(values), label=band)

plt.title('Spritz_4')
plt.xlabel('$m_{\\mathrm{AB}}$')
plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
plt.legend()
plt.show()

# GALFORM is already in counts form. Just interpolate and extract in
# correct bins.
bands = ['f090w', 'f115w', 'f150w', 'f200w', 'f277w', 'f356w', 'f444w']

with h5py.File(cat_path, 'a') as f:

    if save:
        f.require_group('GALFORM')
        f.require_group('GALFORM/JWST')
        if 'GALFORM/centres' in f:
            del f['GALFORM/centres']
        f['GALFORM/centres'] = centres

    f['GALFORM'].attrs['Reference'] = '	arXiv:1702.02146'

    for band in bands:
        data = Table.read(f'{config.data_dir}/sim/galform_{band}_fiducial.csv', 
                          names=['mag', 'eta'])

        m = data['mag'][::-1]
        eta_arcmin = data['eta'][::-1]
        eta_deg = 3600.0 * eta_arcmin

        # Interpolate to get eta as a function of magnitude.
        func = interp1d(m, eta_deg, bounds_error=False, fill_value=0)

        eta1 = func(centres - 0.25)
        eta2 = func(centres + 0.25)
        N_bin = eta2 - eta1
        logN_per_0p5 = np.log10(N_bin)

        centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
        energies = np.log10(N_bin * centres_en)

        if save:
            path = f'GALFORM/JWST/NIRCam.{band.upper()}'
            if path in f:
                del f[path]
            f[f'{path}/N'] = logN_per_0p5
            f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
            f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

            f[f'{path}/E'] = energies
            f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
            f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'

        plt.plot(centres, logN_per_0p5, label=band.upper())

plt.title('GALFORM')
plt.xlabel('$m_{\\mathrm{AB}}$')
plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
plt.legend()
plt.show()

bands = ['f090w', 'f115w', 'f150w', 'f200w', 'f277w', 'f356w', 'f444w']

with h5py.File(cat_path, 'a') as f:

    if save:
        f.require_group('GALFORM_EFB')
        f.require_group('GALFORM_EFB/JWST')
        if 'GALFORM_EFB/centres' in f:
            del f['GALFORM_EFB/centres']
        f['GALFORM_EFB/centres'] = centres

    f['GALFORM_EFB'].attrs['Reference'] = 'arXiv:1702.02146'

    for band in bands:
        data = Table.read(f'{config.data_dir}/sim/galform_{band}_evolve.csv', names=['mag', 'eta'])

        m = data['mag'][::-1]
        eta_arcmin = data['eta'][::-1]
        eta_deg = 3600.0 * eta_arcmin

        # Interpolate to get eta as a function of magnitude.
        func = interp1d(m, eta_deg, bounds_error=False, fill_value=0)

        eta1 = func(centres - 0.25)
        eta2 = func(centres + 0.25)
        N_bin = eta2 - eta1
        logN_per_0p5 = np.log10(N_bin)

        centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
        energies = np.log10(N_bin * centres_en)

        if save:
            path = f'GALFORM_EFB/JWST/NIRCam.{band.upper()}'
            if path in f:
                del f[path]
                
            f[f'{path}/N'] = logN_per_0p5
            f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
            f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

            f[f'{path}/E'] = energies
            f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
            f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'

        plt.plot(centres, logN_per_0p5, label=band.upper())

plt.title('GALFORM_EFB')
plt.xlabel('$m_{\\mathrm{AB}}$')
plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
plt.legend()
plt.show()

bands = ['F090W', 'F115W', 'F150W', 'F200W', 'F277W', 'F356W', 'F410M', 'F444W']
area = 0.280583333

with h5py.File(cat_path, 'a') as f:

    if save:
        f.require_group('SCSAM')
        f.require_group('SCSAM/JWST')
        if 'SCSAM/centres' in f:
            del f['SCSAM/centres']
        f['SCSAM/centres'] = centres

    f['SCSAM'].attrs['Reference'] = 'arXiv:2206.13521'

    data = Table.read(f'{config.data_dir}/sim/sam-jwst-wide.fits')

    for band in bands:

        values, _ = np.histogram(data[f'NIRCam_{band}_dust'], bins=bins)
        values = values.astype('float64')

        centres_en = 3631 * np.power(10, -0.4*centres) / 1e26

        values /= area
        energies = np.log10(values * centres_en)

        if save:
            path = f'SCSAM/JWST/NIRCam.{band}'
            if path in f:
                del f[path]
                
            f[f'{path}/N'] = np.log10(values)
            f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
            f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

            f[f'{path}/E'] = energies
            f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
            f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'

        plt.plot(centres, np.log10(values), label=band)

plt.title('SC-SAM')
plt.xlabel('$m_{\\mathrm{AB}}$')
plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
plt.legend()
plt.show()

bands = ['F090W', 'F115W', 'F150W', 'F200W', 'F277W', 'F356W', 'F410M', 'F444W']
area = 0.280583333

with h5py.File(cat_path, 'a') as f:

    if save:
        f.require_group('SAGE')
        f.require_group('SAGE/JWST')
        if 'SAGE/centres' in f:
            del f['SAGE/centres']
        f['SAGE/centres'] = centres

    f['SAGE'].attrs['Reference'] = 'arXiv:1403.5270'

    with h5py.File(f'{config.data_dir}/sim/sage_flags_counts.hdf5', 'r') as data:

        for band in bands:

            # Selection consistent with SCSAM.
            s = ((np.log10(data['Total_Stellar_Mass'][:] * 1e10 / 0.678) > 7.0) & 
                 (np.log10(data['Mvir'][:] * 1e10 / 0.678) > 10.0))

            values, _ = np.histogram(data[f'JWST_NIRCAM_{band}_Apparent'][s], bins=bins)
            values = values.astype('float64')
            values /= area

            centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
            energies = np.log10(values * centres_en)

            if save:
                path = f'SAGE/JWST/NIRCam.{band}'
                if path in f:
                    del f[path]

                f[f'{path}/N'] = np.log10(values)
                f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
                f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

                f[f'{path}/E'] = energies
                f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
                f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'

            plt.plot(centres, np.log10(values), label=band)

plt.title('SAGE')
plt.xlabel('$m_{\\mathrm{AB}}$')
plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
plt.legend()
plt.show()

bands = ['F090W', 'F115W', 'F150W', 'F200W', 'F277W', 'F356W', 'F410M', 'F444W']

with h5py.File(cat_path, 'a') as f:

    if save:
        f.require_group('EAGLE')
        f.require_group('EAGLE/JWST')
        if 'EAGLE/centres' in f:
            del f['EAGLE/centres']
        f['EAGLE/centres'] = centres

    f['EAGLE'].attrs['Reference'] = 'arXiv:1407.7040'

    data = Table.read(f'{config.data_dir}/sim/EAGLE_bpass_fiducial.fits')

    for band in bands:

        values = np.array([data[c][data['filter'] == f'EAGLE_JWST/NIRCam.{band}'][0] 
                                for c in data.colnames if c != 'filter'])

        centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
        energies = np.log10(values * centres_en)

        if save:
            path = f'EAGLE/JWST/NIRCam.{band}'
            if path in f:
                del f[path]

            f[f'{path}/N'] = np.log10(values)
            f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
            f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

            f[f'{path}/E'] = energies
            f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
            f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'

        plt.plot(centres, np.log10(values), label=band)

plt.title('EAGLE')
plt.xlabel('$m_{\\mathrm{AB}}$')
plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
plt.legend()
plt.show()

# Now do the same for the EAGLE variations.
bands = ['F090W', 'F115W', 'F150W', 'F200W', 'F277W', 'F356W', 'F410M', 'F444W']

# Each set of counts is in a different file.
base_path = f'{config.data_dir}/sim/variations_v1406'
variations = {'BC03':f'{base_path}/EAGLE_bc03.fits', 'Calzetti':f'{base_path}/EAGLE_bpass_calzetti.fits', 
              'IMF_2p0':f'{base_path}/EAGLE_bpass_imf_2p0.fits', 'IMF_2p7':f'{base_path}/EAGLE_bpass_imf_2p7.fits',
              'LMC':f'{base_path}/EAGLE_bpass_lmc.fits', 'MW':f'{base_path}/EAGLE_bpass_mw.fits',
              'NONEB':f'{base_path}/EAGLE_bpass_no_neb.fits', 'Reprocessed':f'{base_path}/EAGLE_bpass_reprocessed.fits', 
              'SMC':f'{base_path}/EAGLE_bpass_smc.fits', 'FSPS':f'{base_path}/EAGLE_fsps.fits', 
              'M13':f'{base_path}/EAGLE_M13.fits'}

for name, data_path in variations.items():

    with h5py.File(cat_path, 'a') as f:

        if save:
            f.require_group(name)
            f.require_group(f'{name}/JWST')
            if f'{name}/centres' in f:
                del f[f'{name}/centres']
            f[f'{name}/centres'] = centres

        f[f'{name}'].attrs['Reference'] = 'arXiv:1407.7040'

        data = Table.read(data_path)

        for band in bands:

            values = np.array([data[c][data['filter'] == f'EAGLE_JWST/NIRCam.{band}'][0] 
                                    for c in data.colnames if c != 'filter'])

            centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
            energies = np.log10(values * centres_en)

            if save:
                path = f'{name}/JWST/NIRCam.{band}'
                if path in f:
                    del f[path]
                f[f'{path}/N'] = np.log10(values)
                f[f'{path}/N'].attrs['Units'] = 'deg^-2 (log10)'
                f[f'{path}/N'].attrs['Description'] = 'Counts per unit sky area.'

                f[f'{path}/E'] = energies
                f[f'{path}/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
                f[f'{path}/E'].attrs['Description'] = 'Energies per unit sky area.'

            plt.plot(centres, np.log10(values), label=band)

    plt.title(name)
    plt.xlabel('$m_{\\mathrm{AB}}$')
    plt.ylabel('$\\log_{10}(N \\ / \\ \\mathrm{deg}^{2})$')
    plt.legend()
    plt.show()