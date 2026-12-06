"""
Convert survey information stored in a FITS file to an HDF5 file.
The public info file is already converted.
"""

from astropy.table import Table
import h5py

from flags_counts import config

bands = [band.split('.')[-1].lower() for band in config.flags_bands]
panoramic_surveys = [f'panoramic_{field}' for field in config.panoramic_fields]
surveys = config.surveys + panoramic_surveys

bins = config.bins
centres = (bins[:-1] + bins[1:]) / 2

# Read the info in fits table format.
data = Table.read(f'{config.data_dir}/combined_internal_flags1_info.fits')

# Create a new hdf5 file to store the info.
with h5py.File(config.info_path, 'w') as f:
    
    # Select the row corresponding to the survey and band, and 
    # create a group.
    for survey in surveys:
        f.require_group(survey)
        
        for band in bands:
            s = [i == f'{survey}_{band}' for i in data['filter']]

            if sum(s) == 0:
                continue

            path = f'{survey}/JWST/NIRCam.{band.upper()}'
            f.require_group(path)

            # Add the area and depth values.
            f[f'{path}/area'] = data[s]['area'].item()
            f[f'{path}/area'].attrs['Units'] = 'deg^2'
            f[f'{path}/area'].attrs['Description'] = 'Total unmasked science area.'

            f[f'{path}/depth'] = data[s]['depth'].item()
            f[f'{path}/depth'].attrs['Units'] = 'nJy'
            f[f'{path}/depth'].attrs['Description'] = '5-sigma point source depth.'

            # Add the magnitude dependent completeness.
            c = []
            cl = []
            cu = []
            for cen in centres:
                cl.append(data[s][f'cl_{cen}'].item())
                c.append(data[s][f'c_{cen}'].item())
                cu.append(data[s][f'cu_{cen}'].item())

            f[f'{path}/completeness'] = c
            f[f'{path}/completeness'].attrs['Units'] = 'Dimensionless'
            f[f'{path}/completeness'].attrs['Description'] = 'Magnitude dependent completeness.'
            f[f'{path}/completeness_l'] = cl
            f[f'{path}/completeness_l'].attrs['Units'] = 'Dimensionless'
            f[f'{path}/completeness_l'].attrs['Description'] = 'Lower 1-sigma uncertainty on the magnitude dependent completeness.'
            f[f'{path}/completeness_u'] = cu
            f[f'{path}/completeness_u'].attrs['Units'] = 'Dimensionless'
            f[f'{path}/completeness_u'].attrs['Description'] = 'Upper 1-sigma uncertainty on the magnitude dependent completeness.'

            # Find the 80% completeness limit.
            mag_limit = 10000
            for i, val in enumerate(c):
                if val < 0.8:
                    mag_limit = min(centres[i], mag_limit)

            f[f'{path}/completeness_limit'] = mag_limit
            f[f'{path}/completeness_limit'].attrs['Units'] = 'ABmag'
            f[f'{path}/completeness_limit'].attrs['Description'] = 'Magnitude at which completeness falls below 80%.'

            # Add the bin centres for completeness.
            f[f'{path}/bin_centres'] = centres
            f[f'{path}/bin_centres'].attrs['Units'] = 'ABmag'
            f[f'{path}/bin_centres'].attrs['Description'] = 'Centres of magnitude completeness bins.'