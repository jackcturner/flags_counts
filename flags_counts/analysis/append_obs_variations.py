"""
Add counts measured under different SourceExtractor parameter choices to 
a fiducial set of counts catalogues.
"""

import h5py
import numpy as np

from flags_counts import config

bins = config.bins
centres = (bins[1:] + bins[:-1])/2   

surveys = config.surveys
var_path = f'{config.data_dir}/obs/variations'

# Variations plotted for a subset of bands.
bands = ['JWST/NIRCam.F115W', 'JWST/NIRCam.F277W', 'JWST/NIRCam.F444W']

# Construct a dictionary of varied parameter names and values.
filter_names = ['gauss_1.5_3x3', 'gauss_2.0_3x3', 'gauss_2.0_5x5', 'gauss_2.5_5x5',
                'gauss_3.0_7x7', 'gauss_4.0_7x7', 'gauss_5.0_9x9', 'tophat_3.0_3x3',
                'tophat_5.0_5x5', 'N']
kron_factors = [1.1, 1.5, 2.0, 3.0, 3.5]
min_radii = [1.0, 2.0, 2.5, 3.0, 3.5]

variations = {'BACK_SIZE':[50, 200, 500], 'BACK_FILTERSIZE':[5, 7, 9], 'BACKPHOTO_THICK':[6, 10, 14, 22, 26],
              'DETECT_THRESH':[1.0, 1.25, 1.75, 2.0], 'DETECT_MINAREA':[4, 8, 10], 'DEBLEND_NTHRESH':[16, 64], 
              'DEBLEND_MINCONT':[0.0001, 0.001, 0.01, 0.1, 1], 'CLEAN_PARAM':['N', 1, 3, 7, 9], 
              'FILTER_NAME':filter_names, 'MASK_TYPE':['CORRECT', 'NONE'], 'KRON_FACTOR':kron_factors,
              'MIN_RADIUS':min_radii, 'CODE':['SEP', 'Photutils'], 'DETECTION':['rms', 'error']}

# Open the catalogue to append to and the info file.
with h5py.File(config.variations_path, 'a') as f, h5py.File(config.info_path, 'r') as info:

    for band in bands:
        f.require_group(f'{band}/variations')

        for param, values in variations.items():
            f[f'{band}/variations'].require_group(param)

            for val in values:
                f[f'{band}/variations/{param}'].require_group(str(val))

                # Use code appropriate keys.
                code = 'SE'
                if val == 'SEP':
                    code = 'SEP'
                elif val == 'Photutils':
                    code = 'Photutils'

                # Store the counts and area of each survey here. 
                combined_surveys = np.zeros([len(centres), 2])

                for survey in surveys:

                    # Location of the survey catalogue and info.
                    info_key = f'{survey}/{band}'
                    survey_path = f'{var_path}/{survey}_photometry_single_{param}_{val}.hdf5'

                    with h5py.File(survey_path, 'r') as phot_cat:

                        # Check if this band is available. If not move on to next.
                        instrument, filter = band.split('/')
                        if f'photometry/{instrument}' not in phot_cat:
                            continue
                        if f'photometry/{instrument}/{filter}' not in phot_cat:
                            continue

                        # Select unmasked sources unlikely to be stars.
                        s = ((phot_cat[f'photometry/{band}/EDGE_MASK'][:] == 0) &
                            (phot_cat[f'photometry/{band}/STAR_MASK'][:] == 0) &
                            (phot_cat[f'photometry/{band}/FWHM_RATIO'][:] > 0.9))

                        # Omit NGDEEP and Origins sources in GDS.
                        if survey == 'gds':
                            s &= (phot_cat[f'photometry/{band}/NGDEEP_MASK'][:] == 0)
                            s &= (phot_cat[f'photometry/{band}/ORIGINS_MASK'][:] == 0)

                        # Apply appropriate flags and extract flux.
                        if code == 'SE':
                            s &= (phot_cat[f'photometry/{band}/FLAGS'][:] < 8)
                            flux = phot_cat[f'photometry/{band}/FLUX_AUTO_APCORR_EXT'][s]
                            err = phot_cat[f'photometry/{band}/FLUXERR_AUTO_APCORR_EXT'][s]
                        elif code == 'SEP':
                            s &= (phot_cat[f'photometry/{band}/flag'][:] < 8)
                            flux = phot_cat[f'photometry/{band}/FLUX_AUTO_APCORR_EXT'][s]
                            err = phot_cat[f'photometry/{band}/FLUXERR_AUTO_APCORR_EXT'][s]
                        elif code == 'Photutils':
                            flux = phot_cat[f'photometry/{band}/kron_flux_APCORR_EXT'][s]
                            err = phot_cat[f'photometry/{band}/kron_fluxerr_APCORR_EXT'][s]

                        # Bin the data by magnitude.
                        mag = -2.5*np.log10(flux/1e9) + 8.90

                        values, _ = np.histogram(mag, bins = bins)
                        values = values.astype('float64')

                        # Get the science area and completeness.
                        area = info[f'{info_key}/area'][()]

                        mag_limit = info[f'{info_key}/completeness_limit'][()]
                        accepted = (centres < mag_limit)

                        # Add to the combined counts array.
                        combined_surveys[:, 0][accepted] += values[accepted]
                        combined_surveys[:, 1][accepted] += area

                    # Calculate area normalised counts and 
                    # add to the catalogue. 
                    JWST_counts = combined_surveys[:, 0]
                    JWST_area = combined_surveys[:, 1]
                    log_norm_counts = np.log10(JWST_counts/JWST_area)

                    if f'{band}/variations/{param}/{val}/n' in f:
                        del f[f'{band}/variations/{param}/{val}/n']
                    f[f'{band}/variations/{param}/{val}/n'] = log_norm_counts
                    f[f'{band}/variations/{param}/{val}/n'].attrs['Units'] = 'deg^-2 (log10)'
                    f[f'{band}/variations/{param}/{val}/n'].attrs['Description'] = 'Incomplete galaxy counts per unit sky area.'


