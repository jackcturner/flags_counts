"""
Measure the number counts and energy galaxies per unit sky area by
combining the photometry from all available surveys.
"""

import h5py
import numpy as np

from flags_counts import config
from flags_counts.utils import get_cv_from_grid, poisson_confidence_interval

bands = config.flags_bands
bins = config.bins
centres = (bins[1:] + bins[:-1])/2  

# Construct a dictionary of all the survey paths.
base_surveys = config.surveys
panoramic = [f'panoramic_{i}' for i in config.panoramic_fields]

surveys = {survey: f'{config.data_dir}/obs/{survey}_photometry_single.hdf5' 
           for survey in base_surveys}
surveys.update({pan: f'{config.data_dir}/obs/{pan}_photometry_single.hdf5' 
                for pan in panoramic})

# Get the CV grid.
grid = np.load(config.cv_grid_path)

# The number of resampling iterations used to estimate Eddington bias.
resample = 3000
rng = np.random.default_rng(config.random_seed)

with h5py.File(config.counts_path, 'w') as out_cat, h5py.File(config.info_path, 'r') as info:

    # For each band.
    for band in bands:
        print(f'Working on {band}...')

        out_cat.require_group(f'{band}/fiducial')

        # Create an arrays for storing bin information and 
        # resampled counts.
        combined_surveys = np.zeros([len(centres), 5])
        resampled = np.zeros((len(centres), resample, 2))

        # Open each survey catalogue.
        for survey in surveys.keys():

            catalogue = surveys[survey]
            path = f'{survey}/{band}'

            with h5py.File(catalogue, 'r') as phot_cat:

                # Check if this band is available. If not move on to next.
                instrument, filter = band.split('/')
                if f'photometry/{instrument}' not in phot_cat:
                    continue
                if f'photometry/{instrument}/{filter}' not in phot_cat:
                    continue

                # Select unmasked sources unlikely to be stars and with 
                # acceptable flags.
                s = ((phot_cat[f'photometry/{band}/FLAGS'][:] < 8) & 
                    (phot_cat[f'photometry/{band}/EDGE_MASK'][:] == 0) &
                    (phot_cat[f'photometry/{band}/STAR_MASK'][:] == 0) &
                    (phot_cat[f'photometry/{band}/FWHM_RATIO'][:] > 0.9))
            
                # Omit NGDEEP and Origins sources in GOODS-S.
                if survey == 'gds':
                    s &= (phot_cat[f'photometry/{band}/NGDEEP_MASK'][:] == 0)
                    s &= (phot_cat[f'photometry/{band}/ORIGINS_MASK'][:] == 0)

                # Get the fluxes in nJy.
                flux = phot_cat[f'photometry/{band}/FLUX_AUTO_APCORR_EXT'][s]
                err = phot_cat[f'photometry/{band}/FLUXERR_AUTO_APCORR_EXT'][s]

                # Bin the data by magnitude.
                mag = -2.5 * np.log10(flux/1e9) + 8.90

                values, _ = np.histogram(mag, bins = bins)
                values = values.astype('float64')

            # Get the science area and completeness.
            area = info[f'{path}/area'][()]

            completeness = info[f'{path}/completeness'][()]
            mag_limit = info[f'{path}/completeness_limit'][()]

            # Correct the counts for incompleteness.
            complete_values = values / np.minimum(completeness, 1)

            # Get the square of the CV in each of the bins.
            cv_ = get_cv_from_grid(grid, area, bins)

            # Add everything within the completeness limit to the 
            # array for combined fitting.
            accepted = (centres < mag_limit)

            combined_surveys[:, 0][accepted] += values[accepted]
            combined_surveys[:, 1][accepted] += area
            combined_surveys[:, 2][accepted] += (cv_[accepted]**2) * (area**2)
            combined_surveys[:, 3][accepted] += 1
            combined_surveys[:, 4][accepted] += complete_values[accepted]

            # Get the counts after resampling within the flux 
            # uncertainties.
            for idx in np.arange(resample):

                res = rng.normal(flux, err)
                res_mag = -2.5 * np.log10(res/1e9) + 8.90

                res_values, _ = np.histogram(res_mag, bins=bins)
                res_values = res_values.astype('float64')

                resampled[accepted, idx, 0] += res_values[accepted]
                resampled[accepted, idx, 1] += (res_values[accepted] / 
                                                np.minimum(completeness[accepted], 1))

        # Calculate area normalised incomplete counts. 
        JWST_counts = combined_surveys[:, 0]
        JWST_area = combined_surveys[:, 1]

        log_norm_counts = np.log10(JWST_counts/JWST_area)

        # Combine the error terms.
        limits = poisson_confidence_interval(JWST_counts)
        up_poisson = limits[:,1] - JWST_counts
        lo_poisson = JWST_counts - limits[:,0]

        cv = np.sqrt(combined_surveys[:, 2] / (JWST_area**2))
        cv_counts = cv * JWST_counts

        eddington = np.nanstd(resampled[:, :, 0], axis=1)

        up_total = np.sqrt((up_poisson**2) + (cv_counts**2) + (eddington**2))
        lo_total = np.sqrt((lo_poisson**2) + (cv_counts**2) + (eddington**2))

        # Convert to log space.
        log_up_total = np.log10((JWST_counts + up_total)/JWST_area) - log_norm_counts
        log_up_total = np.where(np.isnan(log_up_total), 1e9, log_up_total)
        log_lo_total = log_norm_counts - np.log10((JWST_counts - lo_total)/JWST_area)
        log_lo_total = np.where(np.isnan(log_lo_total), 1e9, log_lo_total)

        # Add this data to the catalogues, with descriptions.
        out_cat[f'{band}/fiducial/n'] = log_norm_counts
        out_cat[f'{band}/fiducial/n'].attrs['Units'] = 'deg^-2 (log10)'
        out_cat[f'{band}/fiducial/n'].attrs['Description'] = 'Incomplete galaxy counts per unit sky area.'

        out_cat[f'{band}/fiducial/n_l'] = log_lo_total
        out_cat[f'{band}/fiducial/n_l'].attrs['Units'] = 'deg^-2 (log10)'
        out_cat[f'{band}/fiducial/n_l'].attrs['Description'] = 'Lower 1-sigma uncertainty on incomplete galaxy counts per unit sky area.'

        out_cat[f'{band}/fiducial/n_u'] = log_up_total
        out_cat[f'{band}/fiducial/n_u'].attrs['Units'] = 'deg^-2 (log10)'
        out_cat[f'{band}/fiducial/n_u'].attrs['Description'] = 'Upper 1-sigma uncertainty on incomplete galaxy counts per unit sky area.'

        out_cat[f'{band}/fiducial/area'] = JWST_area
        out_cat[f'{band}/fiducial/area'].attrs['Units'] = 'deg^2'
        out_cat[f'{band}/fiducial/area'].attrs['Description'] = 'The science area contributing to each magnitude bin.'

        out_cat[f'{band}/fiducial/surveys'] = combined_surveys[:, 3]
        out_cat[f'{band}/fiducial/surveys'].attrs['Units'] = 'Dimensionless'
        out_cat[f'{band}/fiducial/surveys'].attrs['Description'] = 'The number of fields contributing to each bin.'

        out_cat[f'{band}/fiducial/poisson_l'] = lo_poisson
        out_cat[f'{band}/fiducial/poisson_l'].attrs['Units'] = 'deg^-2'
        out_cat[f'{band}/fiducial/poisson_l'].attrs['Description'] = 'Poisson contribution to lower uncertainty on linear incomplete counts.'

        out_cat[f'{band}/fiducial/poisson_u'] = up_poisson
        out_cat[f'{band}/fiducial/poisson_u'].attrs['Units'] = 'deg^-2'
        out_cat[f'{band}/fiducial/poisson_u'].attrs['Description'] = 'Poisson contribution to upper uncertainty on linear incomplete counts.'

        out_cat[f'{band}/fiducial/cv'] = cv_counts
        out_cat[f'{band}/fiducial/cv'].attrs['Units'] = 'deg^-2'
        out_cat[f'{band}/fiducial/cv'].attrs['Description'] = 'Cosmic variance contribution to uncertainty on linear incomplete counts.'

        out_cat[f'{band}/fiducial/eddington'] = eddington
        out_cat[f'{band}/fiducial/eddington'].attrs['Units'] = 'deg^-2'
        out_cat[f'{band}/fiducial/eddington'].attrs['Description'] = 'Eddington bias contribution to uncertainty on linear incomplete counts.'

        # Convert the counts to energy densities.
        centres_en = 3631 * np.power(10, -0.4*centres) / 1e26
        JWST_energies = JWST_counts * centres_en
        log_norm_energies = np.log10(JWST_energies/JWST_area)

        # Scale and combine uncertainties.
        cv_counts *= centres_en
        up_poisson *= centres_en
        lo_poisson *= centres_en
        eddington = np.nanstd(resampled[:, :, 0] * centres_en[:, np.newaxis], axis=1)

        up_total = np.sqrt((up_poisson**2) + (cv_counts**2) + (eddington**2))
        lo_total = np.sqrt((lo_poisson**2) + (cv_counts**2) + (eddington**2))

        # Convert to log space.
        log_up_total = np.log10((JWST_energies + up_total)/JWST_area) - log_norm_energies
        log_up_total = np.where(np.isnan(log_up_total), 1e9, log_up_total)
        log_lo_total = log_norm_energies - np.log10((JWST_energies - lo_total)/JWST_area)
        log_lo_total = np.where(np.isnan(log_lo_total), 1e9, log_lo_total)

        out_cat[f'{band}/fiducial/e'] = log_norm_energies
        out_cat[f'{band}/fiducial/e'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
        out_cat[f'{band}/fiducial/e'].attrs['Description'] = 'Incomplete energies per unit sky area.'

        out_cat[f'{band}/fiducial/e_l'] = log_lo_total
        out_cat[f'{band}/fiducial/e_l'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
        out_cat[f'{band}/fiducial/e_l'].attrs['Description'] = 'Lower 1-sigma uncertainty on incomplete energies per unit sky area.'

        out_cat[f'{band}/fiducial/e_u'] = log_up_total
        out_cat[f'{band}/fiducial/e_u'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
        out_cat[f'{band}/fiducial/e_u'].attrs['Description'] = 'Upper 1-sigma uncertainty on incomplete energies per unit sky area.'

        # Repeat the process for the completeness corrected counts.
        complete_counts = combined_surveys[:, 4]
        log_complete_counts = np.log10(complete_counts/JWST_area)

        # Combine uncertainty terms.
        limits = poisson_confidence_interval(complete_counts)
        up_poisson = limits[:,1] - complete_counts
        lo_poisson = complete_counts - limits[:,0]

        cv = np.sqrt(combined_surveys[:, 2] / (JWST_area**2))
        cv_counts = cv * complete_counts

        eddington = np.nanstd(resampled[:, :, 1], axis=1)

        up_total = np.sqrt((up_poisson**2) + (cv_counts**2) + (eddington**2))
        lo_total = np.sqrt((lo_poisson**2) + (cv_counts**2) + (eddington**2))

        log_up_total = np.log10((complete_counts + up_total)/JWST_area) - log_complete_counts
        log_up_total = np.where(np.isnan(log_up_total), 1e9, log_up_total)
        log_lo_total = log_complete_counts - np.log10((complete_counts - lo_total)/JWST_area)
        log_lo_total = np.where(np.isnan(log_lo_total), 1e9, log_lo_total)

        # Add complete data to the catalogue.
        out_cat[f'{band}/fiducial/N'] = log_complete_counts
        out_cat[f'{band}/fiducial/N'].attrs['Units'] = 'deg^-2 (log10)'
        out_cat[f'{band}/fiducial/N'].attrs['Description'] = 'Complete galaxy counts per unit sky area.'

        out_cat[f'{band}/fiducial/N_l'] = log_lo_total
        out_cat[f'{band}/fiducial/N_l'].attrs['Units'] = 'deg^-2 (log10)'
        out_cat[f'{band}/fiducial/N_l'].attrs['Description'] = 'Lower 1-sigma uncertainty on complete galaxy counts per unit sky area.'

        out_cat[f'{band}/fiducial/N_u'] = log_up_total
        out_cat[f'{band}/fiducial/N_u'].attrs['Units'] = 'deg^-2 (log10)'
        out_cat[f'{band}/fiducial/N_u'].attrs['Description'] = 'Upper 1-sigma uncertainty on complete galaxy counts per unit sky area.'

        out_cat[f'{band}/fiducial/Poisson_l'] = lo_poisson
        out_cat[f'{band}/fiducial/Poisson_l'].attrs['Units'] = 'deg^-2'
        out_cat[f'{band}/fiducial/Poisson_l'].attrs['Description'] = 'Poisson contribution to lower uncertainty on linear complete counts.'

        out_cat[f'{band}/fiducial/Poisson_u'] = up_poisson
        out_cat[f'{band}/fiducial/Poisson_u'].attrs['Units'] = 'deg^-2'
        out_cat[f'{band}/fiducial/Poisson_u'].attrs['Description'] = 'Poisson contribution to upper uncertainty on linear complete counts.'

        out_cat[f'{band}/fiducial/CV'] = cv_counts
        out_cat[f'{band}/fiducial/CV'].attrs['Units'] = 'deg^-2'
        out_cat[f'{band}/fiducial/CV'].attrs['Description'] = 'Cosmic variance contribution to uncertainty on linear complete counts.'

        out_cat[f'{band}/fiducial/Eddington'] = eddington
        out_cat[f'{band}/fiducial/Eddington'].attrs['Units'] = 'deg^-2'
        out_cat[f'{band}/fiducial/Eddington'].attrs['Description'] = 'Eddington bias contribution to uncertainty on linear complete counts.'

        # Convert to energy densities and combine uncertainties.
        complete_energies = complete_counts * centres_en
        log_complete_energies = np.log10(complete_energies/JWST_area)

        cv_counts *= centres_en
        up_poisson *= centres_en
        lo_poisson *= centres_en
        eddington = np.nanstd(resampled[:, :, 1] * centres_en[:, np.newaxis], axis=1)

        up_total = np.sqrt((up_poisson**2) + (cv_counts**2) + (eddington**2))
        lo_total = np.sqrt((lo_poisson**2) + (cv_counts**2) + (eddington**2))

        log_up_total = np.log10((complete_energies + up_total)/JWST_area) - log_complete_energies
        log_up_total = np.where(np.isnan(log_up_total), 1e9, log_up_total)
        log_lo_total = log_complete_energies - np.log10((complete_energies - lo_total)/JWST_area)
        log_lo_total = np.where(np.isnan(log_lo_total), 1e9, log_lo_total)

        out_cat[f'{band}/fiducial/E'] = log_complete_energies
        out_cat[f'{band}/fiducial/E'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
        out_cat[f'{band}/fiducial/E'].attrs['Description'] = 'Complete galaxy energies per unit sky area.'

        out_cat[f'{band}/fiducial/E_l'] = log_lo_total
        out_cat[f'{band}/fiducial/E_l'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
        out_cat[f'{band}/fiducial/E_l'].attrs['Description'] = 'Lower 1-sigma uncertainty on complete galaxy energies per unit sky area.'

        out_cat[f'{band}/fiducial/E_u'] = log_up_total
        out_cat[f'{band}/fiducial/E_u'].attrs['Units'] = 'W Hz^-1 m^-2 deg^-2 (log10)'
        out_cat[f'{band}/fiducial/E_u'].attrs['Description'] = 'Upper 1-sigma uncertainty on complete galaxy energies per unit sky area.'

        # Store the magnitude bin centres just in case.
        out_cat[f'{band}/fiducial/bin_centres'] = centres 
        out_cat[f'{band}/fiducial/bin_centres'].attrs['Units'] = 'ABmag'
        out_cat[f'{band}/fiducial/bin_centres'].attrs['Description'] = 'Magnitude bin centres.'

        out_cat[f'{band}/fiducial/bin_energies'] = centres_en 
        out_cat[f'{band}/fiducial/bin_energies'].attrs['Units'] = 'W Hz^-1 m^-2'
        out_cat[f'{band}/fiducial/bin_energies'].attrs['Description'] = 'Bin centres in energy density units.'            