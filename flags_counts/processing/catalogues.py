"""
Example script constructing galaxy catalogues from a set of 
survey images.
"""

import os
import sys
import h5py
from glob import glob
import numpy as np

from crest.cataloguing import (SourceExtractor, merge_catalogues, flag_mask, correct_extinction, 
                               aperture_correct, get_PSF_FWHM)

from flags_counts import config
from utils import _process_survey

def make_catalogues(survey, reduction, bands, sex_path='sex'):
    """
    Make individual filter galaxy catalogues for a set of survey images.
    
    Arguments
    ---------
    survey (str)
        The name of the survey to process.
    reduction (str)
        The reduction to use.
    bands (List[str])
        The list of bands to process.
    sex_path (str)
        The path to the SExtractor executable.
    """

    # Filter codes associated with each instrument.
    nircam_bands = ['f070w','f090w','f115w','f150w','f182m','f200w', 'f210m','f277w','f335m',
                    'f356w','f410m', 'f430m', 'f444w', 'f460m', 'f480m']
    acs_bands = ['f435w','f475w','f555w','f775w','f606w','f814w']
    wfc3_bands = ['f105w','f110w','f125w','f140w','f160w']

    base_path = f'{config.data_dir}/surveys'

    survey_path, sci_imgs, _, use_webb, scale = _process_survey(
        survey, reduction, bands, base_path)

    if scale == 0.03:
        sex_config = f'{config.data_dir}/config_files/30mas_sextractor_config.yml'
    else:
        sex_config = f'{config.data_dir}/config_files/40mas_sextractor_config.yml'

    # Initialise the SExtractor object.
    se_run = SourceExtractor(sex_config, sex_path)

    # The desired outputs.
    measure = ['NUMBER', 'FLUX_AUTO', 'FLUXERR_AUTO', 'MAG_AUTO', 'MAGERR_AUTO', 
               'KRON_RADIUS', 'A_IMAGE', 'B_IMAGE', 'THETA_IMAGE', 'ISOAREA_IMAGE',
               'X_IMAGE', 'Y_IMAGE', 'ALPHA_SKY', 'DELTA_SKY', 'FLAGS', 'FWHM_IMAGE']

    cat_names = []
    used_bands = []
    psf_paths = []

    for band in sci_imgs.keys():

        # Perform extraction on each set of science and weight images.
        sci = sci_imgs[band]
        bkgsub = sci.replace("_sci.fits", f"_sci_merged.fits")
        wht = sci.replace("_sci.fits", "_wht.fits")

        cat_name = os.path.basename(bkgsub).replace("_merged.fits", "_merged_single.hdf5")

        cat_name = se_run.extract(bkgsub, wht, output=measure, cat_name=cat_name,
                                  outdir=f'{survey_path}/catalogues')
        cat_names.append(cat_name)

        # Get the labels for the hdf5 groups.
        if band in nircam_bands:
            used_bands.append(f'JWST/NIRCam.{band.upper()}')
        elif band in acs_bands:
            used_bands.append(f'HST/ACS_WFC.{band.upper()}')
        else:
            used_bands.append(f'HST/WFC3_IR.{band.upper()}')

        # Get the appropriate PSF.
        if use_webb:
            psf_name = f'{base_path}/stpsfs/stpsf_{band.upper()}_{scale * 1000:.0f}mas.fits'
        else:
            psf_name = glob(f'{survey_path}/psfs/*{band}*_EPSF.fits')[0]   
        psf_paths.append(psf_name)

        # Add the ratio between source and PSF FWHM to the catalogue.
        with h5py.File(cat_name, 'r+') as f:
            fwhms = f['photometry/FWHM_IMAGE'][:]

            psf_fwhm = get_PSF_FWHM(psf_name)
            psf_fwhm = np.mean(psf_fwhm)

            FWHM_ratio = fwhms / psf_fwhm

            f['photometry'].create_dataset('FWHM_RATIO', data=FWHM_ratio)

    # Merge the catalogues and delete individual ones.
    cat_name = f'{survey_path}/catalogues/{survey}_photometry_single_weight.hdf5'
    merge_catalogues(cat_names, used_bands, cat_name)

    for name in cat_names:
        os.remove(name)

    # Flag sources with centres within the mask.
    edge_mask = f'{survey_path}/{survey}_{reduction}_edge_mask.fits'
    star_mask = f'{survey_path}/{survey}_{reduction}_star_mask.fits'

    flag_mask(cat_name, star_mask, used_bands, label='STAR_MASK')
    flag_mask(cat_name, edge_mask, used_bands, label='EDGE_MASK')

    # Also flag the NGDEEP and Origins portions of GDS.
    if survey == 'gds':
        flag_mask(cat_name, f'{survey_path}/{survey}_{reduction}_ngdeep_mask.fits', 
                  used_bands, label='NGDEEP_MASK')
        flag_mask(cat_name, f'{survey_path}/{survey}_{reduction}_origins_mask.fits', 
                  used_bands, label='ORIGINS_MASK')

    # Apply aperture corrections to the fluxes.
    aperture_correct(cat_name, used_bands, psf_paths, replace=False, suffix='_APCORR', flux_key='FLUX_AUTO', 
                     err_key='FLUXERR_AUTO', a_key='A_IMAGE', b_key='B_IMAGE', kron_key='KRON_RADIUS')

    # Apply extinction corrections.
    correct_extinction(cat_name, ['FLUX_AUTO_APCORR', 'FLUXERR_AUTO_APCORR'], 1e-9, replace=False, 
                       suffix='_EXT', ra_key='ALPHA_SKY', dec_key='DELTA_SKY')

    return

# The filter codes used for FLAGS-I.
flags_bands = [band.split('.')[-1].lower() for band in config.flags_bands]

# Collate a list of all the fields.
base = ['ceers', 'ngdeep', 'gds', 'gdn', 'origins', 'cosmos', 'uds', 'sapphires']

cosmos_fields = ['A1', 'A10', 'A4', 'A5', 'A6', 'A7', 'A8', 'A9', 'B1', 'B10', 'B4', 'B5', 'B6', 'B9']
cosmos = [f'cosmos_web_{i}' for i in cosmos_fields]

panoramic = ['j010408m5508', 'j013900m1019', 'j090000p0207', 'j094232p0923', 'j123140m1618',
             'j131432p2432', 'j144904m1017', 'j153500p2325', 'j224616m0531', 'j010500p0217',
             'j014428p1715', 'j093144p0819', 'j100736p2109', 'j125652p5652', 'j134348p5549',
             'j145652p2444', 'j170720p5853', 'j234512m4235', 'j000352m1120', 'j013444m1532',
             'j031404m1759', 'j093452p6116', 'j121932p0330', 'j130016p1215', 'j142536p5630',
             'j150604p5409', 'j224604m0518']
panoramic = [f'panoramic_{i}' for i in panoramic]

survey_fields = base + cosmos + panoramic

# Use this reduction.
reduction = 'internal'

field_idx = int(sys.argv[1])-1
field = survey_fields[field_idx]

sex_path = '/sextractor/src/sex'  

make_catalogues(field, reduction, flags_bands, sex_path=sex_path)