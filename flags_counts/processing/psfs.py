"""
Example script for measuring empirical PSFs from a set of survey images 
and performing matched filter convolution if required.
"""

import sys

from crest.imaging import PSF

from flags_counts import config
from utils import _process_survey

def run_psf(survey, reduction, bands, target, convolve=False):
    """
    Measure empirical PSFs from a set of survey images and perform 
    matched filter convolution.
    
    Arguments
    ---------
    survey (str)
        The name of the survey to process.
    reduction (str)
        The reduction to use.
    bands (List[str])
        The list of bands to process.
    target (str)
        The band to match to.
    convolve (bool)
        Whether to perform matched filter convolution.
    """

    base_path = f'{config.data_dir}/surveys'

    survey_path, sci_imgs, _, use_webb, scale = _process_survey(survey, reduction, bands, base_path)

    if scale == 0.03:
        psf_config = f'{config.data_dir}/config_files/30mas_PSF_config.yml'
    else:
        psf_config = f'{config.data_dir}/config_files/40mas_PSF_config.yml'

    # Initialise the PSF object and get the image paths.
    psf_run = PSF(psf_config)

    # If using ST PSFs, add them to the object directly.
    if use_webb:

        for band, img in sci_imgs.items():
            psf_run.PSFs[band] = f'{base_path}/stpsfs/stpsf_{band.upper()}_{scale * 1000:.0f}mas.fits'

            bkgsub = img.replace("_sci.fits", f"_sci_merged.fits")
            err = img.replace("_sci.fits", f"_err.fits")
            paths = [bkgsub, err]

            psf_run.files[band] = paths

    # Otherwise measure empirically from the images.
    else:
        bkgsub = [img.replace("_sci.fits", f"_sci_merged.fits") for img in sci_imgs.values()]
        err = [img.replace("_sci.fits", f"_err.fits") for img in sci_imgs.values()]

        psf_run.measure_PSF(bkgsub, err, sci_imgs.keys(), save_PSF=True, save_figs=True, 
                            outdir=f'{survey_path}/psfs')

    if convolve:

        match_bands = [band for band in sci_imgs.keys() if band != target]
        psf_run.generate_kernel(
            target, match_bands, save_kernel=True, save_figs=True, outdir=f'{survey_path}/psfs')

        psf_run.convolve_image(target, match_bands, outdir=f'{survey_path}/images')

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

# Select the field to process based on array index and use the appropriate config file.
field_idx = int(sys.argv[1])-1
field = survey_fields[field_idx]

run_psf(field, reduction, flags_bands, target='f444w', convolve=False)