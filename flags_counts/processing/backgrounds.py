"""
Example script for removing sky background from a set of survey images.
"""

import os
import sys

from crest.imaging import Background

from flags_counts import config
from utils import _process_survey

def run_background(survey, reduction, bands):
    """
    Subtract the sky background from a set of survey images.
    
    Arguments
    ---------
    survey (str)
        The name of the survey to process.
    reduction (str)
        The reduction to use.
    bands (List[str])
        The list of bands to process.
    """

    base_path = f'{config.data_dir}/surveys'

    survey_path, sci_imgs, merged_name, _, scale = _process_survey(
        survey, reduction, bands, base_path)

    if scale == 0.03:
        back_config = f'{config.data_dir}/config_files/30mas_Background_config.yml'
    else:
        back_config = f'{config.data_dir}/config_files/40mas_Background_config.yml'

    # Initialise the background subtraction object.
    bkg_run = Background(back_config)

    # Get paths to science, weight and output image.
    print('Running individual backgrounds...')

    for band in sci_imgs.keys():

        sci = sci_imgs[band]
        wht = sci.replace("_sci.fits", "_wht.fits")
        backsub_name = sci.replace("_sci.fits", "_sci_bkgsub.fits")

        # Will not overwrite existing images.
        if os.path.isfile(backsub_name):
            print(f'{backsub_name} already exists, skipping background subtraction for {band}.')
        else:
            bkg_run.individual_background(sci, wht, suffix='bkgsub', store_mask=True)    

    # Collate all the subtracted products for merged subtraction. 
    sci = [sci_imgs[band] for band in sci_imgs.keys()]
    wht = [img.replace("_sci.fits", "_wht.fits") for img in sci]
    backsub_imgs = [img.replace("_sci.fits", f"_sci_bkgsub.fits") for img in sci]

    print('Running merged backgrounds...')

    bkg_run.merged_background(
        sci, backsub_imgs, WCS_filter=0, suffix='merged', merged_name=merged_name)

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

run_background(field, reduction, flags_bands)

