"""
Example script for constructing star and edge masks for a set of 
survey images.
"""

import sys
import numpy as np
from astropy.io import fits

from crest.imaging import create_edge_mask, regions_to_mask

from flags_counts import config
from utils import _process_survey

def make_masks(survey, reduction, bands):
    """
    Generate edge and star masks for a set of survey images.
    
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

    survey_path, sci_imgs, _, _, _ = _process_survey(
        survey, reduction, bands, base_path)
        
    # Generate the edge mask.
    sci_paths = [sci_imgs[band] for band in sci_imgs.keys()]
    mask_hdu = create_edge_mask(sci_paths, off_image=0, n_pixels=50)

    mask_hdu.writeto(f'{survey_path}/{survey}_{reduction}_edge_mask.fits', overwrite=True)

    # Convert region file to star mask.
    star_path = f'{survey_path}/{survey}_{reduction}_star_mask.reg'
    star_hdu = regions_to_mask(sci_paths[0], star_path)

    star_hdu.writeto(star_path.replace('.reg', '.fits'), overwrite=True)

    merged_mask = (star_hdu.data == 1) | (mask_hdu.data == 1)

    merged_hdu = fits.PrimaryHDU(merged_mask.astype(np.uint8), header=star_hdu[0].header)
    merged_hdu.writeto(f'{survey_path}/{survey}_{reduction}_combined_mask.fits', overwrite=True)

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

make_masks(field, reduction, flags_bands)