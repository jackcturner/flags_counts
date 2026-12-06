"""
Example script for measuring the science area, depth and magnitude 
dependent completeness for a set of survey images.
"""

import os
import sys
from glob import glob

import numpy as np
from astropy.io import fits
from astropy.table import Table

from crest.cataloguing import SourceExtractor
from crest.imaging import measure_completeness

from flags_counts import config
from utils import _process_survey

def get_info(survey, reduction, bands, app_radius, bins,
             offset, min_sources, density, flux_limits, min_sn, n_workers, sex_path='sex'):
    """
    Get the science area, depth and magnitude dependent completeness 
    for a set of survey images.
    
    Arguments
    ---------
    survey (str)
        The name of the survey to process.
    reduction (str)
        The reduction to use.
    bands (List[str])
        The list of bands to process.
    app_radius (float)
        The radius in arcseconds of the apertures used to estimate depth.
    bins (array-like)
        The magnitude bins to use for completeness measurement.
    offset (float)
        The allowed offset in arcseconds for source recovery.
    min_sources (int)
        The minimum number of sources from which to estimate completeness.
    density (float)
        Insert one source per this many unmasked pixels.
    flux_limits (List[float])
        The multiplicative flux limits for source recovery.
    min_sn (float)
        The minimum S/N of recovered sources.
    n_workers (int)
        The number of workers to use for parallel processing
    sex_path (str)
        The path to the SExtractor executable.
    """

    base_path = f'{config.data_dir}/surveys'

    survey_path, sci_imgs, merged_name, use_webb, scale = _process_survey(
        survey, reduction, bands, base_path)

    # Get appropriate config and apply flux conversion.
    if scale == 0.03:
        sex_config = f'{config.data_dir}/config_files/30mas_sextractor_config.yml'
        flux_bins = (1e9 * np.power(10, (bins - 8.90)/-2.5))/21.15
    else:
        sex_config = f'{config.data_dir}/config_files/40mas_sextractor_config.yml'
        flux_bins = (1e9 * np.power(10, (bins - 8.90)/-2.5))/10

    # Convert to pixel units.
    offset /= scale
    app_radius /= scale

    centres = (bins[1:] + bins[:-1])/2

    # Columns for filter, area and depth measures.
    names = ['filter', 'area', 'depth']
    dtype = [str, float, float] 

    # Column for each completeness measurement.
    for mag in centres:
        names.append(f'cl_{mag}')
        names.append(f'c_{mag}')
        names.append(f'cu_{mag}')
    dtype += [float]*len(centres)*3

    # Construct or append to existing table.
    if os.path.exists(f'{survey_path}/{survey}_{reduction}_flags_info.fits'):
        survey_info = Table.read(f'{survey_path}/{survey}_{reduction}_flags_info.fits')
    else:
        survey_info = Table(names=names, dtype=dtype)  

    # The full edge and star mask.
    star_mask = f'{survey_path}/{survey}_{reduction}_star_mask.fits'
    edge_mask = f'{survey_path}/{survey}_{reduction}_edge_mask.fits'

    # Instantiate SExtractor for depth measurement.
    se_run = SourceExtractor(sex_config, sex_path) 

    # Get the info for each band.
    for band in sci_imgs.keys():
        print(f'For {band}:', flush=True)

        info = [f'{survey}_{band}']

        if f'{survey}_{band}' in survey_info['filter']:
            print('Already have info for this filter, skipping...', flush=True)
            continue

        # Get the paths to the science, weight and error images.
        sci = sci_imgs[band]
        bkgsub = sci.replace("_sci.fits", "_sci_merged.fits")
        err = sci.replace("_sci.fits", "_rms.fits")
        wht = sci.replace("_sci.fits", "_wht.fits")

        print('Calculating the unmasked area...')

        # Calculate pixel area in degrees.
        hdr = fits.getheader(sci)
        try:
            pixel_area = hdr['PIXAR_A2']/(3600**2)
        except:
            pixel_area = (scale/3600)**2

        # Compute the total unmasked area.
        with fits.open(err) as err_img:

            # For depth approximation (masking sources)
            with fits.open(merged_name) as source_mask:
                unmasked = (np.isfinite(err_img[0].data)) & (source_mask[0].data == 0)
                unmasked_area = np.sum(unmasked)*pixel_area

            # and for science.
            with fits.open(star_mask) as star_mask_:
                with fits.open(edge_mask) as edge_mask_:

                    science_area = ((np.isfinite(err_img[0].data)) & (star_mask_[0].data == 0) 
                                    & (edge_mask_[0].data == 0))

                    # Do not include NGDEEP or Origins portions of GDS.
                    if survey == 'gds':
                        with fits.open(f'{base_path}/gds/{reduction}/gds_{reduction}_ngdeep_mask.fits') as ngdeep_mask_:
                            with fits.open(f'{base_path}/gds/{reduction}/gds_{reduction}_origins_mask.fits') as origins_mask_:
                                science_area = science_area & (origins_mask_[0].data == 0) & (ngdeep_mask_[0].data == 0) 

                    # Add this science area to the info list.
                    info.append(np.sum(science_area)*pixel_area)

        # Place apertures with density based on other area.
        max_apers = int(100 * unmasked_area * 3600)

        # Get the appropriate PSF.
        if use_webb:
            psf_name = f'{base_path}/stpsfs/stpsf_{band.upper()}_{scale * 1000:.0f}mas.fits'
        else:
            psf_name = glob(f'{survey_path}/psfs/*{band}*_EPSF.fits')[0]    

        print('Measuring the 5-sigma depth...')

        depth = se_run.measure_depth(
            bkgsub, psf_name, merged_name, wht, radius=app_radius, max_apers=max_apers, 
            max_iters=50000, outdir=f'{survey_path}/intermidiates')   
        info.append(depth)

        print('Measuring the completeness as a function of magnitude...')
        comp, err = measure_completeness(
            bkgsub, wht, psf_name, flux_bins, sex_config, sex_path, merged_name, border=50, 
            min_sources=min_sources, density=density, offset=offset, flux_limits=flux_limits, 
            min_sn=min_sn, n_workers=n_workers, outdir=f'{survey_path}/intermidiates')

        # Add this info to the survey info table and iteratively save.
        i = 0
        while i < len(comp):
            info.append(err[i][0][0])
            info.append(comp[i])
            info.append(err[i][0][1])
            i += 1

        survey_info.add_row(info)

        survey_info.write(f'{survey_path}/{survey}_{reduction}_flags_info.fits', overwrite=True)
        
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

bins = config.bins

# Set some parameters.

app_radius = 0.15  # aperture radius in arcseconds for depth measurement.

min_sources=1500  # minimum number of sources from which to estimate completeness.
density=1000000  # place one source per this many unmasked pixels.
offset = 0.12  # allowed offset in arcseconds for source recovery.
flux_limits=[0.5, 1.5]  # multiplicative flux limits for source recovery.
min_sn=3  # minimum S/N of recovered sources.
n_workers=5  # number of workers to use for parallel processing.

sex_path = '/sextractor/src/sex'  

get_info(field, reduction, flags_bands, app_radius, bins, offset, 
         min_sources, density, flux_limits, min_sn, n_workers, 
         sex_path=sex_path)