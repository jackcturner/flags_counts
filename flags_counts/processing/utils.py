from glob import glob

def _process_survey(survey, reduction, bands, base_path):
    """
    Get key information associated with a set of survey images.
    
    Arguments
    ---------
    survey (str)
        The name of the survey to process.
    reduction (str)
        The reduction to use.
    bands (List[str])
        The list of bands to process.
    base_path (str)
        The base path of the data directory.

    Returns
    -------
    survey_path (str)
        Path to this survey's data directory.
    sci_imgs (dict)
        Dictionary of science image paths for each band.
    merged_name (str)
        The name of the existing or to be generated merged source mask.
    use_webb (bool)
        Whether to use ST PSFs.
    scale (str)
        The pixel scale of the survey images in arcseconds.
    """

    # Get the appropriate file paths, pixel scale and PSFs based on 
    # the survey name.
    use_webb = False
    scale = 0.03

    if 'panoramic' in survey:
        survey_path = f'{base_path}/panoramic/{reduction}/{survey.split("_")[1]}'
        use_webb = True
        scale = 0.04
    elif 'cosmos_web' in survey:
        survey_path = f'{base_path}/cosmos_web/{reduction}/{survey.split("_")[2]}'
    else:
        survey_path = f'{base_path}/{survey}/{reduction}'
    if 'origins' in survey:
        use_webb = True
    if 'sapphires' in survey:
        use_webb = True

    # Check that the given bands are supported.
    jwst_bands = ['f070w','f090w','f115w','f150w','f182m','f200w', 'f210m','f277w','f335m',
                  'f356w','f410m', 'f430m', 'f444w', 'f460m', 'f480m']
    hst_bands = ['f435w','f475w','f555w','f775w','f606w','f814w','f105w','f110w',
                 'f125w','f140w','f160w']
    for band in bands:
        if band not in jwst_bands+hst_bands:
            raise RuntimeError(f'{band} is not a known HST or JWST band.')

    # Get a dictionary of science image paths for each band.
    sci_imgs = {}
    for band in bands:
        sci_name = glob(f'{survey_path}/images/*{band}*_sci.fits')
        if len(sci_name) == 1:
            sci_imgs[band] = sci_name[0].replace("//", "/")
        elif len(sci_name) == 0:
            print(f'{band} is not available')
        else:
            raise RuntimeError(f'Found multiple science images for {band}')

    # The name of the merged source mask.
    merged_name = f'{survey_path}/images/{merged_name}'
    if survey == 'gds':
        merged_name = '/mnt/lustre/users/astro/jt458/gds/internal/gds_internal_source_ngdeep_origins_mask.fits'

    return survey_path, sci_imgs, merged_name, use_webb, scale