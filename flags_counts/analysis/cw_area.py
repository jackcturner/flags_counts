"""
Compute the exact unmasked area of COSMOS-Web by loading tiles in a
rolling window and counting pixels.
"""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from flags_counts import config

def calculate_total_area(image_paths, mask_paths, pixel_area, roll_window=4):
    """
    Use a rolling window to compute the total pixel-wise area covered by 
    a set of masked images, while avoiding double counting.
    
    Arguments
    ---------
    image_paths (List[str])
        List of paths to the science images. Must be ordered such that 
        all adjacent tiles fall within the rolling window.
    mask_paths (List[str])
        List of paths to the corresponding mask images.
    pixel_area (float)
        The area of a single pixel in square arcseconds.
    roll_window (int)
        The number of images to keep in memory at once for the rolling
        window. This helps manage memory usage for large datasets.

    Returns
    -------
    total_area (float)
        The total area covered by the images in square arcseconds.
    """

    if roll_window < 1:
        raise ValueError("roll_window must be at least 1.")

    rolling_coords = {}
    total_area = 0

    # Load the image and mask for each tile.
    for idx, (image_path, mask_path) in enumerate(zip(image_paths, mask_paths)):
        print(f"Processing tile {idx + 1}/{len(image_paths)}: {image_path}")

        image_data, hdr = fits.getdata(image_path, header=True)
        wcs = WCS(hdr)

        mask_data = fits.getdata(mask_path)

        # Find the unmasked pixels and convert to RA/DEC coordinates.
        full_mask = (mask_data == 0) & (image_data != 0)
        unmasked_yx = np.column_stack(np.where(full_mask == True))
        if unmasked_yx.size == 0:
            continue

        skycoord = wcs.pixel_to_world(unmasked_yx[:, 1], unmasked_yx[:, 0])
        ra = np.round(skycoord.ra.value, decimals=10)
        dec = np.round(skycoord.dec.value, decimals=10)

        # Add unique RA/DEC coordinates for this tile to the 
        # rolling dictionary.
        current_coords = set(zip(ra, dec))
        rolling_coords[idx] = current_coords

        # Remove the oldest tile if rolling window exceeded.
        if len(rolling_coords) > roll_window:
            oldest_tile_idx = next(iter(rolling_coords))
            old_coords = rolling_coords.pop(oldest_tile_idx)
            
            # Calculate the unique area contribution of the oldest tile
            unique_contribution = old_coords - set().union(*rolling_coords.values())
            total_area += len(unique_contribution) * pixel_area

            print(f"Removed tile {oldest_tile_idx + 1}: {len(unique_contribution)} unique pixels contributed.")

    # Finalise by adding contributions from remaining tiles in memory.
    remaining_coords = set().union(*rolling_coords.values())
    total_area += len(remaining_coords) * pixel_area
    print(f"Finalising remaining tiles: {len(remaining_coords)} unique pixels contributed.")

    return total_area

# The COSMOS-Web bands and tiles.
bands = ['f115w', 'f150w', 'f277w', 'f444w']
tiles = ['B5', 'B4', 'B10', 'B9', 'A5', 'A4', 'A10', 'A9', 'A8', 'A7', 'A6', 'A1', 'B6', 'B1']

base_path = f'{config.data_dir}/obs/surveys/cosmos_web/internal/'

for band in bands:
    sci_paths = [f'{base_path}/{tile}/images/mosaic_nircam_{band}_COSMOS-Web_30mas_{tile}_v1.0_sci.fits' for tile in tiles]
    mask_paths = [f'{base_path}/{tile}/cosmos_web_{tile}_internal_combined_mask.fits' for tile in tiles]

    # Calculate the total pixel-wise area covered in each band.
    area = calculate_total_area(sci_paths, mask_paths, 0.0009)

    print('Final area [arcsec^2]:')
    print(area)