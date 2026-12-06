"""
Merge catalogues created from individual COSMOS-Web tiles into a single 
master catalogue, removing duplicates based on distance from the 
image centre.
"""

import os
import h5py
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

from flags_counts import config

def _centre_separation_arcsec(ra_deg, dec_deg):
    """
    Compute the distance of each source in an image from the centre.
    
    Arguments
    ---------
    ra_deg (array-like)
        The right ascension of the sources in degrees.
    dec_deg (array-like)
        The declination of the sources in degrees.
        
    Returns
    -------
    separations (array-like)
        The angular separation of each source from the centre of the 
        image in arcseconds.
    """

    centre = SkyCoord(ra=np.mean(ra_deg) * u.deg, dec=np.mean(dec_deg) * u.deg)
    coords = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg)
    separations = coords.separation(centre).arcsec
    
    return separations

def _selection_by_centre(ra1, dec1, ra2, dec2, tolerance_arcsec):
    """
    Remove duplicates from a catalogue by matching within a given 
    tolerance and keeping the source closest to the centre.

    Arguments
    ---------
    ra1, dec1 (array-like)
        The RA and DEC of the sources in the first catalogue in degrees.
    ra2, dec2 (array-like)
        The RA and DEC of the sources in the second catalogue in degrees.
    tolerance_arcsec (float)
        The angular tolerance for finding duplicates in arcseconds.

    Returns
    -------
    s1, s2 (ndarray)
        Boolean masks selecting rows to keep from each catalogue.
    """

    # Find matches.
    c1 = SkyCoord(ra=ra1 * u.deg, dec=dec1 * u.deg)
    c2 = SkyCoord(ra=ra2 * u.deg, dec=dec2 * u.deg)

    idx12, d12, _ = c1.match_to_catalog_sky(c2)
    idx21, _, _ = c2.match_to_catalog_sky(c1)
    max_sep = tolerance_arcsec * u.arcsec

    s1 = np.ones(len(c1), dtype=bool)
    s2 = np.ones(len(c2), dtype=bool)

    # Find how far each member of a pair is from the centre.
    sep1 = _centre_separation_arcsec(ra1, dec1)
    sep2 = _centre_separation_arcsec(ra2, dec2)

    # Only consider pairs that are within the tolerance.
    for i, j in enumerate(idx12):
        if d12[i] >= max_sep:
            continue

        # Use mutual nearest-neighbor to avoid ambiguous matches.
        if idx21[j] != i:
            continue

        # Keep source closest to the image centre.
        if sep1[i] <= sep2[j]:
            s2[j] = False
        else:
            s1[i] = False

    return s1, s2

def _copy_dataset_with_attrs(output_group, key, data, source_dataset):
    """
    Copy a hdf5 dataset to a new group, preserving its attributes.
    
    Arguments
    ---------
    output_group (h5py.Group)
        The group to which the dataset will be copied.
    key (str)
        The name of the dataset to create in the output group.
    data (array-like)
        The data to write to the new dataset.
    source_dataset (h5py.Dataset)
        The original dataset from which to copy attributes.
    """

    # Create the new dataset.
    dataset = output_group.create_dataset(key, data=data, compression="gzip")

    # Add the attributes.
    for attr_key, attr_value in source_dataset.attrs.items():
        dataset.attrs[attr_key] = attr_value

def merge_by_centre(file1, file2, output_file, base_group="photometry/JWST", ra_key="ALPHA_SKY",
                    dec_key="DELTA_SKY", tolerance_arcsec=0.2):
    """
    Merge two HDF5 catalogues, removing duplicates based on distance of 
    matched pairs to image centres.

    Arguments
    ---------
    file1, file2 (str)
        Paths to the input HDF5 files to merge.
    output_file (str)
        Path to the output HDF5 file.
    base_group (str)
        The base group in the HDF5 files where the data is stored.
    ra_key, dec_key (str)
        The keys for the RA and DEC datasets in the HDF5 files.
    tolerance_arcsec (float)
        The angular tolerance for finding duplicates in arcseconds.
    """

    # Open the catalogues and the output file.
    with h5py.File(file1, "r") as f1, h5py.File(file2, "r") as f2, h5py.File(output_file, "w") as out:
        if base_group not in f1 or base_group not in f2:
            raise KeyError(f"Base group '{base_group}' must exist in both files.")

        # Extract the target groups and ensure the structures 
        # are identical.
        group1 = f1[base_group]
        group2 = f2[base_group]

        subgroup_names_1 = set(group1.keys())
        subgroup_names_2 = set(group2.keys())
        if subgroup_names_1 != subgroup_names_2:
            raise ValueError("Subgroup names differ between input catalogues.")

        # Create a version of the base group in the new file, 
        # copying attributes from the first.
        out_base_group = out.create_group(base_group)
        for attr_key, attr_value in group1.attrs.items():
            out_base_group.attrs[attr_key] = attr_value

        # Check all of the keys are common and that RA and DEC exist.
        for subgroup_name in sorted(subgroup_names_1):
            path = f"{base_group}/{subgroup_name}"
            sub1 = f1[path]
            sub2 = f2[path]

            keys1 = list(sub1.keys())
            keys2 = list(sub2.keys())
            if keys1 != keys2:
                raise ValueError(f"Dataset keys differ in subgroup '{path}'.")
            if ra_key not in keys1 or dec_key not in keys1:
                raise KeyError(f"{path} must contain {ra_key} and {dec_key}.")

            ra1 = sub1[ra_key][:]
            dec1 = sub1[dec_key][:]
            ra2 = sub2[ra_key][:]
            dec2 = sub2[dec_key][:]

            # Apply the duplicate removal based on distance from 
            # image centres.
            s1, s2 = _selection_by_centre(ra1, dec1, ra2, dec2, tolerance_arcsec)

            # Copy subgroup and dataset structure to the output file, 
            # merging the datasets.
            out_subgroup = out_base_group.create_group(subgroup_name)
            for attr_key, attr_value in sub1.attrs.items():
                out_subgroup.attrs[attr_key] = attr_value

            for key in keys1:
                data1 = sub1[key][:]
                data2 = sub2[key][:]
                merged = np.concatenate([data1[s1], data2[s2]])
                _copy_dataset_with_attrs(out_subgroup, key, merged, sub1[key])


def merge_catalogues(catalogue_paths, output_file, base_group="photometry/JWST", ra_key="ALPHA_SKY", 
                     dec_key="DELTA_SKY", tolerance_arcsec=0.2, temp_prefix="cw_master_cat_", 
                     cleanup=True):
    """
    Wrapper around merge_by_centre to iteratively merge multiple 
    catalogues into one master output.

    Arguments
    ---------
    catalogue_paths (List[str])
        A list of paths to the input HDF5 files to merge.
    output_file (str)
        Path to the output HDF5 file.
    base_group (str)
        The base group in the HDF5 files where the data is stored.
    ra_key, dec_key (str)
        The keys for the RA and DEC datasets in the HDF5 files.
    tolerance_arcsec (float)
        The angular tolerance for finding duplicates in arcseconds.
    temp_prefix (str)
        Prefix for temporary files created during the merging process.
    cleanup (bool)
        Whether to delete temporary files after merging.
    
    Returns
    -------
    output_file (str)
        The path to the final merged HDF5 file.
    """

    # Process the inputs.
    if len(catalogue_paths) < 2:
        raise ValueError("At least two input catalogue paths are required.")
    paths = [str(path) for path in catalogue_paths]

    current_master = paths[0]
    temp_files = []

    for i, next_path in enumerate(paths[1:], start=1):
        is_last = i == len(paths) - 1
        out_path = output_file if is_last else f"{temp_prefix}{i}.hdf5"

        # Apply the merging.
        merge_by_centre(current_master, next_path, out_path, base_group=base_group, ra_key=ra_key,
                        dec_key=dec_key, tolerance_arcsec=tolerance_arcsec)

        # Clean up temporary files if requested.
        if cleanup and current_master in temp_files and os.path.exists(current_master):
            os.remove(current_master)
            
        if not is_last:
            temp_files.append(out_path)

        current_master = out_path

    return output_file

# Merge the COSMOS-Web tiles into a single master catalogue.
tiles = ['A1', 'A10', 'A4', 'A5', 'A6', 'A7', 'A8', 'A9', 'B1', 'B10', 'B4', 'B5', 'B6', 'B9']
paths = [f'{config.data_dir}/obs/cosmos_web_{tile}_photometry_single.hdf5' 
         for tile in tiles]

merge_catalogues(
    paths, f'{config.data_dir}/obs/cosmos_web_photometry_single.hdf5', 
    tolerance_arcsec=0.3)