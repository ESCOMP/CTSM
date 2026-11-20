"""
Utilities for hillslope scripts to share
"""

import os
import glob
import re
import numpy as np

NETCDF_FORMAT = "NETCDF3_64BIT_OFFSET"


def add_longxy_latixy_nc(lon2d, lat2d, ds_out):
    """
    Add LONGXY and LATIXY to a netCDF file
    """
    add_variable_nc(
        name="LONGXY",
        units="degrees east",
        long_name="longitude",
        data=lon2d,
        dataset=ds_out,
        dims=["lsmlat", "lsmlon"],
    )
    add_variable_nc(
        name="LATIXY",
        units="degrees north",
        long_name="latitude",
        data=lat2d,
        dataset=ds_out,
        dims=["lsmlat", "lsmlon"],
    )


def create_variable(
    outfile,
    name,
    units,
    long_name,
    *,
    dims=(
        "nmaxhillcol",
        "lsmlat",
        "lsmlon",
    ),
    data_type=np.float64,
):
    """
    Convenient function to use for making hillslope variables
    """

    # Variable in netCDF output file
    nc_var = outfile.createVariable(
        name,
        data_type,
        dims,
    )
    nc_var.units = units
    nc_var.long_name = long_name

    return nc_var


def add_variable_nc(
    *,
    name,
    units,
    long_name,
    data,
    dataset,
    data_type=np.float64,
    dims=("nmaxhillcol", "lsmlat", "lsmlon"),
):
    """
    Convenient function to use for adding hillslope variables to a Dataset with netcdf
    """

    if isinstance(dims, list):
        dims = tuple(dims)

    # Make variable
    nc_var = create_variable(
        dataset,
        name,
        units,
        long_name,
        dims=dims,
        data_type=data_type,
    )

    # Fill with data
    nc_var[:] = data


def _find_chunks_on_disk(input_dir, prefix):
    """
    Find the chunk numbers for which files exist in a directory

    Args:
        input_dir (str): Directory to search.
        prefix (str): File name prefix preceding the chunk number (e.g., "chunk").

    Returns:
        list of int: Sorted unique chunk numbers found.

    Raises:
        FileNotFoundError: If no matching files are found in input_dir.
    """
    file_list = glob.glob(os.path.join(input_dir, prefix + "_[0-9]*nc"))
    if not file_list:
        raise FileNotFoundError(f"No files found in '{input_dir}'")
    chunks = set()
    for file_path in file_list:
        # The glob guarantees that the basename matches
        match = re.match(rf"{re.escape(prefix)}_(\d+)", os.path.basename(file_path))
        chunks.add(int(match.group(1)))
    return sorted(chunks)


def get_chunks_to_process(args, prefix):
    """
    Get list of chunks to process

    Args:
        args (argparse.Namespace): Parsed arguments. Must have input_dir. If it has a non-None
            cndx (a one-element list containing a comma-separated string of chunk numbers), those
            chunks are returned; otherwise all chunks found in input_dir are returned.
        prefix (str): File name prefix preceding the chunk number (e.g., "chunk").

    Returns:
        list of int: Chunk numbers to process. If from cndx, order and duplicates are kept.

    Raises:
        FileNotFoundError: If no files are found in input_dir, or if any chunk requested in cndx
            has no files there.
        ValueError: If cndx contains something that is not an integer.
    """
    chunks_on_disk = _find_chunks_on_disk(args.input_dir, prefix)
    if not hasattr(args, "cndx") or args.cndx is None:
        return chunks_on_disk

    chunks_to_process = [int(cndx) for cndx in args.cndx[0].split(",")]
    missing = sorted(set(chunks_to_process) - set(chunks_on_disk))
    if missing:
        raise FileNotFoundError(
            f"Requested chunks not found on disk: {', '.join(str(x) for x in missing)} "
            + f"(input_dir: '{args.input_dir}')"
        )
    return chunks_to_process
