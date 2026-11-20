"""Unit tests for hillslope_utils module"""

import argparse
import re

import numpy as np
import pytest

# The below "pylint: disable" is because pylint complains that netCDF4 has no member Dataset or
# Variable, even though it does.
from netCDF4 import Dataset, Variable  # pylint: disable=no-name-in-module

from ctsm.hillslopes.hillslope_utils import (
    NETCDF_FORMAT,
    add_longxy_latixy_nc,
    add_variable_nc,
    create_variable,
    get_chunks_to_process,
)

# Allow test names that pylint doesn't like; otherwise hard to make them
# readable
# pylint: disable=invalid-name

# Dimension sizes are small and mutually distinct so that shape mix-ups show up
DIM_SIZES = {"nmaxhillcol": 3, "nhillslope": 4, "lsmlat": 5, "lsmlon": 6}

# Arguments shared by the create_variable() tests
VAR_NAME = "MYVAR"
VAR_UNITS = "m"
VAR_LONG_NAME = "my long name"

# What create_variable() is expected to use when dims and data_type aren't given
EXPECTED_DEFAULT_DIMS = ("nmaxhillcol", "lsmlat", "lsmlon")
EXPECTED_DEFAULT_DATA_TYPE = np.float64

# What add_longxy_latixy_nc() is expected to write
EXPECTED_LONGXY_NAME = "LONGXY"
EXPECTED_LONGXY_UNITS = "degrees east"
EXPECTED_LONGXY_LONG_NAME = "longitude"
EXPECTED_LATIXY_NAME = "LATIXY"
EXPECTED_LATIXY_UNITS = "degrees north"
EXPECTED_LATIXY_LONG_NAME = "latitude"
EXPECTED_LONGLAT_DIMS = ("lsmlat", "lsmlon")
EXPECTED_LONGLAT_DATA_TYPE = np.float64
# Deliberately not the expected type, so storing the input dtype would be caught. This is probably
# not a load-bearing assumption, though, so if it needs to change that's probably fine.
LONGLAT_INPUT_DATA_TYPE = np.float32

# The file name prefixes used by the scripts that call get_chunks_to_process()
CHUNK_PREFIX = "chunk"
COMBINED_CHUNK_PREFIX = "combined_chunk"
# A prefix that begins with CHUNK_PREFIX, so chunkier_NN... files must not count as
# chunk_NN... files
LONGER_CHUNK_PREFIX = "chunkier"
# How the scripts format the chunk number in file names
CHUNK_NUM_FORMAT = "{:02d}"
# Chunk file name pieces after the chunk number. Different suffixes let several files share a chunk.
CHUNK_FILE_SUFFIXES = ["a.nc", "b.nc"]
# Files that must not be counted as chunk files for CHUNK_PREFIX
NON_MATCHING_FILE_NAMES = [
    f"{CHUNK_PREFIX}_ab.nc",  # non-digit where the chunk number should be
    f"{CHUNK_PREFIX}_{CHUNK_NUM_FORMAT.format(1)}.txt",  # not a netCDF file
    f"other_{CHUNK_NUM_FORMAT.format(1)}.nc",  # different prefix
]
# A chunk number that appears in the input directory's path but not in any file name
PATH_ONLY_CHUNK = 99


@pytest.fixture(name="nc_path")
def fixture_nc_path(tmp_path):
    """Path of the netCDF file that fixture_dataset creates"""
    return tmp_path / "test_hillslope_utils.nc"


@pytest.fixture(name="dataset")
def fixture_dataset(nc_path):
    """An open, writable netCDF Dataset with the dimensions used by hillslope_utils"""
    dataset = Dataset(nc_path, "w", format=NETCDF_FORMAT)
    for dim_name, dim_size in DIM_SIZES.items():
        dataset.createDimension(dim_name, dim_size)
    yield dataset
    if dataset.isopen():
        dataset.close()


class TestCreateVariable:
    """Tests of create_variable()"""

    def test_defaults(self, dataset, nc_path):
        """
        Check that default dims and data_type are used, attributes are set, and the Variable is
        returned
        """
        nc_var = create_variable(dataset, VAR_NAME, VAR_UNITS, VAR_LONG_NAME)
        assert isinstance(nc_var, Variable)
        assert nc_var.name == VAR_NAME
        dataset.close()

        with Dataset(nc_path) as ds_in:
            var_in = ds_in[VAR_NAME]
            assert var_in.dimensions == EXPECTED_DEFAULT_DIMS
            assert var_in.shape == tuple(DIM_SIZES[d] for d in EXPECTED_DEFAULT_DIMS)
            assert var_in.dtype == EXPECTED_DEFAULT_DATA_TYPE
            assert var_in.units == VAR_UNITS
            assert var_in.long_name == VAR_LONG_NAME

    def test_custom_dims_and_data_type(self, dataset, nc_path):
        """
        Check that non-default dims and data_type are honored
        """
        dims = ("nhillslope", "lsmlon")
        data_type = np.int32
        create_variable(dataset, VAR_NAME, VAR_UNITS, VAR_LONG_NAME, dims=dims, data_type=data_type)
        dataset.close()

        with Dataset(nc_path) as ds_in:
            var_in = ds_in[VAR_NAME]
            assert var_in.dimensions == dims
            assert var_in.shape == tuple(DIM_SIZES[d] for d in dims)
            assert var_in.dtype == data_type
            assert var_in.units == VAR_UNITS
            assert var_in.long_name == VAR_LONG_NAME


class TestAddVariableNc:
    """Tests of add_variable_nc()"""

    def test_data_round_trips(self, dataset, nc_path):
        """
        Check that data, dtype, dims, and attributes all make it into the file
        """
        dims = ("nhillslope", "lsmlat", "lsmlon")
        data_type = np.int32
        shape = tuple(DIM_SIZES[d] for d in dims)
        data = np.arange(np.prod(shape), dtype=data_type).reshape(shape)
        add_variable_nc(
            name=VAR_NAME,
            units=VAR_UNITS,
            long_name=VAR_LONG_NAME,
            data=data,
            dataset=dataset,
            data_type=data_type,
            dims=dims,
        )
        dataset.close()

        with Dataset(nc_path) as ds_in:
            var_in = ds_in[VAR_NAME]
            # Unmasked, so that never-written (fill-valued) data can't pass as equal
            var_in.set_auto_mask(False)
            np.testing.assert_array_equal(var_in[:], data)
            assert var_in.dtype == data_type
            assert var_in.dimensions == dims
            assert var_in.units == VAR_UNITS
            assert var_in.long_name == VAR_LONG_NAME

    @pytest.mark.parametrize("dims_container", [list, tuple])
    def test_dims_list_or_tuple(self, dataset, nc_path, dims_container):
        """
        Check that dims given as a list or as a tuple produce the same variable
        """
        dims_tuple = ("nhillslope", "lsmlon")
        dims = dims_container(dims_tuple)
        shape = tuple(DIM_SIZES[d] for d in dims_tuple)
        data = np.arange(np.prod(shape), dtype=np.float64).reshape(shape)
        add_variable_nc(
            name=VAR_NAME,
            units=VAR_UNITS,
            long_name=VAR_LONG_NAME,
            data=data,
            dataset=dataset,
            dims=dims,
        )
        dataset.close()

        with Dataset(nc_path) as ds_in:
            var_in = ds_in[VAR_NAME]
            assert var_in.dimensions == dims_tuple
            var_in.set_auto_mask(False)
            np.testing.assert_array_equal(var_in[:], data)


class TestAddLongxyLatixyNc:
    """Tests of add_longxy_latixy_nc()"""

    @staticmethod
    def _make_lon_lat():
        """
        Make lon and lat arrays on the (non-square) lsmlat x lsmlon grid. They have different value
        ranges and are not symmetric, so a swap or a transpose changes the result.
        """
        shape = tuple(DIM_SIZES[d] for d in EXPECTED_LONGLAT_DIMS)
        n_cells = np.prod(shape)
        # 0 thru n_cells-1
        lon2d = np.arange(n_cells, dtype=LONGLAT_INPUT_DATA_TYPE).reshape(shape)
        # n_cells thru 2*n_cells-1
        lat2d = np.arange(n_cells, 2 * n_cells, dtype=LONGLAT_INPUT_DATA_TYPE).reshape(shape)
        return lon2d, lat2d

    def test_names_dims_dtype_attributes(self, dataset, nc_path):
        """
        Check that LONGXY and LATIXY are written with the expected dims, dtype, and attributes
        """
        lon2d, lat2d = self._make_lon_lat()
        add_longxy_latixy_nc(lon2d, lat2d, dataset)
        dataset.close()

        expected = {
            EXPECTED_LONGXY_NAME: (EXPECTED_LONGXY_UNITS, EXPECTED_LONGXY_LONG_NAME),
            EXPECTED_LATIXY_NAME: (EXPECTED_LATIXY_UNITS, EXPECTED_LATIXY_LONG_NAME),
        }
        with Dataset(nc_path) as ds_in:
            for name, (units, long_name) in expected.items():
                var_in = ds_in[name]
                assert var_in.dimensions == EXPECTED_LONGLAT_DIMS
                assert var_in.dtype == EXPECTED_LONGLAT_DATA_TYPE
                assert var_in.units == units
                assert var_in.long_name == long_name

    def test_values_not_swapped_or_transposed(self, dataset, nc_path):
        """
        Check that lon2d goes to LONGXY and lat2d goes to LATIXY, each with orientation preserved
        """
        lon2d, lat2d = self._make_lon_lat()
        add_longxy_latixy_nc(lon2d, lat2d, dataset)
        dataset.close()

        with Dataset(nc_path) as ds_in:
            # Unmasked, so that never-written (fill-valued) data can't pass as equal
            ds_in.set_auto_mask(False)
            np.testing.assert_array_equal(ds_in[EXPECTED_LONGXY_NAME][:], lon2d)
            np.testing.assert_array_equal(ds_in[EXPECTED_LATIXY_NAME][:], lat2d)


def make_chunk_files(directory, prefix, chunks, suffixes=None):
    """
    Create empty chunk files in a directory, named {prefix}_{chunk:02d}_{suffix}. The function only
    looks at file names, so the files need no contents. A chunk number repeated in chunks makes
    files only if suffixes differ, so use suffixes to give one chunk several files.

    Args:
        directory (pathlib.Path): Directory in which to make files. Created if needed.
        prefix (str): File name prefix, e.g. CHUNK_PREFIX.
        chunks (list of int): Chunk numbers to make files for.
        suffixes (list of str): Name pieces after the chunk number, one file per chunk per suffix.
            Defaults to CHUNK_FILE_SUFFIXES.
    """
    if suffixes is None:
        suffixes = CHUNK_FILE_SUFFIXES
    directory.mkdir(parents=True, exist_ok=True)
    for chunk in chunks:
        for suffix in suffixes:
            file_name = f"{prefix}_{CHUNK_NUM_FORMAT.format(chunk)}_{suffix}"
            (directory / file_name).touch()


@pytest.fixture(name="chunk_dir")
def fixture_chunk_dir(tmp_path):
    """Path of a directory that doesn't exist yet, in which to make chunk files"""
    return tmp_path / "chunk_files"


class TestGetChunksToProcessAutoDetect:
    """Tests of get_chunks_to_process() when chunks are found from the files on disk"""

    @pytest.mark.parametrize("has_cndx_attr", [False, True])
    def test_sorted_unique(self, chunk_dir, has_cndx_attr):
        """
        Check that chunks come back sorted and de-duplicated whether args has no cndx attribute or
        has cndx=None. Chunks are given out of order and one has several files.
        """
        # 8 wraps to slot 0 of an 8-slot set table, so set iteration gives [8, 1], not sorted order.
        # Small ints that don't wrap (e.g., 3 and 1) would come out sorted even without sorted().
        chunks_made = [8, 1, 1]
        make_chunk_files(chunk_dir, CHUNK_PREFIX, chunks_made)
        args = argparse.Namespace(input_dir=str(chunk_dir))
        if has_cndx_attr:
            args.cndx = None
        assert get_chunks_to_process(args, CHUNK_PREFIX) == sorted(set(chunks_made))

    @pytest.mark.parametrize(
        "prefix, other_prefix",
        [
            (CHUNK_PREFIX, COMBINED_CHUNK_PREFIX),
            (COMBINED_CHUNK_PREFIX, CHUNK_PREFIX),
            (CHUNK_PREFIX, LONGER_CHUNK_PREFIX),
            (LONGER_CHUNK_PREFIX, CHUNK_PREFIX),
        ],
    )
    def test_prefix_isolation(self, chunk_dir, prefix, other_prefix):
        """
        Check that only files with the given prefix count, whether the two prefixes overlap at the
        end (chunk / combined_chunk) or at the start (chunk / chunkier)
        """
        chunks = [2, 4]
        other_chunks = [5, 7]
        make_chunk_files(chunk_dir, prefix, chunks)
        make_chunk_files(chunk_dir, other_prefix, other_chunks)
        args = argparse.Namespace(input_dir=str(chunk_dir), cndx=None)
        assert get_chunks_to_process(args, prefix) == chunks

    def test_non_matching_files_ignored(self, chunk_dir):
        """
        Check that files not named like chunk files are ignored when chunk files are also present
        """
        chunks = [6, 8]
        make_chunk_files(chunk_dir, CHUNK_PREFIX, chunks)
        for file_name in NON_MATCHING_FILE_NAMES:
            (chunk_dir / file_name).touch()
        args = argparse.Namespace(input_dir=str(chunk_dir), cndx=None)
        assert get_chunks_to_process(args, CHUNK_PREFIX) == chunks

    @pytest.mark.parametrize("make_non_matching", [False, True])
    def test_no_files_error(self, chunk_dir, make_non_matching):
        """
        Check that FileNotFoundError naming the directory is raised if the directory is empty or has
        only non-matching files
        """
        chunk_dir.mkdir()
        if make_non_matching:
            for file_name in NON_MATCHING_FILE_NAMES:
                (chunk_dir / file_name).touch()
        args = argparse.Namespace(input_dir=str(chunk_dir), cndx=None)
        with pytest.raises(FileNotFoundError, match=re.escape(str(chunk_dir))):
            get_chunks_to_process(args, CHUNK_PREFIX)

    def test_chunk_in_dir_path_ignored(self, tmp_path):
        """
        Check that chunk numbers come only from file names, not from the input directory's path
        """
        chunks = [1, 3]
        assert PATH_ONLY_CHUNK not in chunks
        path_with_chunk = tmp_path / f"{CHUNK_PREFIX}_{PATH_ONLY_CHUNK}" / "files"
        make_chunk_files(path_with_chunk, CHUNK_PREFIX, chunks)
        args = argparse.Namespace(input_dir=str(path_with_chunk), cndx=None)
        assert get_chunks_to_process(args, CHUNK_PREFIX) == chunks


class TestGetChunksToProcessCndx:
    """Tests of get_chunks_to_process() when chunks are requested with cndx"""

    @staticmethod
    def make_args(chunk_dir, requested):
        """Make args as argparse would for a cndx with nargs=1: a list of one comma-separated str"""
        return argparse.Namespace(
            input_dir=str(chunk_dir), cndx=[",".join(str(c) for c in requested)]
        )

    @pytest.mark.parametrize("requested", [[3], [1, 3]])
    def test_requested_chunks_returned(self, chunk_dir, requested):
        """
        Check that a single requested chunk and a comma-separated list of chunks both come back as
        ints, and that an unrequested chunk on disk is left out
        """
        unrequested = 5
        assert unrequested not in requested
        make_chunk_files(chunk_dir, CHUNK_PREFIX, requested + [unrequested])
        args = self.make_args(chunk_dir, requested)
        assert get_chunks_to_process(args, CHUNK_PREFIX) == requested

    @pytest.mark.parametrize("missing", [0, 4])
    def test_missing_chunk_error(self, chunk_dir, missing):
        """
        Check that FileNotFoundError naming the chunk is raised if a requested chunk has no files,
        including chunk 0
        """
        on_disk = [1, 2]
        assert missing not in on_disk
        make_chunk_files(chunk_dir, CHUNK_PREFIX, on_disk)
        args = self.make_args(chunk_dir, [missing])
        with pytest.raises(FileNotFoundError, match=re.escape(f"not found on disk: {missing} ")):
            get_chunks_to_process(args, CHUNK_PREFIX)

    def test_one_missing_among_present_error(self, chunk_dir):
        """
        Check that FileNotFoundError naming only the missing chunk is raised if one requested chunk
        has no files while the other requested chunks do
        """
        present = [1, 2, 3]
        missing = 7
        assert missing not in present
        make_chunk_files(chunk_dir, CHUNK_PREFIX, present)
        args = self.make_args(chunk_dir, present + [missing])
        with pytest.raises(FileNotFoundError, match=re.escape(f"not found on disk: {missing} ")):
            get_chunks_to_process(args, CHUNK_PREFIX)

    def test_multiple_missing_listed_sorted_error(self, chunk_dir):
        """
        Check that FileNotFoundError lists all missing chunks, sorted and comma-separated, even
        when they are requested out of order
        """
        present = [2, 3]
        # 8 wraps to slot 0 of an 8-slot set table, so set iteration gives [8, 1], not sorted order
        missing = [8, 1]
        assert not set(missing) & set(present)
        make_chunk_files(chunk_dir, CHUNK_PREFIX, present)
        args = self.make_args(chunk_dir, [missing[0], present[0], missing[1]])
        missing_text = ", ".join(str(c) for c in sorted(missing))
        with pytest.raises(
            FileNotFoundError, match=re.escape(f"not found on disk: {missing_text} ")
        ):
            get_chunks_to_process(args, CHUNK_PREFIX)

    def test_non_integer_error(self, chunk_dir):
        """Check that ValueError is raised if cndx has something that isn't an integer"""
        make_chunk_files(chunk_dir, CHUNK_PREFIX, [1])
        non_integer = "xyz"
        args = argparse.Namespace(input_dir=str(chunk_dir), cndx=[non_integer])
        with pytest.raises(ValueError, match=re.escape(repr(non_integer))):
            get_chunks_to_process(args, CHUNK_PREFIX)
