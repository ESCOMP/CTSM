"""Unit tests for hillslope_utils module"""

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
