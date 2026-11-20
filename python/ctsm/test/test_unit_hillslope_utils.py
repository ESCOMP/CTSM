"""Unit tests for hillslope_utils module"""

import numpy as np
import pytest

# The below "pylint: disable" is because pylint complains that netCDF4 has no member Dataset or
# Variable, even though it does.
from netCDF4 import Dataset, Variable  # pylint: disable=no-name-in-module

from ctsm.hillslopes.hillslope_utils import NETCDF_FORMAT, add_variable_nc, create_variable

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
