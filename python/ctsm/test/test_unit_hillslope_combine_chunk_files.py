"""Unit tests for helper functions in combine_chunk_files"""

import argparse
import re

import numpy as np
import numpy.testing as npt
import pytest
from netCDF4 import Dataset  # pylint: disable=no-name-in-module

from ctsm.hillslopes.combine_chunk_files import finish_saving, get_mask_var

# Allow test names that pylint doesn't like; otherwise hard to make them
# readable
# pylint: disable=invalid-name

# Dimension names and sizes of every test file's 2-d variables
DIMS = ("lsmlat", "lsmlon")
SHAPE = (2, 3)

PFTDATA_MASK = "PFTDATA_MASK"
LANDFRAC_PFT = "LANDFRAC_PFT"
OTHER_VAR = "SOME_OTHER_VAR"

# LANDFRAC_PFT_VALUES has values between 0 and 1, so the tests would catch get_mask_var
# converting them to 0/1 (combine_chunk_files.main does that conversion, not get_mask_var). The
# two masks differ from each other, so that using the wrong one would show. The values are not
# symmetric, so that a swap or transpose would show.
PFTDATA_MASK_VALUES = np.array([[0, 1, 1], [1, 0, 1]], dtype=np.int32)
LANDFRAC_PFT_VALUES = np.array([[0.0, 0.25, 0.5], [0.75, 0.0, 1.0]])
OTHER_VAR_VALUES = np.array([[7.0, 8.0, 9.0], [10.0, 11.0, 12.0]])

# For finish_saving. All of these differ from each other and are asymmetric, so that writing the
# wrong variable, a swap, or a transpose would show.
AREA = "AREA"
LONGXY = "LONGXY"
LATIXY = "LATIXY"
AREA_VALUES = np.array([[1.5, 2.5, 3.5], [4.5, 5.5, 6.5]])
LONGXY_VALUES = np.array([[-60.0, -59.0, -58.0], [-60.0, -59.0, -58.0]])
LATIXY_VALUES = np.array([[-3.0, -3.0, -3.0], [-2.0, -2.0, -2.0]])
AREA_UNITS = "km^2"
AREA_LONG_NAME = "area"


def write_surface_file(path, variables):
    """Write a small netCDF file with the given {name: 2-d array} variables"""
    with Dataset(path, "w") as ds_out:
        for dim, size in zip(DIMS, SHAPE):
            ds_out.createDimension(dim, size)
        for name, values in variables.items():
            var = ds_out.createVariable(name, values.dtype, DIMS)
            var[:] = values


@pytest.fixture(name="make_surface_ds")
def fixture_make_surface_ds(tmp_path):
    """Factory that writes a surface file with the given variables and opens it for reading.
    Every file it opens is closed at teardown."""
    opened = []

    def _make(variables):
        path = tmp_path / f"surface_{len(opened)}.nc"
        write_surface_file(path, variables)
        ds_in = Dataset(path, "r")
        opened.append(ds_in)
        return ds_in

    yield _make
    for ds_in in opened:
        ds_in.close()


class TestGetMaskVar:
    """Tests of get_mask_var"""

    def test_only_pftdata_mask(self, make_surface_ds):
        """PFTDATA_MASK alone is chosen, and its values come back as-is"""
        ds = make_surface_ds({OTHER_VAR: OTHER_VAR_VALUES, PFTDATA_MASK: PFTDATA_MASK_VALUES})
        name, values = get_mask_var(ds)
        assert name == PFTDATA_MASK
        npt.assert_array_equal(values, PFTDATA_MASK_VALUES)

    def test_only_landfrac_pft(self, make_surface_ds):
        """LANDFRAC_PFT alone is chosen, and its values come back not binarized"""
        ds = make_surface_ds({OTHER_VAR: OTHER_VAR_VALUES, LANDFRAC_PFT: LANDFRAC_PFT_VALUES})
        name, values = get_mask_var(ds)
        assert name == LANDFRAC_PFT
        npt.assert_array_equal(values, LANDFRAC_PFT_VALUES)

    def test_both_prefers_landfrac_pft(self, make_surface_ds):
        """With both present, LANDFRAC_PFT wins over PFTDATA_MASK"""
        ds = make_surface_ds({LANDFRAC_PFT: LANDFRAC_PFT_VALUES, PFTDATA_MASK: PFTDATA_MASK_VALUES})
        name, values = get_mask_var(ds)
        assert name == LANDFRAC_PFT
        npt.assert_array_equal(values, LANDFRAC_PFT_VALUES)

    def test_neither_raises_keyerror_listing_options(self, make_surface_ds):
        """No mask variable is a KeyError whose message lists both options"""
        ds = make_surface_ds({OTHER_VAR: OTHER_VAR_VALUES})
        # Lookaheads, so that both names must appear, in any order. Nearly equivalent to
        # `pytest.raises(KeyError) as excinfo` then asserting that both variable names are in the
        # message, except this lookahead method wouldn't check any lines after the first.
        match = "".join(f"(?=.*{re.escape(option)})" for option in (PFTDATA_MASK, LANDFRAC_PFT))
        with pytest.raises(KeyError, match=match):
            get_mask_var(ds)


class TestFinishSaving:
    """Tests of finish_saving"""

    @staticmethod
    def _run_finish_saving(tmp_path, input_variables):
        """Run finish_saving on a new input file with the given variables and a new output file
        that has only the lsmlat/lsmlon dimensions. Returns the output file's path."""
        input_file = tmp_path / "input.nc"
        output_file = tmp_path / "output.nc"
        write_surface_file(input_file, input_variables)
        with Dataset(output_file, "w") as ds_out:
            for dim, size in zip(DIMS, SHAPE):
                ds_out.createDimension(dim, size)
        args = argparse.Namespace(input_file=str(input_file), output_file=str(output_file))
        finish_saving(args)
        return output_file

    def test_area_copied_with_attributes(self, tmp_path):
        """AREA in the input is copied to the output with its values, dims, units and long_name;
        guards against AREA being dropped, mis-copied or mislabeled"""
        output_file = self._run_finish_saving(
            tmp_path, {LONGXY: LONGXY_VALUES, LATIXY: LATIXY_VALUES, AREA: AREA_VALUES}
        )
        with Dataset(output_file, "r") as ds_out:
            area_var = ds_out.variables[AREA]
            npt.assert_array_equal(area_var[:], AREA_VALUES)
            assert area_var.dimensions == DIMS
            assert area_var.units == AREA_UNITS
            assert area_var.long_name == AREA_LONG_NAME

    def test_no_area_in_input_means_none_in_output(self, tmp_path):
        """No AREA in the input means no AREA in the output (and no error); guards against
        finish_saving creating an empty AREA variable. LONGXY and LATIXY are still saved."""
        output_file = self._run_finish_saving(
            tmp_path, {LONGXY: LONGXY_VALUES, LATIXY: LATIXY_VALUES}
        )
        with Dataset(output_file, "r") as ds_out:
            assert AREA not in ds_out.variables
            npt.assert_array_equal(ds_out.variables[LONGXY][:], LONGXY_VALUES)
            npt.assert_array_equal(ds_out.variables[LATIXY][:], LATIXY_VALUES)
