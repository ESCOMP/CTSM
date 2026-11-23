"""Unit tests for helper functions in combine_chunk_files"""

import re

import numpy as np
import numpy.testing as npt
import pytest
from netCDF4 import Dataset  # pylint: disable=no-name-in-module

from ctsm.hillslopes.combine_chunk_files import get_mask_var

# Allow test names that pylint doesn't like; otherwise hard to make them
# readable
# pylint: disable=invalid-name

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


def write_surface_file(path, variables):
    """Write a small netCDF file with the given {name: 2-d array} variables"""
    with Dataset(path, "w") as ds_out:
        ds_out.createDimension("lsmlat", PFTDATA_MASK_VALUES.shape[0])
        ds_out.createDimension("lsmlon", PFTDATA_MASK_VALUES.shape[1])
        for name, values in variables.items():
            var = ds_out.createVariable(name, values.dtype, ("lsmlat", "lsmlon"))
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
