"""Unit tests for get_gridcell_indices in combine_gridcell_files"""

import os
import re

import pytest

from ctsm.hillslopes.combine_gridcell_files import get_gridcell_indices

# Allow test names that pylint doesn't like; otherwise hard to make them
# readable
# pylint: disable=invalid-name

# Suffix of a gridcell file's name, with the j and i indices filled in
SUFFIX_FORMAT = "_j_{:03d}_i_{:03d}.nc"
# Start of a gridcell file's name
TEMPLATE = "hillslopes_example"

# Indices that the names below are built from. j and i differ so that a swap shows.
J = 12
I = 345
# Indices wider than the three digits that SUFFIX_FORMAT pads to
J_WIDE = 1234
I_WIDE = 56789
# Indices that differ from J and I, to put in the parts of the path that must be ignored
J_OTHER = 678
I_OTHER = 901


def make_name(j, i, template=TEMPLATE):
    """Build a gridcell file name from its indices"""
    return template + SUFFIX_FORMAT.format(j, i)


class TestGetGridcellIndices:
    """Tests of get_gridcell_indices"""

    def test_indices_from_name(self):
        """The indices that the name was built from come back, in order, as ints"""
        result = get_gridcell_indices(make_name(J, I))
        assert result == (J, I)
        assert all(isinstance(x, int) for x in result)

    def test_indices_wider_than_padding(self):
        """Indices of 1000 or more aren't truncated"""
        assert get_gridcell_indices(make_name(J_WIDE, I_WIDE)) == (J_WIDE, I_WIDE)

    def test_directory_names_ignored(self):
        """Only the basename is read, even if directory names look like indices"""
        directory = os.path.join("data", f"j_{J_OTHER}", f"i_{I_OTHER}")
        path = os.path.join(directory, make_name(J, I))
        assert get_gridcell_indices(path) == (J, I)

    def test_template_part_ignored(self):
        """Only the suffix is read, even if the rest of the basename looks like indices"""
        template = f"{TEMPLATE}_j_{J_OTHER}_i_{I_OTHER}_extra"
        assert get_gridcell_indices(make_name(J, I, template)) == (J, I)

    @pytest.mark.parametrize(
        "name",
        [
            pytest.param(TEMPLATE + ".nc", id="no_suffix"),
            pytest.param(TEMPLATE + "_j_ab_i_{:03d}.nc".format(I), id="non_digit_j"),
            pytest.param(TEMPLATE + "_j_{:03d}_i_cd.nc".format(J), id="non_digit_i"),
            pytest.param(make_name(J, I) + ".bak", id="suffix_not_at_end"),
            pytest.param(TEMPLATE + "_i_{:03d}_j_{:03d}.nc".format(I, J), id="i_before_j"),
        ],
    )
    def test_invalid_name(self, name):
        """A name without a valid suffix is an error that names the file"""
        path = os.path.join("some_dir", name)
        with pytest.raises(ValueError, match=re.escape(path)):
            get_gridcell_indices(path)
