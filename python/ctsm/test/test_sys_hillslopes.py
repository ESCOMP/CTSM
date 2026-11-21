#!/usr/bin/env python3

"""System tests for hillslope processing"""

import os

import logging
import unittest
import tempfile
import shutil
import sys
import glob
import re

import xarray as xr

# -- add python/ctsm  to path (needed if we want to run test stand-alone)
_CTSM_PYTHON = os.path.join(os.path.dirname(os.path.realpath(__file__)), os.pardir, os.pardir)
sys.path.insert(1, _CTSM_PYTHON)
# pylint: disable=wrong-import-position
from ctsm.path_utils import path_to_ctsm_root
from ctsm import unit_testing
from ctsm import ctsm_logging
from ctsm.hillslopes.combine_gridcell_files import main as combine_gridcell_files
from ctsm.hillslopes.combine_chunk_files import main as combine_chunk_files
from ctsm.hillslopes.synthetic_hillslope import main as synthetic_hillslope

# Allow test names that pylint doesn't like; otherwise hard to make them
# readable
# pylint: disable=invalid-name

# Directory name containing "j_" and "i_". Gridcell-index parsing must ignore it, because only the
# file's name gives the gridcell's position.
INPUT_DIR_NAME_WITH_J_I = "run_j_001_i_002"

# Directory name containing neither "j_" nor "i_", for tests of index width
INPUT_DIR_NAME_WIDE_INDICES = "wide_indices_gridcell_files"

# Format of each j/i number in the renamed gridcell files: nine digits, zero-padded
WIDE_INDEX_FORMAT = "{:09d}"

# The test grid in testinputs/hillslopes/gridcell_files/ is 5x5: one file for each j and i in
# range(GRID_SIZE)
GRID_SIZE = 5

# Format of each j/i number in the names of the files in testinputs/hillslopes/gridcell_files/:
# three digits, zero-padded
GRIDCELL_FILES_INDEX_FORMAT = "{:03d}"

# Name of the directory that combine_gridcell_files tests write their output to
CHUNKFILES_OUT_DIR_NAME = "chunk_files_out"

# Name of the output file that tests of existing-output handling create before running
# combine_gridcell_files. It's the name combine_gridcell_files builds for chunk 1 with default
# arguments.
PRECREATED_OUTPUT_NAME = "combined_chunk_01_HAND_4_col_hillslope_geo_params_Trapezoidal_MERIT.nc"

# Contents of that pre-created file. Not a netCDF file, so nothing could mistake it for script
# output.
PRECREATED_OUTPUT_CONTENT = b"sentinel content, not netCDF"

# DEM source in the names of the files in testinputs/hillslopes/gridcell_files/. It's the default
# of combine_gridcell_files's --dem-source, and the part of the name the script's file lookup uses
# that follows the hillslope form.
GRIDCELL_FILES_DEM_SOURCE = "MERIT"

# DEM source that replaces GRIDCELL_FILES_DEM_SOURCE in the names of the renamed gridcell files in
# tests of chunks with no matching files
OTHER_DEM_SOURCE = "SRTM"

# Part of the name, between the chunk number and the DEM source, that combine_gridcell_files builds
# from its default --n-bins and --hillslope-form
DEFAULT_TEMPLATE_BEFORE_DEM_SOURCE = "HAND_4_col_hillslope_geo_params_Trapezoidal"

# Regex for the log message that combine_gridcell_files gives for a chunk it skips because no
# gridcell files match; the group is the chunk number
SKIP_MESSAGE_REGEX = r"Chunk (\d+): Skipping; no files found matching "


def _j_i_suffix(j, i, index_format):
    """
    Returns the end of a gridcell file's name, which holds its j and i numbers
    """
    return f"_j_{index_format.format(j)}_i_{index_format.format(i)}.nc"


class TestHillslopes(unittest.TestCase):
    """System tests for CTSM-specific hillslope scripts"""

    def setUp(self):
        # Where in the /testinputs directory are the input and comparison file(s)?
        testinputs_path = os.path.join(path_to_ctsm_root(), "python", "ctsm", "test", "testinputs")
        testinputs_hills_path = os.path.join(testinputs_path, "hillslopes")
        self._testinputs_hills_path = testinputs_hills_path
        self._gridcell_files_dir = os.path.join(testinputs_hills_path, "gridcell_files")
        self._chunk_files_dir = os.path.join(testinputs_hills_path, "chunk_files")

        # Make /_tempdir for use by these tests.
        self._previous_dir = os.getcwd()
        self._tempdir = tempfile.mkdtemp()

        # Obtain paths for the files being created in /_tempdir
        self._outdir = os.path.join(self._tempdir, "hillslopes")
        os.makedirs(self._outdir)

        # What is the surface dataset we're using?
        self._fsurdat = os.path.join(
            testinputs_path, "surfdata_5x5_amazon_hist_16pfts_CMIP6_2000_c231031.nc"
        )

    def tearDown(self):
        """
        Remove temporary directory
        """
        os.chdir(self._previous_dir)
        shutil.rmtree(self._tempdir, ignore_errors=True)

    def _combine_gridcell_files(self, verbose, outdir, input_dir=None, extra_args=()):
        """
        Combines gridcell files into chunk files
        """

        if input_dir is None:
            input_dir = self._gridcell_files_dir

        # Set arguments
        sys.argv = [
            "combine_gridcell_files",
            "-i",
            self._fsurdat,
            "-d",
            input_dir,
            "-o",
            outdir,
        ]
        if verbose:
            sys.argv += ["-v"]
        sys.argv += list(extra_args)

        # Call script
        combine_gridcell_files()

    def _enable_logging_for_test(self):
        """
        Re-enables logging for the current test. unit_testing.setup_for_tests() (used by
        run_ctsm_py_tests and this file's __main__) globally disables logging, which would stop
        assertLogs from capturing anything. The previous setting is restored after the test.
        """
        previous_disable_level = logging.root.manager.disable
        logging.disable(logging.NOTSET)
        self.addCleanup(logging.disable, previous_disable_level)

    def _precreate_output_file(self, outdir_chunkfiles):
        """
        Creates, in outdir_chunkfiles, the output file that combine_gridcell_files would write for
        chunk 1, containing PRECREATED_OUTPUT_CONTENT. Returns its path.
        """
        os.makedirs(outdir_chunkfiles, exist_ok=True)
        precreated_file = os.path.join(outdir_chunkfiles, PRECREATED_OUTPUT_NAME)
        with open(precreated_file, "wb") as f:
            f.write(PRECREATED_OUTPUT_CONTENT)
        return precreated_file

    def _assert_chunk_files_match_comparison(self, outdir_chunkfiles, skip_names=()):
        """
        Asserts that outdir_chunkfiles has the same files, with the same contents, as the
        comparison chunk_files directory
        """

        # Make sure every output file matches its counterpart in the comparison directory
        output_files = glob.glob(os.path.join(outdir_chunkfiles, "*.nc"))
        output_files.sort()
        for output_file in output_files:
            if os.path.basename(output_file) in skip_names:
                continue
            comparison_file = os.path.join(
                self._chunk_files_dir,
                os.path.basename(output_file),
            )
            output_ds = xr.open_dataset(output_file)
            comparison_ds = xr.open_dataset(comparison_file)
            xr.testing.assert_equal(output_ds, comparison_ds)

        # Make sure the output directory contains every expected file
        comparison_files = glob.glob(os.path.join(self._chunk_files_dir, "*.nc"))
        comparison_files.sort()
        for comparison_file in comparison_files:
            output_file = os.path.join(
                outdir_chunkfiles,
                os.path.basename(comparison_file),
            )
            if not os.path.exists(output_file):
                raise RuntimeError(f"Expected output file not found: '{output_file}'")

    def test_combine_gridcell_files(self):
        """
        Tests combine_gridcell_files
        """

        # Call script
        outdir_chunkfiles = os.path.join(self._outdir, CHUNKFILES_OUT_DIR_NAME)
        self._combine_gridcell_files(verbose=True, outdir=outdir_chunkfiles)

        self._assert_chunk_files_match_comparison(outdir_chunkfiles)

    def test_combine_gridcell_files_input_dir_has_j_i(self):
        """
        Tests that combine_gridcell_files gets each gridcell file's j/i from its filename only,
        not from "j_"/"i_" in the input directory's path
        """

        # Copy gridcell files to a directory whose name contains "j_" and "i_"
        input_dir = os.path.join(self._tempdir, INPUT_DIR_NAME_WITH_J_I)
        shutil.copytree(self._gridcell_files_dir, input_dir)

        # Call script
        outdir_chunkfiles = os.path.join(self._outdir, CHUNKFILES_OUT_DIR_NAME)
        self._combine_gridcell_files(verbose=True, outdir=outdir_chunkfiles, input_dir=input_dir)

        self._assert_chunk_files_match_comparison(outdir_chunkfiles)

    def test_combine_gridcell_files_nine_digit_indices(self):
        """
        Tests that combine_gridcell_files reads j/i numbers wider than three digits.
        """

        # Copy gridcell files, renaming each so its j/i numbers are formatted with WIDE_INDEX_FORMAT
        input_dir = os.path.join(self._tempdir, INPUT_DIR_NAME_WIDE_INDICES)
        os.makedirs(input_dir)
        for j in range(GRID_SIZE):
            for i in range(GRID_SIZE):
                old_suffix = _j_i_suffix(j, i, GRIDCELL_FILES_INDEX_FORMAT)
                new_suffix = _j_i_suffix(j, i, WIDE_INDEX_FORMAT)
                # Left-hand side makes this fail loudly if anything other than exactly 1 file found
                (gridcell_file,) = glob.glob(
                    os.path.join(self._gridcell_files_dir, "*" + old_suffix)
                )
                new_name = os.path.basename(gridcell_file)[: -len(old_suffix)] + new_suffix
                shutil.copy(gridcell_file, os.path.join(input_dir, new_name))

        # Call script
        outdir_chunkfiles = os.path.join(self._outdir, CHUNKFILES_OUT_DIR_NAME)
        self._combine_gridcell_files(verbose=True, outdir=outdir_chunkfiles, input_dir=input_dir)

        self._assert_chunk_files_match_comparison(outdir_chunkfiles)

    def test_combine_gridcell_files_existing_output_skipped(self):
        """
        Tests that combine_gridcell_files, without --overwrite, warns about and leaves alone an
        output file that already exists, while still writing every other output. Guards against
        the script overwriting (or crashing on) existing output, or silently skipping it.
        """

        # Pre-create one chunk's output file
        outdir_chunkfiles = os.path.join(self._outdir, CHUNKFILES_OUT_DIR_NAME)
        precreated_file = self._precreate_output_file(outdir_chunkfiles)

        # Call script
        self._enable_logging_for_test()
        with self.assertLogs(ctsm_logging.logger, level="WARNING") as logs:
            self._combine_gridcell_files(verbose=True, outdir=outdir_chunkfiles)

        # The warning names the pre-created file
        self.assertIn(f"{precreated_file} exists; skipping", [r.getMessage() for r in logs.records])

        # The pre-created file is unchanged
        with open(precreated_file, "rb") as f:
            self.assertEqual(f.read(), PRECREATED_OUTPUT_CONTENT)

        # Every other output is right, and none is missing
        self._assert_chunk_files_match_comparison(
            outdir_chunkfiles, skip_names=[PRECREATED_OUTPUT_NAME]
        )

    def test_combine_gridcell_files_existing_output_overwritten(self):
        """
        Tests that combine_gridcell_files, with --overwrite, warns about and replaces an output
        file that already exists. Guards against the script skipping existing output despite
        --overwrite, or overwriting it without a warning.
        """

        # Pre-create one chunk's output file
        outdir_chunkfiles = os.path.join(self._outdir, CHUNKFILES_OUT_DIR_NAME)
        precreated_file = self._precreate_output_file(outdir_chunkfiles)

        # Call script
        self._enable_logging_for_test()
        with self.assertLogs(ctsm_logging.logger, level="WARNING") as logs:
            self._combine_gridcell_files(
                verbose=True, outdir=outdir_chunkfiles, extra_args=["--overwrite"]
            )

        # The warning names the pre-created file
        self.assertIn(
            f"{precreated_file} exists; overwriting", [r.getMessage() for r in logs.records]
        )

        # Every output, including the pre-created file, is right, and none is missing
        self._assert_chunk_files_match_comparison(outdir_chunkfiles)

    def test_combine_gridcell_files_no_matching_files(self):
        """
        Tests that combine_gridcell_files, for chunks found in the input directory but with no
        gridcell files matching the name it builds for them, logs that it is skipping each chunk
        and writes nothing. Guards against the script crashing, combining nothing into empty
        output files, or skipping silently.
        """

        # Copy gridcell files, renaming each so it keeps its chunk_NN prefix and _j_..._i_....nc
        # suffix but has OTHER_DEM_SOURCE instead of GRIDCELL_FILES_DEM_SOURCE between them
        old_part = f"_{GRIDCELL_FILES_DEM_SOURCE}_j_"
        new_part = f"_{OTHER_DEM_SOURCE}_j_"
        input_dir = os.path.join(self._tempdir, "other_dem_source_gridcell_files")
        os.makedirs(input_dir)
        for gridcell_file in glob.glob(os.path.join(self._gridcell_files_dir, "*.nc")):
            old_name = os.path.basename(gridcell_file)
            self.assertIn(DEFAULT_TEMPLATE_BEFORE_DEM_SOURCE + old_part, old_name)
            new_name = old_name.replace(old_part, new_part)
            shutil.copy(gridcell_file, os.path.join(input_dir, new_name))

        # The chunks the script should find are the ones in the renamed copies
        expected_chunks = sorted(
            {int(re.match(r"chunk_(\d+)_", name).group(1)) for name in os.listdir(input_dir)}
        )
        self.assertGreater(len(expected_chunks), 0)

        # Call script with default arguments
        outdir_chunkfiles = os.path.join(self._outdir, CHUNKFILES_OUT_DIR_NAME)
        self._enable_logging_for_test()
        with self.assertLogs(ctsm_logging.logger, level="INFO") as logs:
            self._combine_gridcell_files(
                verbose=True, outdir=outdir_chunkfiles, input_dir=input_dir
            )
        messages = [r.getMessage() for r in logs.records]

        # Each chunk is skipped, with a message naming it and the pattern looked for
        for chunk in expected_chunks:
            pattern = os.path.join(
                input_dir,
                f"chunk_{chunk:02d}_{DEFAULT_TEMPLATE_BEFORE_DEM_SOURCE}_"
                + f"{GRIDCELL_FILES_DEM_SOURCE}*.nc",
            )
            self.assertIn(f"Chunk {chunk}: Skipping; no files found matching {pattern}", messages)

        # Only the expected chunks are skipped, each once
        skipped_chunks = sorted(
            int(match.group(1)) for m in messages if (match := re.match(SKIP_MESSAGE_REGEX, m))
        )
        self.assertEqual(skipped_chunks, expected_chunks)

        # No chunk was combined, and no output file was written
        self.assertFalse(
            [m for m in messages if "combining" in m.lower() or "created" in m.lower()]
        )
        self.assertEqual(os.listdir(outdir_chunkfiles), [])

    def test_combine_chunk_files(self):
        """
        Tests combine_chunk_files
        """

        # Call script
        output_file = os.path.join(self._outdir, "hillslope_data.nc")
        sys.argv = [
            "combine_chunk_files",
            "-i",
            self._fsurdat,
            "-d",
            self._chunk_files_dir,
            "-o",
            output_file,
            "-v",
        ]
        combine_chunk_files()

        # Open output file
        output_ds = xr.open_dataset(output_file)

        # Open comparison file
        comparison_file = os.path.join(
            self._testinputs_hills_path,
            "hilldata_5x5_amazon_16pfts_Irrig_CMIP6_simyr2000_c171214.nc",
        )
        comparison_ds = xr.open_dataset(comparison_file)
        comparison_ds = comparison_ds.drop_vars("AREA")

        # Compare
        xr.testing.assert_equal(output_ds, comparison_ds)

    def test_synthetic_hillslope(self):
        """
        Tests synthetic_hillslope with default settings
        """

        # Call script
        output_file = os.path.join(self._outdir, "synthetic_hillslope_data.nc")
        sys.argv = [
            "synthetic_hillslope",
            "-i",
            self._fsurdat,
            "-o",
            output_file,
        ]
        synthetic_hillslope()

        # Open output file
        output_ds = xr.open_dataset(output_file)

        # Open comparison file
        comparison_file = os.path.join(
            self._testinputs_hills_path,
            "synthetic_hilldata_5x5_amazon_16pfts_CMIP6_2000_c261120.nc",
        )
        comparison_ds = xr.open_dataset(comparison_file)

        # Compare
        xr.testing.assert_equal(output_ds, comparison_ds)


if __name__ == "__main__":
    unit_testing.setup_for_tests()
    unittest.main()
