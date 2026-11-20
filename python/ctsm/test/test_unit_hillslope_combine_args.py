"""Unit tests for the argument parsers of the hillslope combine scripts"""

import logging
import os
import re

import pytest

from ctsm.hillslopes import combine_chunk_files, combine_gridcell_files

# Allow test names that pylint doesn't like; otherwise hard to make them
# readable
# pylint: disable=invalid-name

# The parsers under test. Tests of behavior shared by both scripts are parametrized over these.
PARSERS = [
    pytest.param(combine_gridcell_files.parse_arguments, id="gridcell"),
    pytest.param(combine_chunk_files.parse_arguments, id="chunk"),
]

# Names of the files and directories that the fixtures create in tmp_path
INPUT_FILE_NAME = "surfdata.nc"
INPUT_DIR_NAME = "input_chunks"
# Name of the (not yet existing) output file that combine_chunk_files requires
OUTPUT_FILE_NAME = "combined.nc"

# Long names of the options that both parsers require. Dropping one of these from the minimal
# arguments must make parsing fail.
INPUT_FILE_OPT = "--input-file"
INPUT_DIR_OPT = "--input-dir"
OUTPUT_FILE_OPT = "--output-file"
# Options, beyond --input-file and --input-dir, that each parser requires. Each maps the option to
# the name of a not-yet-existing file in tmp_path to use as its value. A new parser under test must
# be declared here.
EXTRA_REQUIRED_OPTS = {
    combine_gridcell_files.parse_arguments: {},
    combine_chunk_files.parse_arguments: {OUTPUT_FILE_OPT: OUTPUT_FILE_NAME},
}

# Short forms of the above
INPUT_FILE_SHORT_OPT = "-i"
INPUT_DIR_SHORT_OPT = "-d"
# Long names of the shared options that have defaults
DEM_SOURCE_OPT = "--dem-source"
N_BINS_OPT = "--n-bins"
HILLSLOPE_FORM_OPT = "--hillslope-form"
OVERWRITE_OPT = "--overwrite"

# Defaults the parsers are expected to use when the option isn't given
EXPECTED_DEFAULT_DEM_SOURCE = "MERIT"
EXPECTED_DEFAULT_N_BINS = 4
EXPECTED_DEFAULT_HILLSLOPE_FORM = "Trapezoidal"
EXPECTED_DEFAULT_OVERWRITE = False

# Values that differ from the defaults, so that ignoring the option would be caught
GIVEN_DEM_SOURCE = "COPDEM"
GIVEN_N_BINS = 7
GIVEN_HILLSLOPE_FORM = "Gaussian"
GIVEN_OVERWRITE = True

# A value that --n-bins must reject
NON_INTEGER_N_BINS = "seven"

# What argparse prints when --n-bins gets a value that isn't an int, built from the pieces
# argparse uses: "argument --n-bins: invalid int value: 'seven'"
INVALID_INT_MESSAGE = f"argument {N_BINS_OPT}: invalid int value: '{NON_INTEGER_N_BINS}'"

# What argparse prints when required options are missing, followed by the option names. Unlike
# the option names, this isn't also in the usage line that argparse prints on every error.
REQUIRED_MISSING_MESSAGE = "the following arguments are required"

# The exit code argparse uses when it rejects the command line
ARGPARSE_ERROR_EXIT_CODE = 2

# The logging option that both parsers add, and the root logger level it is expected to produce
DEBUG_OPT = "--debug"
EXPECTED_DEBUG_LOGGING_LEVEL = logging.DEBUG
# A root logger level that no logging option produces, to start from
START_LOGGING_LEVEL = logging.CRITICAL

# Names of paths in tmp_path that don't exist, to give as the input file and input directory
MISSING_INPUT_FILE_NAME = "no_such_surfdata.nc"
MISSING_INPUT_DIR_NAME = "no_such_input_chunks"
# What both parsers' error messages start with when the input file or input directory is missing.
# Each is followed by ": " and the path.
INPUT_FILE_NOT_FOUND_MESSAGE = "Input file not found"
INPUT_DIR_NOT_FOUND_MESSAGE = "Input directory not found"

# Options specific to combine_gridcell_files
OUTPUT_DIR_OPT = "--output-dir"
CNDX_OPT = "--cndx"
# Name of a directory in tmp_path to be the cwd, distinct from tmp_path itself
CWD_SUBDIR_NAME = "work"
# Names of nested directories, none of which exist yet, to give as --output-dir
MISSING_OUTPUT_DIR_PARTS = ("no_such_out", "nested", "deeper")
# Name of a regular file in tmp_path to give as --output-dir
OUTPUT_DIR_FILE_NAME = "not_a_dir.txt"
# What combine_gridcell_files's error message starts with when --output-dir is a file. It is
# followed by ": " and the path.
OUTPUT_DIR_NOT_A_DIR_MESSAGE = "--output-dir exists but is not a directory"
# A comma-separated list of chunks to give as --cndx
GIVEN_CNDX = "1,3"

# Options and names specific to combine_chunk_files
OUTPUT_FILE_SHORT_OPT = "-o"
# Names of nested directories, none of which exist yet, to be the parent of --output-file
MISSING_OUTPUT_PARENT_PARTS = ("no_such_out_parent", "nested", "deeper")
# Contents of an existing output file, to check that it is left alone
EXISTING_OUTPUT_CONTENTS = "previous output"
# Name of a directory in tmp_path to give as --output-file
OUTPUT_FILE_DIR_NAME = "a_directory"
# The start of combine_chunk_files's error messages about --output-file. The first two are followed
# by ": " and the path.
OUTPUT_FILE_EXISTS_MESSAGE = "Output file already exists"
OUTPUT_FILE_IS_DIR_MESSAGE = "Output file is a directory"
OUTPUT_FILE_EMPTY_MESSAGE = "--output-file must not be empty"


def to_argv(args):
    """
    Convert a dict of options to an argv list. Each key is an option string (e.g., "--n-bins").
    Each value is that option's argument, or None for a flag that takes no argument.

    Tests can build on minimal_args() by adding or updating keys, or by deleting keys to drop
    options, and then call this.
    """
    argv = []
    for option, value in args.items():
        argv.append(option)
        if value is not None:
            argv.append(str(value))
    return argv


@pytest.fixture(autouse=True, name="restore_root_logger_level")
def fixture_restore_root_logger_level():
    """
    Restore the root logger's level after each test, because parse_arguments() sets it globally
    """
    root_logger = logging.getLogger()
    original_level = root_logger.level
    yield
    root_logger.setLevel(original_level)


@pytest.fixture(autouse=True, name="in_tmp_path")
def fixture_in_tmp_path(tmp_path, monkeypatch):
    """
    Run each test in tmp_path, so that combine_gridcell_files's default --output-dir (the current
    directory) can never be in the repo
    """
    monkeypatch.chdir(tmp_path)


@pytest.fixture(name="input_file")
def fixture_input_file(tmp_path):
    """An existing input file in tmp_path"""
    path = tmp_path / INPUT_FILE_NAME
    path.touch()
    return path


@pytest.fixture(name="input_dir")
def fixture_input_dir(tmp_path):
    """An existing input directory in tmp_path"""
    path = tmp_path / INPUT_DIR_NAME
    path.mkdir()
    return path


@pytest.fixture(name="minimal_args")
def fixture_minimal_args(tmp_path, input_file, input_dir):
    """
    A function that, given one of the parse_arguments functions, returns a dict of the options
    needed to make it parse successfully: --input-file, --input-dir, and whatever
    EXTRA_REQUIRED_OPTS declares for that parser (each as a not-yet-existing path in tmp_path).

    Later tests should copy the dict, then add, update or delete keys to build the case they need,
    and pass it through to_argv() before calling parse_fn(). Example:
        args = minimal_args(parse_fn)
        del args[INPUT_DIR_OPT]
        args[OVERWRITE_OPT] = None
        parse_fn(to_argv(args))
    """

    def minimal_args(parse_fn):
        args = {INPUT_FILE_OPT: input_file, INPUT_DIR_OPT: input_dir}
        for option, file_name in EXTRA_REQUIRED_OPTS[parse_fn].items():
            args[option] = tmp_path / file_name
        return args

    return minimal_args


@pytest.mark.parametrize("parse_fn", PARSERS)
class TestSharedOptions:
    """Tests of the options that both parsers share: required, defaults, types, short forms"""

    @pytest.mark.parametrize("missing_opt", [INPUT_FILE_OPT, INPUT_DIR_OPT])
    def test_required_option_missing(self, parse_fn, minimal_args, missing_opt, capsys):
        """Check that omitting --input-file or --input-dir is an argparse error naming the option"""
        args = minimal_args(parse_fn)
        del args[missing_opt]

        with pytest.raises(SystemExit) as exc_info:
            parse_fn(to_argv(args))

        assert exc_info.value.code == ARGPARSE_ERROR_EXIT_CODE
        stderr = capsys.readouterr().err
        assert REQUIRED_MISSING_MESSAGE in stderr
        assert missing_opt in stderr

    def test_defaults(self, parse_fn, minimal_args):
        """Check the values of --dem-source, --n-bins, --hillslope-form, --overwrite if not given"""
        args = parse_fn(to_argv(minimal_args(parse_fn)))

        assert args.dem_source == EXPECTED_DEFAULT_DEM_SOURCE
        assert args.n_bins == EXPECTED_DEFAULT_N_BINS
        assert args.hillslope_form == EXPECTED_DEFAULT_HILLSLOPE_FORM
        assert args.overwrite is EXPECTED_DEFAULT_OVERWRITE

    def test_given_values_honored(self, parse_fn, minimal_args):
        """Check that given values are used, and that n_bins is converted to an int"""
        argv = to_argv(
            {
                **minimal_args(parse_fn),
                DEM_SOURCE_OPT: GIVEN_DEM_SOURCE,
                N_BINS_OPT: GIVEN_N_BINS,
                HILLSLOPE_FORM_OPT: GIVEN_HILLSLOPE_FORM,
                OVERWRITE_OPT: None,
            }
        )

        args = parse_fn(argv)

        assert args.dem_source == GIVEN_DEM_SOURCE
        assert args.n_bins == GIVEN_N_BINS
        assert isinstance(args.n_bins, int)
        assert args.hillslope_form == GIVEN_HILLSLOPE_FORM
        assert args.overwrite is GIVEN_OVERWRITE

    def test_n_bins_non_integer(self, parse_fn, minimal_args, capsys):
        """Check that a non-integer --n-bins is an argparse error about an invalid int value"""
        argv = to_argv({**minimal_args(parse_fn), N_BINS_OPT: NON_INTEGER_N_BINS})

        with pytest.raises(SystemExit) as exc_info:
            parse_fn(argv)

        assert exc_info.value.code == ARGPARSE_ERROR_EXIT_CODE
        assert INVALID_INT_MESSAGE in capsys.readouterr().err

    @pytest.mark.parametrize(
        "short_opt, long_opt",
        [
            (INPUT_FILE_SHORT_OPT, INPUT_FILE_OPT),
            (INPUT_DIR_SHORT_OPT, INPUT_DIR_OPT),
        ],
    )
    def test_short_and_long_forms_equivalent(self, parse_fn, minimal_args, short_opt, long_opt):
        """Check that -i/--input-file and -d/--input-dir give the same result"""
        # The name of the attribute argparse puts the option's value in
        dest = long_opt.lstrip("-").replace("-", "_")
        args_long = minimal_args(parse_fn)
        assert long_opt in args_long
        # Swap the long option for the short one, keeping its value
        args_short = {
            (short_opt if option == long_opt else option): value
            for option, value in args_long.items()
        }

        parsed_long = parse_fn(to_argv(args_long))
        parsed_short = parse_fn(to_argv(args_short))

        assert getattr(parsed_short, dest) == getattr(parsed_long, dest)
        assert getattr(parsed_long, dest) == str(args_long[long_opt])


@pytest.mark.parametrize("parse_fn", PARSERS)
def test_logging_wiring_debug_sets_root_logger_level(parse_fn, minimal_args):
    """Check that --debug is accepted and sets the root logger level to DEBUG

    This is a minimal test to check that the standard CTSM logging is hooked up.
    It probably should be extended to check the other logging flags too.
    """
    root_logger = logging.getLogger()
    # Start at a level that --debug can't produce, so that a parser that doesn't apply the
    # logging options is caught
    root_logger.setLevel(START_LOGGING_LEVEL)
    assert root_logger.level != EXPECTED_DEBUG_LOGGING_LEVEL
    argv = to_argv({**minimal_args(parse_fn), DEBUG_OPT: None})

    parse_fn(argv)

    assert root_logger.level == EXPECTED_DEBUG_LOGGING_LEVEL


@pytest.mark.parametrize("parse_fn", PARSERS)
class TestSharedExistenceChecks:
    """Tests of the checks, shared by both parsers, that the input file and directory exist"""

    def test_input_file_missing(self, parse_fn, minimal_args, tmp_path):
        """Check that a nonexistent --input-file is a FileNotFoundError naming the path"""
        missing_path = tmp_path / MISSING_INPUT_FILE_NAME
        assert not missing_path.exists()
        args = {**minimal_args(parse_fn), INPUT_FILE_OPT: missing_path}
        expected = re.escape(f"{INPUT_FILE_NOT_FOUND_MESSAGE}: {missing_path}")

        with pytest.raises(FileNotFoundError, match=expected):
            parse_fn(to_argv(args))

    def test_input_dir_missing(self, parse_fn, minimal_args, tmp_path):
        """Check that a nonexistent --input-dir is a FileNotFoundError naming the path"""
        missing_path = tmp_path / MISSING_INPUT_DIR_NAME
        assert not missing_path.exists()
        args = {**minimal_args(parse_fn), INPUT_DIR_OPT: missing_path}
        expected = re.escape(f"{INPUT_DIR_NOT_FOUND_MESSAGE}: {missing_path}")

        with pytest.raises(FileNotFoundError, match=expected):
            parse_fn(to_argv(args))

    def test_existing_inputs_returned(self, parse_fn, minimal_args, input_file, input_dir):
        """Check that if the input file and directory exist, parsing succeeds and returns them"""
        args = parse_fn(to_argv(minimal_args(parse_fn)))

        assert args.input_file == str(input_file)
        assert args.input_dir == str(input_dir)


class TestGridcellOptions:
    """Tests of the options specific to combine_gridcell_files: --output-dir and --cndx"""

    def test_output_dir_defaults_to_cwd(self, minimal_args, tmp_path, monkeypatch):
        """Check that, without --output-dir, the default is the cwd at the time of the call"""
        parse_fn = combine_gridcell_files.parse_arguments
        cwd = tmp_path / CWD_SUBDIR_NAME
        cwd.mkdir()
        monkeypatch.chdir(cwd)
        args = minimal_args(parse_fn)
        assert OUTPUT_DIR_OPT not in args

        parsed = parse_fn(to_argv(args))

        assert os.path.samefile(parsed.output_dir, cwd)
        assert not os.path.samefile(parsed.output_dir, tmp_path)

    def test_missing_output_dir_created(self, minimal_args, tmp_path):
        """Check that a nonexistent --output-dir, with several missing ancestors, is created"""
        parse_fn = combine_gridcell_files.parse_arguments
        output_dir = tmp_path.joinpath(*MISSING_OUTPUT_DIR_PARTS)
        assert not output_dir.parent.exists()
        args = {**minimal_args(parse_fn), OUTPUT_DIR_OPT: output_dir}

        parsed = parse_fn(to_argv(args))

        assert output_dir.is_dir()
        assert parsed.output_dir == str(output_dir)

    def test_output_dir_is_file(self, minimal_args, tmp_path):
        """Check that an --output-dir that is a regular file is a NotADirectoryError naming it"""
        parse_fn = combine_gridcell_files.parse_arguments
        output_dir = tmp_path / OUTPUT_DIR_FILE_NAME
        output_dir.touch()
        args = {**minimal_args(parse_fn), OUTPUT_DIR_OPT: output_dir}
        expected = re.escape(f"{OUTPUT_DIR_NOT_A_DIR_MESSAGE}: {output_dir}")

        with pytest.raises(NotADirectoryError, match=expected):
            parse_fn(to_argv(args))

        assert output_dir.is_file()

    def test_cndx_default_none(self, minimal_args):
        """Check that --cndx is None if not given"""
        parse_fn = combine_gridcell_files.parse_arguments
        args = minimal_args(parse_fn)
        assert CNDX_OPT not in args

        parsed = parse_fn(to_argv(args))

        assert parsed.cndx is None

    def test_cndx_given_is_one_element_list(self, minimal_args):
        """Check that a given --cndx is a one-element list holding the string as typed"""
        parse_fn = combine_gridcell_files.parse_arguments
        args = {**minimal_args(parse_fn), CNDX_OPT: GIVEN_CNDX}

        parsed = parse_fn(to_argv(args))

        assert parsed.cndx == [GIVEN_CNDX]


def list_tree(root):
    """Return the sorted paths, relative to root, of everything under root"""
    return sorted(path.relative_to(root) for path in root.rglob("*"))


class TestChunkOptions:
    """Tests of the checks specific to combine_chunk_files: --output-file"""

    def test_output_file_required(self, minimal_args, capsys):
        """Check that omitting --output-file is an argparse error naming the option"""
        parse_fn = combine_chunk_files.parse_arguments
        args = minimal_args(parse_fn)
        del args[OUTPUT_FILE_OPT]

        with pytest.raises(SystemExit) as exc_info:
            parse_fn(to_argv(args))

        assert exc_info.value.code == ARGPARSE_ERROR_EXIT_CODE
        stderr = capsys.readouterr().err
        assert REQUIRED_MISSING_MESSAGE in stderr
        assert OUTPUT_FILE_OPT in stderr

    @pytest.mark.parametrize(
        "spelling",
        [
            pytest.param(OUTPUT_FILE_SHORT_OPT, id="short"),
            pytest.param(OUTPUT_FILE_OPT, id="long"),
        ],
    )
    def test_output_file_short_and_long_forms(self, minimal_args, tmp_path, spelling):
        """Check that both -o and --output-file give the output file"""
        parse_fn = combine_chunk_files.parse_arguments
        output_file = tmp_path / OUTPUT_FILE_NAME
        args = minimal_args(parse_fn)
        del args[OUTPUT_FILE_OPT]
        args[spelling] = output_file
        # Make sure that only the spelling under test is given
        assert [opt for opt in (OUTPUT_FILE_SHORT_OPT, OUTPUT_FILE_OPT) if opt in args] == [
            spelling
        ]

        parsed = parse_fn(to_argv(args))

        assert parsed.output_file == str(output_file)

    def test_output_file_exists_without_overwrite(self, minimal_args, tmp_path):
        """Check that an existing --output-file without --overwrite is a FileExistsError"""
        parse_fn = combine_chunk_files.parse_arguments
        output_file = tmp_path / OUTPUT_FILE_NAME
        output_file.write_text(EXISTING_OUTPUT_CONTENTS)
        args = {**minimal_args(parse_fn), OUTPUT_FILE_OPT: output_file}
        assert OVERWRITE_OPT not in args
        expected = re.escape(f"{OUTPUT_FILE_EXISTS_MESSAGE}: {output_file}")

        with pytest.raises(FileExistsError, match=expected):
            parse_fn(to_argv(args))

        assert output_file.read_text() == EXISTING_OUTPUT_CONTENTS

    def test_output_file_exists_with_overwrite(self, minimal_args, tmp_path):
        """Check that an existing --output-file with --overwrite parses and is left untouched"""
        parse_fn = combine_chunk_files.parse_arguments
        output_file = tmp_path / OUTPUT_FILE_NAME
        output_file.write_text(EXISTING_OUTPUT_CONTENTS)
        args = {**minimal_args(parse_fn), OUTPUT_FILE_OPT: output_file, OVERWRITE_OPT: None}

        parsed = parse_fn(to_argv(args))

        assert parsed.output_file == str(output_file)
        assert parsed.overwrite is GIVEN_OVERWRITE
        assert output_file.read_text() == EXISTING_OUTPUT_CONTENTS

    def test_missing_output_parent_created(self, minimal_args, tmp_path):
        """Check that a missing parent of --output-file, with several missing levels, is created"""
        parse_fn = combine_chunk_files.parse_arguments
        output_file = tmp_path.joinpath(*MISSING_OUTPUT_PARENT_PARTS, OUTPUT_FILE_NAME)
        assert not output_file.parent.parent.exists()
        args = {**minimal_args(parse_fn), OUTPUT_FILE_OPT: output_file}

        parsed = parse_fn(to_argv(args))

        assert output_file.parent.is_dir()
        assert not output_file.exists()
        assert parsed.output_file == str(output_file)

    def test_bare_output_file_name_creates_nothing(self, minimal_args, tmp_path):
        """Check that an --output-file with no directory part parses and creates nothing"""
        parse_fn = combine_chunk_files.parse_arguments
        args = {**minimal_args(parse_fn), OUTPUT_FILE_OPT: OUTPUT_FILE_NAME}
        before = list_tree(tmp_path)

        parsed = parse_fn(to_argv(args))

        assert parsed.output_file == OUTPUT_FILE_NAME
        assert list_tree(tmp_path) == before

    @pytest.mark.parametrize(
        "case",
        [
            # Each case is (missing option, name of the missing path, start of the error message)
            pytest.param(
                (INPUT_FILE_OPT, MISSING_INPUT_FILE_NAME, INPUT_FILE_NOT_FOUND_MESSAGE),
                id="input_file",
            ),
            pytest.param(
                (INPUT_DIR_OPT, MISSING_INPUT_DIR_NAME, INPUT_DIR_NOT_FOUND_MESSAGE),
                id="input_dir",
            ),
        ],
    )
    def test_failed_parse_leaves_no_output_dir(self, minimal_args, tmp_path, case):
        """Check that a parse that fails on a missing input doesn't create the output directory"""
        missing_opt, missing_name, not_found_message = case
        parse_fn = combine_chunk_files.parse_arguments
        output_file = tmp_path.joinpath(*MISSING_OUTPUT_PARENT_PARTS, OUTPUT_FILE_NAME)
        missing_input = tmp_path / missing_name
        assert not missing_input.exists()
        assert not output_file.parent.exists()
        args = {
            **minimal_args(parse_fn),
            missing_opt: missing_input,
            OUTPUT_FILE_OPT: output_file,
        }
        expected = re.escape(f"{not_found_message}: {missing_input}")

        with pytest.raises(FileNotFoundError, match=expected):
            parse_fn(to_argv(args))

        assert not output_file.parent.exists()

    @pytest.mark.parametrize(
        "case",
        [
            # Each case is (dir_exists, trailing_separator, overwrite)
            pytest.param((False, True, False), id="missing_with_trailing_separator"),
            pytest.param((True, False, False), id="existing_dir"),
            pytest.param((True, False, True), id="existing_dir_overwrite"),
        ],
    )
    def test_output_file_is_directory(self, minimal_args, tmp_path, case):
        """Check that an --output-file that is, or ends like, a directory is an IsADirectoryError"""
        dir_exists, trailing_separator, overwrite = case
        parse_fn = combine_chunk_files.parse_arguments
        output_dir = tmp_path / OUTPUT_FILE_DIR_NAME
        if dir_exists:
            output_dir.mkdir()
        output_file = str(output_dir) + (os.sep if trailing_separator else "")
        args = {**minimal_args(parse_fn), OUTPUT_FILE_OPT: output_file}
        if overwrite:
            args[OVERWRITE_OPT] = None
        expected = re.escape(f"{OUTPUT_FILE_IS_DIR_MESSAGE}: {output_file}")
        before = list_tree(tmp_path)

        with pytest.raises(IsADirectoryError, match=expected):
            parse_fn(to_argv(args))

        assert list_tree(tmp_path) == before
        assert output_dir.exists() == dir_exists

    def test_output_file_empty(self, minimal_args, tmp_path):
        """Check that an empty --output-file is a ValueError and creates nothing"""
        parse_fn = combine_chunk_files.parse_arguments
        args = {**minimal_args(parse_fn), OUTPUT_FILE_OPT: ""}
        expected = re.escape(OUTPUT_FILE_EMPTY_MESSAGE)
        before = list_tree(tmp_path)

        with pytest.raises(ValueError, match=expected):
            parse_fn(to_argv(args))

        assert list_tree(tmp_path) == before
