"""Copyright (C) 2026 UKATC

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>."""
import os

from command_line_interfaces.main import starbug_internal_main
from constants import ExitStates
from star_bug_config import StarBugMainConfig
from tests.generic import (
    clean, verify_test_data_exists, TEST_PATH_STR, TEST_FILTER_090W_FITS)


def create_config_file(
    config: StarBugMainConfig = StarBugMainConfig()) -> StarBugMainConfig:
    """
    generate the param file used for command line behaviour.
    :param config: the config, or uses a default
    :return: None
    """
    config.unfreeze()
    config.do_star_detection = True
    config.output_file = TEST_PATH_STR
    config.fits_images = [TEST_FILTER_090W_FITS]
    config.custom_filter = "F090W"
    config.freeze()
    return config


def test_custom_psf() -> None:
    """
    test that if we do all things right, but don't have any detections. it
    goes boom.
    :return: None
    """
    clean()
    verify_test_data_exists()
    config: StarBugMainConfig = create_config_file()
    config.unfreeze()
    config.freeze()
    exit_code: ExitStates
    exit_code = starbug_internal_main(config)
    assert exit_code == ExitStates.EXIT_SUCCESS

    # verify files were made as expected.
    custom_stars_file: str = os.path.join(
        TEST_PATH_STR, "image_custom_fit_stars-ap.fits")

    assert not os.path.exists(custom_stars_file)

    clean()