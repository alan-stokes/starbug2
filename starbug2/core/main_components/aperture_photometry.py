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
from collections.abc import Callable

import numpy as np
from astropy.io.fits import ImageHDU, PrimaryHDU, Header, HDUList
from astropy.table import Column, Table, hstack
from starbug2.constants import (
    ExitStates, TableColumn, ImageHeaderTags, NIRCAM_STRING, MIRI_STRING, DQ,
    HeaderTags, FileExtensions, Modes)
from starbug2.core.star_bug_config import StarBugMainConfig
from starbug2.interfaces.star_bug_interface import StarBugInterface
from starbug2.routines.app_phot_routine import APPhotRoutine
from starbug2.utilities.utils import (
    p_error, warn, ext_names, flux_to_pogson_mag, reindex, export_table,
    get_data_path, printf)


class AperturePhotometry:
    """
    this class contains the main logic for running aperture photometry from
    starbug main.
    """

    @staticmethod
    def check_states(detections, image, filter_string) -> ExitStates:
        """
        checks if the inputs are in a valid state.
        :param detections: Table of source positions or None if empty.
        :type detections: Table | None
        :param image: Full FITS HDU list containing the data extensions.
        :type image: HDUList | None
        :param filter_string: Name of the photometric filter band used.
        :type filter_string: str | None
        :return: exit fail if the inputs are not valid, success otherwise.
        :rtype: ExitStates
        """
        if detections is None:
            p_error("No detection source file loaded (-d file-ap.fits)\n")
            return ExitStates.EXIT_FAIL
        if image is None:
            p_error("No image provided")
            return ExitStates.EXIT_FAIL
        if len({TableColumn.X_0, TableColumn.Y_0, TableColumn.X_INIT,
                TableColumn.Y_INIT, TableColumn.X_CENTROID,
                TableColumn.Y_CENTROID} & set(detections.colnames)) < 2:
            p_error("No pixel coordinates in source file\n")
            return ExitStates.EXIT_FAIL
        if filter_string is None:
            p_error("no filter name")
            return ExitStates.EXIT_FAIL
        return ExitStates.EXIT_SUCCESS

    @staticmethod
    def remove_detection_columns(detections, filter_string) -> Table:
        """
        removes columns from the detections to prepare it for photometry.
        :param detections: Table of source positions
        :type detections: Table
        :param filter_string:  Name of the photometric filter band used.
        :type filter_string: str
        :return:
        """
        new_columns: tuple[str, str, str, str, str, str | None, str] = (
            TableColumn.SMOOTHNESS, TableColumn.FLUX, TableColumn.E_FLUX,
            TableColumn.SKY, TableColumn.FLAG, filter_string,
            f"e{filter_string}")
        assert detections is not None
        detections.remove_columns(
            set(new_columns) & set(detections.colnames))
        return detections

    @staticmethod
    def radius_from_enc_energy(
            filter_string: str, ee_frac: float,
            table_f_name: str | None, sub_array_label: str | None) -> float:
        """
        :param filter_string: the filter string
        :type filter_string: str
        :param ee_frac: the encircled energy
        :type ee_frac: float
        :param table_f_name: the table file name
        :type table_f_name: str
        :param sub_array_label: the sub array label
        :type sub_array_label: str | None
        :return: the radius value
        :rtype: float
        """
        t_ap_corr = Table.read(table_f_name, format="fits")

        if (len({TableColumn.EE_FRACTION, TableColumn.RADIUS} &
                set(t_ap_corr.col_names)) != 2):
            raise ValueError("invalid col_names size.")

        # Crop down table
        if HeaderTags.FILTER_LOWER in t_ap_corr.col_names:
            t_ap_corr = t_ap_corr[
                (t_ap_corr[HeaderTags.FILTER_LOWER] == filter_string)]

        # Crop down table
        if TableColumn.PUPIL in t_ap_corr.col_names:
            t_ap_corr = t_ap_corr[t_ap_corr[TableColumn.PUPIL] == Modes.CLEAR]

        # filter off to the specific subarray
        if (sub_array_label is not None
                and TableColumn.SUBARRAY in t_ap_corr.colnames):
            t_ap_corr = t_ap_corr[
                t_ap_corr[TableColumn.SUBARRAY] == sub_array_label]

        return float(
            np.interp(
                ee_frac, t_ap_corr[TableColumn.EE_FRACTION],
                t_ap_corr[TableColumn.RADIUS]))

    @staticmethod
    def calc_ap_corr(
        filter_string: str, radius: float, sub_array_label: str | None,
        table_f_name: str | None = None,
        verbose: int | bool = 0) -> float:
        """
        Using CRDS ap_corr table, fit a curve to the radius vs ap_corr
        columns and then return ap_corr to respective input radius

        :param filter_string: the filter string
        :type filter_string: str
        :param radius: the radius
        :type radius: float
        :param sub_array_label: the sub array label
        :type sub_array_label: str | None
        :param table_f_name: the table file name
        :type table_f_name: str
        :param verbose: int for verbose.
        :type verbose: int
        :return: the ap_corr float.
        :rtype: float
        """

        tmp: Table = Table.read(table_f_name, format="fits")
        t_ap_corr: Table
        if HeaderTags.FILTER_LOWER in tmp.colnames:
            t_ap_corr = tmp[(tmp[HeaderTags.FILTER_LOWER] == filter_string)]
        else:
            t_ap_corr = tmp

        if TableColumn.PUPIL in t_ap_corr.colnames:
            t_ap_corr = t_ap_corr[t_ap_corr[TableColumn.PUPIL] == Modes.CLEAR]

        if (sub_array_label is not None
            and TableColumn.SUBARRAY in t_ap_corr.colnames):
            t_ap_corr = t_ap_corr[
                t_ap_corr[TableColumn.SUBARRAY] == sub_array_label]

        ap_corr: float = float(np.interp(
            radius, t_ap_corr[TableColumn.RADIUS],
            t_ap_corr[TableColumn.AP_CORR]))
        if verbose:
            printf(f"-> estimating aperture correction: {ap_corr:.3g}\n")
        return ap_corr

    @staticmethod
    def get_aperture_correction_values(
            config: StarBugMainConfig, info: dict[str, str],
            log: Callable[[str], None], filter_string: str,
            full_width_half_max: float, sub_array_label: str | None) -> (
               tuple[float, float, float, float]):
        """
        Determines the aperture radii and calculates the aperture correction.

        Resolves the appropriate instrument calibration file to compute the
        photometric aperture radius based on config constraints, falling back
        to profiling via FWHM or default values if required.

        :param config: Configuration instance containing engine parameters.
        :type config: StarBugMainConfig
        :param info: Metadata dictionary detailing execution properties.
        :type info: dict[str, str]
        :param log: Callable logging function for status tracking.
        :type log: Callable[[str], None]
        :param filter_string: Name of the photometric filter band used.
        :type filter_string: str
        :param full_width_half_max: FWHM value for stellar profiles.
        :type full_width_half_max: float
        :param sub_array_label: Sub-array label for ap correction.
        :type sub_array_label: str | None
        :return: A tuple containing the calculated parameters: (aperture
                 radius, sky inner radius, sky outer radius, aperture
                 correction factor).
        :rtype: Tuple[float, float, float, float]
        :raises FileNotFoundError when the table_f_name does not exist
        """
        ap_corr_f_name: str | None = None
        if config.ap_corr_file_override is not None:
            ap_corr_f_name = config.ap_corr_file_override
        elif info.get(ImageHeaderTags.INSTRUMENT) == NIRCAM_STRING:
            ap_corr_f_name = os.path.join(
                get_data_path(), "apcorr_nircam.fits")
        elif info.get(ImageHeaderTags.INSTRUMENT) == MIRI_STRING:
            ap_corr_f_name = os.path.join(
                get_data_path(), "apcorr_miri.fits")

        if ap_corr_f_name is not None and os.path.exists(ap_corr_f_name):
            log(f"-> apcorr file: {ap_corr_f_name}\n")
        else:
            warn("No apcorr file available for instrument\n")
            raise FileNotFoundError("cant find the apcorr file.")

        radius: float = float(config.aperture_phot_radius)
        ee_frac: float = float(config.encircled_energy_fraction)
        sky_in: float = float(config.sky_annulus_inner_radius)
        sky_out: float = float(config.sky_annulus_outer_radius)

        if ee_frac >= 0 and sub_array_label is not None:
            radius = AperturePhotometry.radius_from_enc_energy(
                filter_string, ee_frac, ap_corr_f_name, sub_array_label)
            if radius > 0:
                log(
                    "-> calculating aperture radius from encircled energy\n")
        else:
            log("-> using aperture radius from config due to not using a"
                " JWST fits file.")

        if radius <= 0:
            if (radius := full_width_half_max) > 0:
                log("-> using FWHM as aperture radius\n")
            else:
                log(
                    "No valid aperture radius was detected. defaulting "
                    "to default value of 2")
                radius = 2.0
        if sub_array_label is not None:
            ap_corr: float = AperturePhotometry.calc_ap_corr(
                filter_string, radius, sub_array_label,
                table_f_name=ap_corr_f_name, verbose=config.verbose_logs)
        else:
            ap_corr = 1
            log("Not using a JWST fits file, so aperture correction will "
                "not be applied.")
        return radius, sky_in, sky_out, ap_corr

    # noinspection SpellCheckingInspection
    @staticmethod
    def aperture_photometry(
            detections: Table | None, image: HDUList | None,
            filter_string: str | None, log: Callable[[str], None],
            config: StarBugMainConfig, info: dict[str, str],
            full_width_half_max: float, out_dir: str | None,
            b_name: str | None, header: Header,
            background: ImageHDU | PrimaryHDU | None,
            main_image: ImageHDU | PrimaryHDU,
            sub_array_label: str | None) -> tuple[Table, ExitStates]:
        """
         Executes aperture photometry processing steps.

         Performs background subtraction and measures fluxes within specified
         aperture radii for all detected sources.

         :param detections: Table of source positions or None if empty.
         :type detections: Table | None
         :param image: Full FITS HDU list containing the data extensions.
         :type image: HDUList | None
         :param filter_string: Name of the photometric filter band used.
         :type filter_string: str | None
         :param log: Callable logging function for status tracking.
         :type log: Callable[[str], None]
         :param config: Configuration instance containing engine parameters.
         :type config: StarBugMainConfig
         :param info: Metadata dictionary detailing execution properties.
         :type info: dict[str, str]
         :param full_width_half_max: FWHM value for stellar profiles.
         :type full_width_half_max: float
         :param out_dir: Output target directory for exported tables.
         :type out_dir: str | None
         :param b_name: Base filename prefix used for exporting results.
         :type b_name: str
         :param header: FITS header containing primary data metadata.
         :type header: Header
         :param background: Estimated background map array image if loaded.
         :type background: ImageHDU | PrimaryHDU | None
         :param main_image: Primary target image array used for measurements.
         :type main_image: ImageHDU | PrimaryHDU
         :param sub_array_label: Sub-array label used for extracting ap corr.
         :type sub_array_label: str | None
         :return: Extracted source table and the resulting status state.
         :rtype: Tuple[Table, ExitStates]
         """
        status: ExitStates = AperturePhotometry.check_states(
            detections, image, filter_string)
        if status is not ExitStates.EXIT_SUCCESS:
            return Table(), ExitStates.EXIT_FAIL

        assert detections is not None
        assert filter_string is not None
        assert image is not None
        detections = AperturePhotometry.remove_detection_columns(
            detections, filter_string)

        # APERTURE PHOTOMETRY
        log("\nRunning Aperture Photometry\n")

        image_data: np.ndarray
        error: np.ndarray
        image_data, error, _, _ = StarBugInterface.prepare_image_arrays(
            image, log, background, header, main_image)

        # Aperture Correction
        radius, sky_in, sky_out, ap_corr = (
            AperturePhotometry.get_aperture_correction_values(
                config, info, log, filter_string, full_width_half_max,
                sub_array_label))

        # Run Photometry
        app_hot: APPhotRoutine = APPhotRoutine(
            radius, sky_in, sky_out, verbose=config.verbose_logs)

        dq_flags: np.ndarray | None
        if DQ in ext_names(image):
            dq_flags = image[DQ].data.copy()
        else:
            dq_flags = None
        ap_cat: Table = app_hot(
            image_data, detections, error=error, dq_flags=dq_flags,
            ap_corr=ap_corr, sig_sky=config.sigma_sky)

        filter_string: str = filter_string if filter_string else "mag"

        # Extract magnitudes
        mag: np.ndarray
        mag_err: np.ndarray
        mag, mag_err = flux_to_pogson_mag(
            ap_cat[TableColumn.FLUX], ap_cat[TableColumn.E_FLUX])

        # Add columns to the catalogue
        ap_cat.add_column(Column(
            mag + config.zero_point_magnitude, filter_string))
        ap_cat.add_column(Column(mag_err, f"e{filter_string}"))

        # Update detections
        detections = hstack((detections, ap_cat))

        # Check for insanity
        if detections is None:
            return Table(), ExitStates.EXIT_FAIL

        if config.clean_sources:
            detections_length = len(detections)
            if (smooth_lo := config.smooth_low) != "":
                detections.remove_rows(
                    detections[TableColumn.SMOOTHNESS] < smooth_lo)
            if (smooth_hi := config.smooth_high) != "":
                detections.remove_rows(
                    detections[TableColumn.SMOOTHNESS] > smooth_hi)
            if len(detections) != detections_length:
                log(f"-> removing {detections_length - len(detections)} "
                    f"sources outside SMOOTH range\n")

        reindex(detections)
        detections.meta[HeaderTags.FILTER] = filter_string

        assert out_dir is not None
        f_name = os.path.join(out_dir, f"{b_name}{FileExtensions.AP}")
        log(f"--> {f_name}\n")
        export_table(detections, f_name, header=header)

        return detections, ExitStates.EXIT_SUCCESS
