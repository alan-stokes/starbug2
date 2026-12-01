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

from typing import Final
from starbug2.constants import (
    NIRCAM, DetectorLengths, STAR_BUG_MIRI, PROBLEMATIC_FILTER_ID)


# (struct) containing JWST filter info
class FilterStruct:
    # noinspection SpellCheckingInspection, PyPep8Naming
    def __init__(
            self, full_width_half_max: float, instr: int, length: int,
            nlambda: int | None = None):
        """

        :param full_width_half_max:
        :param instr:
        :param length:
        :param nlambda: How many wavelengths to model for broadband?
            The default depends on how wide the filter is: (5,3,1) for
            types (W,M,N) respectively in webb.stpsf, and its default is 40
        """
        self._full_width_half_max: float = full_width_half_max
        self._instr: int = instr
        self._length: int = length
        self._nlambda: int | None = nlambda

    @property
    def full_width_half_max(self) -> float:
        return self._full_width_half_max

    @property
    def instr(self) -> int:
        return self._instr

    @property
    def length(self) -> int:
        return self._length

    # noinspection SpellCheckingInspection, PyPep8Naming
    @property
    def nlambda(self) -> int | None:
        return self._nlambda
