# Copyright (C) 2013 by Colorado State University
# Contact: Michael Hamilton <hamiltom@cs.colostate.edu>
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 2 of the License, or (at
# your option) any later version.
"""Minimal legacy container for iDiffIR summary results."""

from __future__ import annotations


class iDiffIRres:
    """Container for iDiffIR results."""

    def __init__(self, exp: object) -> None:
        self.exp = exp
