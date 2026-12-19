# -*- coding: utf-8

"""Module for testing helpers shared by the piping tests.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/piping/helpers.py

SPDX-License-Identifier: MIT
"""

import numpy as np


def calc_buried_pipe_resistance(depth, r_i, r_o, ground_tc, insulation_tc):
    """First order multipole formula of Wallentén (1991), eq. 2.2 to 2.5.

    The correction term is multiplied by :code:`1 - beta`, to evaluate it at
    :code:`beta = 1`.
    """
    beta = ground_tc / insulation_tc * np.log(r_o / r_i)
    u = 2 * depth / r_o
    inverse_h = (
        np.log(u) + beta + (1 - beta) / (1 - beta - u ** 2 * (1 + beta))
    )
    return inverse_h / (2 * np.pi * ground_tc)
