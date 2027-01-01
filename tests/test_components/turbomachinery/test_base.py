# -*- coding: utf-8

"""Module for testing the base class of turbomachinery components.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/turbomachinery/test_base.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace

from pytest import approx
from pytest import mark

from tespy.components.turbomachinery.base import Turbomachine

from .helpers import assert_round_trip_coverage
from .helpers import calc_dp
from .helpers import calc_P
from .helpers import calc_pr
from .helpers import run_round_trip

ROUNDTRIP_CASES = [
    ("turbomachine_design", "pr", 3, "c2", "p", {}),
    ("turbomachine_design", "P", 1e6, "c2", "h", {}),
    ("turbomachine_design", "dp", -3, "c2", "p", {}),
]


class TestTurbomachine:

    def test_turbomachine_pressure_ratio_specified(self, turbomachine_design):
        setup: SimpleNamespace = turbomachine_design
        setup.c2.set_attr(p=None)
        setup.instance.set_attr(pr=5)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.c2.p.val_SI / setup.c1.p.val_SI == approx(5)

    def test_turbomachine_power_specified(self, turbomachine_design):
        setup: SimpleNamespace = turbomachine_design
        setup.c2.set_attr(p=None, h=None)
        setup.instance.set_attr(pr=5, P=1e5)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        power = setup.c1.m.val_SI * (setup.c2.h.val_SI - setup.c1.h.val_SI)
        assert power == approx(1e5)

    @mark.parametrize(
        "design",
        [
            "turbomachine_design",
            "compressor_design",
            "turbocompressor_design",
            "pump_design",
            "turbine_design",
            "steamturbine_design",
        ],
    )
    def test_postprocessing(self, design, request):
        setup: SimpleNamespace = request.getfixturevalue(design)
        assert setup.instance.P.val_SI == approx(calc_P(setup.c1, setup.c2))
        assert setup.instance.pr.val_SI == approx(calc_pr(setup.c1, setup.c2))
        assert setup.instance.dp.val_SI == approx(calc_dp(setup.c1, setup.c2))

    @mark.parametrize(
        "design, param, value, conn, attr, unset", ROUNDTRIP_CASES
    )
    def test_round_trip(
        self, design, param, value, conn, attr, unset, request
    ):
        setup: SimpleNamespace = request.getfixturevalue(design)
        run_round_trip(setup, param, value, conn, attr, unset)

    def test_round_trip_covers_all_parameters(self):
        assert_round_trip_coverage(Turbomachine, ROUNDTRIP_CASES)
