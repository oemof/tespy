# -*- coding: utf-8

"""Module for testing turbocompressors.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/turbomachinery/test_turbocompressor.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace

from pytest import approx
from pytest import mark

from tespy.components import TurboCompressor

from .helpers import assert_round_trip_coverage
from .helpers import calc_eta_compression
from .helpers import run_round_trip

ROUNDTRIP_CASES = [
    ("turbocompressor_design", "eta_s", 0.8, "c2", "h", {}),
]


class TestTurboCompressor:

    def test_eta_s_above_one(self, turbocompressor_design):
        setup: SimpleNamespace = turbocompressor_design
        setup.instance.set_attr(eta_s=1.1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        eta_s = calc_eta_compression(setup.c1, setup.c2)
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_turbocompressor_eta_s_one_is_isentropic(
            self,
            turbocompressor_design):
        setup: SimpleNamespace = turbocompressor_design
        setup.instance.set_attr(eta_s=1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.instance.eta_s.val == approx(
            calc_eta_compression(setup.c1, setup.c2)
        )
        assert setup.c1.calc_s() == approx(setup.c2.calc_s(), abs=1e-4)

    def test_offdesign_at_design_point(
        self,
        turbocompressor_offdesign
    ):
        setup: SimpleNamespace = turbocompressor_offdesign
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        assert setup.instance.eta_s.val == approx(setup.eta_s_design, abs=1e-2)

    def test_offdesign_highest_speedline_low_mass_flow(
        self,
        turbocompressor_offdesign
    ):
        setup: SimpleNamespace = turbocompressor_offdesign
        setup.c1.set_attr(v=None, m=setup.c1.m.val * 0.8, T=-30)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        # clipped to the first point of the highest speedline
        z = setup.instance.char_map_eta_s.char_func.z
        assert setup.instance.eta_s.val == approx(
            setup.eta_s_design * z[-1, 0], abs=1e-4
        )

    def test_offdesign_lowest_speedline_high_mass_flow(
        self,
        turbocompressor_offdesign
    ):
        setup: SimpleNamespace = turbocompressor_offdesign
        setup.c1.set_attr(v=None, m=setup.c1.m.val * 0.8, T=175)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        # clipped to the last point of the lowest speedline
        z = setup.instance.char_map_eta_s.char_func.z
        assert setup.instance.eta_s.val == approx(
            setup.eta_s_design * z[0, -1], abs=1e-4
        )

    def test_turbocompressor_igva(self, turbocompressor_offdesign):
        setup: SimpleNamespace = turbocompressor_offdesign
        igva = 10
        setup.instance.set_attr(igva=igva)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        # unchanged inlet state: speedline 1 at nondimensional mass flow 1
        # on the scaled axis
        y = 1 / (1 - igva / 100)
        pr_map = setup.instance.char_map_pr.char_func.evaluate(1, y)
        eta_map = setup.instance.char_map_eta_s.char_func.evaluate(1, y)
        assert setup.instance.pr.val == approx(
            setup.instance.pr.design * pr_map * (1 - igva / 100)
        )
        assert setup.instance.eta_s.val == approx(
            setup.eta_s_design * eta_map * (1 - igva ** 2 / 10000)
        )


    def test_postprocessing_eta_s(self, turbocompressor_design):
        setup: SimpleNamespace = turbocompressor_design
        assert setup.instance.eta_s.val_SI == approx(
            calc_eta_compression(setup.c1, setup.c2)
        )

    @mark.parametrize(
        "design, param, value, conn, attr, unset", ROUNDTRIP_CASES
    )
    def test_round_trip(
        self, design, param, value, conn, attr, unset, request
    ):
        setup: SimpleNamespace = request.getfixturevalue(design)
        run_round_trip(setup, param, value, conn, attr, unset)

    def test_round_trip_covers_all_parameters(self):
        assert_round_trip_coverage(TurboCompressor, ROUNDTRIP_CASES)
