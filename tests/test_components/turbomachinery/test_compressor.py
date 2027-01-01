# -*- coding: utf-8

"""Module for testing compressors.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/turbomachinery/test_compressor.py

SPDX-License-Identifier: MIT
"""

from math import isnan
from types import SimpleNamespace

from pytest import approx
from pytest import mark

from tespy.components import Compressor
from tespy.connections import Ref

from .helpers import assert_round_trip_coverage
from .helpers import calc_eta_compression
from .helpers import run_round_trip

ROUNDTRIP_CASES = [
    ("compressor_design", "eta_s", 0.8, "c2", "h", {}),
]


class TestCompressor:

    def test_compressor_efficiency_undefined_without_enthalpy_rise(
            self, compressor_design
        ):
        setup: SimpleNamespace = compressor_design
        setup.instance.set_attr(eta_s=None)
        setup.c2.set_attr(p=Ref(setup.c1, 1, 0), h=Ref(setup.c1, 1, 0))
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.c2.h.val_SI == setup.c1.h.val_SI
        assert isnan(setup.instance.eta_s.val)

    def test_compressor_offdesign_at_design_point(self, compressor_offdesign):
        setup: SimpleNamespace = compressor_offdesign
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        assert setup.instance.eta_s.val == approx(setup.eta_s_design, abs=1e-3)

    def test_compressor_offdesign_eta_s_char_mass_flow(
        self,
        compressor_offdesign
    ):
        setup: SimpleNamespace = compressor_offdesign
        setup.c1.set_attr(v=1.5)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        expr = setup.c1.m.val_SI / setup.c1.m.design
        eta_s = setup.eta_s_design * setup.instance.eta_s_char.char_func.evaluate(
            expr
        )
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_compressor_offdesign_eta_s_char_pressure_ratio(
        self,
        compressor_offdesign
    ):
        setup: SimpleNamespace = compressor_offdesign
        setup.instance.set_attr(eta_s_char={"param": "pr"})
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        expr = (
            setup.c2.p.val_SI * setup.c1.p.design
            / (setup.c2.p.design * setup.c1.p.val_SI)
        )
        eta_s = (
            setup.eta_s_design
            * setup.instance.eta_s_char.char_func.evaluate(expr)
        )
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_compressor_eta_s_one_is_isentropic(self, compressor_design):
        setup: SimpleNamespace = compressor_design
        setup.instance.set_attr(eta_s=1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.instance.eta_s.val == approx(
            calc_eta_compression(setup.c1, setup.c2)
        )
        assert setup.c1.calc_s() == approx(setup.c2.calc_s(), abs=1e-4)


    def test_postprocessing_eta_s(self, compressor_design):
        setup: SimpleNamespace = compressor_design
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
        assert_round_trip_coverage(Compressor, ROUNDTRIP_CASES)
