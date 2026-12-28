# -*- coding: utf-8

"""Module for testing pumps.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/turbomachinery/test_pump.py

SPDX-License-Identifier: MIT
"""

from math import isnan
from types import SimpleNamespace

from pytest import approx
from pytest import mark

from tespy.components import Pump
from tespy.connections import Ref

from .helpers import assert_round_trip_coverage
from .helpers import calc_eta_compression
from .helpers import calc_eta_pump
from .helpers import calc_head
from .helpers import run_round_trip

ROUNDTRIP_CASES = [
    ("pump_design", "eta_s", 0.8, "c2", "h", {}),
    ("pump_design", "eta", 0.7, "c2", "h", {"eta_s": None}),
    ("pump_design", "head", 20, "c2", "p", {}),
]


class TestPump:

    def test_pump_eta_s_one_is_isentropic(self, pump_design):
        setup: SimpleNamespace = pump_design
        setup.instance.set_attr(eta_s=1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.instance.eta_s.val == approx(
            calc_eta_compression(setup.c1, setup.c2)
        )
        assert setup.c1.calc_s() == approx(setup.c2.calc_s(), abs=1e-4)

    def test_pump_offdesign_at_design_point(self, pump_offdesign):
        setup: SimpleNamespace = pump_offdesign
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        # v = 1 m3/s
        assert setup.c2.p.val - setup.c1.p.val == approx(6.5)

    def test_pump_offdesign_partload(self, pump_offdesign):
        setup: SimpleNamespace = pump_offdesign
        setup.c1.set_attr(v=0.9)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        # halfway between 0.8 m3/s and 1 m3/s
        assert setup.c2.p.val - setup.c1.p.val == approx(7.75)

        expr = setup.c1.v.val_SI / setup.c1.v.design
        eta_s = (
            setup.eta_s_design
            * setup.instance.eta_s_char.char_func.evaluate(expr)
        )
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_pump_flow_char_lower_boundary(self, pump_flow_char_design):
        setup: SimpleNamespace = pump_flow_char_design
        setup.c1.set_attr(m=0, v=None)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.c2.p.val - setup.c1.p.val == approx(14)

    def test_pump_flow_char_upper_boundary(self, pump_flow_char_design):
        setup: SimpleNamespace = pump_flow_char_design
        setup.c1.set_attr(v=1.5, m=None)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.c2.p.val - setup.c1.p.val == approx(0, abs=1e-6)

    def test_pump_efficiency_undefined_without_enthalpy_rise(
            self, pump_design
        ):
        setup: SimpleNamespace = pump_design
        setup.instance.set_attr(eta_s=None)
        setup.c2.set_attr(p=Ref(setup.c1, 1, 0), h=Ref(setup.c1, 1, 0))
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.c2.h.val_SI == setup.c1.h.val_SI
        assert isnan(setup.instance.eta.val)
        assert isnan(setup.instance.eta_s.val)

    def test_pump_specified_efficiency_without_enthalpy_rise(
            self, pump_flow_char_design
        ):
        setup: SimpleNamespace = pump_flow_char_design
        setup.c1.set_attr(v=1.5, m=None)
        setup.nw.solve("design")
        # the enthalpy rise of the solution is numerical noise around zero
        setup.c2.h.val_SI = setup.c1.h.val_SI

        _, specifications_matched = setup.instance.calc_results(setup.nw.units)
        assert specifications_matched
        assert setup.instance.eta_s.val == 0.8
        assert isnan(setup.instance.eta.val)

        setup.c1.set_attr(v=1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.eta_s.val == approx(
            calc_eta_compression(setup.c1, setup.c2)
        )

    def test_pump_maps_design_frequency(self, pump_maps):
        setup: SimpleNamespace = pump_maps
        assert setup.instance.eta.val == approx(0.45)
        assert setup.instance.head.val == approx(3.023)

    def test_pump_maps_characteristics_in_use(self, pump_maps):
        setup: SimpleNamespace = pump_maps
        assert setup.instance.characteristics_in_use() == [
            "eta_flow_map", "head_flow_map"
        ]
        frequency, flow = setup.instance.get_char_inputs("head_flow_map")
        assert frequency == approx(1500 / 60)
        assert flow == approx(setup.c1.m.val_SI * setup.c1.calc_vol())

    def test_pump_maps_flow_from_head(self, pump_maps):
        setup: SimpleNamespace = pump_maps
        setup.c1.set_attr(v=None)
        setup.instance.set_attr(head=2.5)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.c1.v.val == approx(1.017723)

    def test_pump_maps_variable_frequency(self, pump_maps):
        setup: SimpleNamespace = pump_maps
        setup.c1.set_attr(v=2)
        setup.instance.set_attr(head=2.5, frequency="var")
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.frequency.val == approx(26.07, rel=1e-3)

    def test_pump_eta(self, pump_eta):
        setup: SimpleNamespace = pump_eta
        eta = (
            setup.c1.vol.val_SI * (setup.c2.p.val_SI - setup.c1.p.val_SI)
            / (setup.c2.h.val_SI - setup.c1.h.val_SI)
        )
        assert setup.instance.eta.val == approx(eta)

    def test_pump_postprocessing(self, pump_design):
        setup: SimpleNamespace = pump_design
        assert setup.instance.eta.val_SI == approx(
            calc_eta_pump(setup.c1, setup.c2)
        )
        assert setup.instance.head.val_SI == approx(
            calc_head(setup.c1, setup.c2)
        )


    def test_postprocessing_eta_s(self, pump_design):
        setup: SimpleNamespace = pump_design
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
        assert_round_trip_coverage(Pump, ROUNDTRIP_CASES)
