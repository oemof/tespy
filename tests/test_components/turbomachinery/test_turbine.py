# -*- coding: utf-8

"""Module for testing turbines.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/turbomachinery/test_turbine.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace

from pytest import approx
from pytest import mark

from tespy.components import Turbine

from .helpers import assert_round_trip_coverage
from .helpers import calc_eta_expansion
from .helpers import run_round_trip

ROUNDTRIP_CASES = [
    ("turbine_design", "eta_s", 0.85, "c1", "T", {}),
]


class TestTurbine:

    def test_turbine_eta_s_above_one(self, turbine_design):
        setup: SimpleNamespace = turbine_design
        setup.instance.set_attr(eta_s=1.1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        eta_s = calc_eta_expansion(setup.c1, setup.c2)
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_turbine_eta_s_one_is_isentropic(self, turbine_design):
        setup: SimpleNamespace = turbine_design
        setup.instance.set_attr(eta_s=1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.instance.eta_s.val == approx(calc_eta_expansion(
            setup.c1,
            setup.c2))
        assert setup.c1.calc_s() == approx(setup.c2.calc_s(), abs=1e-4)

    def test_turbine_offdesign_at_design_point(self, turbine_offdesign):
        setup: SimpleNamespace = turbine_offdesign
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        assert setup.instance.eta_s.val == approx(setup.eta_s_design, abs=1e-2)
        assert setup.c1.p.val_SI == approx(setup.c1.p.design, abs=1)

    def test_turbine_offdesign_cone_law(self, turbine_offdesign):
        setup: SimpleNamespace = turbine_offdesign
        setup.c1.set_attr(m=setup.c1.m.val * 0.8)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        c1, c2 = setup.c1, setup.c2
        pr_design = setup.instance.pr.design
        m_cone = (
            c1.m.design * c1.p.val_SI / c1.p.design
            * (
                c1.p.design * c1.vol.design / (c1.p.val_SI * c1.vol.val_SI)
            ) ** 0.5
            * (
                (1 - (c2.p.val_SI / c1.p.val_SI) ** 2) / (1 - pr_design ** 2)
            ) ** 0.5
        )
        assert c1.m.val_SI == approx(m_cone)

    def test_turbine_offdesign_eta_s_char_volumetric_flow(
        self,
        turbine_offdesign
    ):
        setup: SimpleNamespace = turbine_offdesign
        setup.c1.set_attr(m=10)
        setup.instance.set_attr(eta_s_char={"param": "v"})
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        expr = setup.c1.v.val_SI / setup.c1.v.design
        eta_s = setup.eta_s_design * setup.instance.eta_s_char.char_func.evaluate(
            expr
        )
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_turbine_offdesign_eta_s_char_pressure_ratio(
        self,
        turbine_offdesign
    ):
        setup: SimpleNamespace = turbine_offdesign
        setup.c1.set_attr(m=10)
        setup.instance.set_attr(eta_s_char={"param": "pr"})
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        expr = (
            setup.c2.p.val_SI * setup.c1.p.design
            / (setup.c2.p.design * setup.c1.p.val_SI)
        )
        eta_s = setup.eta_s_design * setup.instance.eta_s_char.char_func.evaluate(
            expr
        )
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    @mark.parametrize(
        "T_in, T_out",
        [(600, None), (None, 500)],
        ids=["outlet_guess", "inlet_guess"],
    )
    def test_turbine_supercritical(self, build_network, T_in, T_out):
        setup: SimpleNamespace = build_network(Turbine("turbine"))
        setup.c1.set_attr(fluid={"H2O": 1}, m=1, p=300, T=T_in)
        setup.c2.set_attr(p=250, T=T_out)
        setup.instance.set_attr(eta_s=0.9)
        setup.nw.solve("design")
        setup.nw.assert_convergence()


    def test_postprocessing_eta_s(self, turbine_design):
        setup: SimpleNamespace = turbine_design
        assert setup.instance.eta_s.val_SI == approx(
            calc_eta_expansion(setup.c1, setup.c2)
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
        assert_round_trip_coverage(Turbine, ROUNDTRIP_CASES)
