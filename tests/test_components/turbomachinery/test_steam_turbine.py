# -*- coding: utf-8

"""Module for testing steam turbines.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/turbomachinery/test_steam_turbine.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace

from pytest import approx
from pytest import mark

from tespy.components import Sink
from tespy.components import Source
from tespy.components import SteamTurbine
from tespy.connections import Connection
from tespy.networks import Network
from tespy.tools.fluid_properties import h_mix_pQ

from .helpers import assert_round_trip_coverage
from .helpers import calc_eta_expansion
from .helpers import run_round_trip

ROUNDTRIP_CASES = [
    (
        "steamturbine_design", "eta_s", 0.9, "c2", "h",
        {"eta_s_dry": None, "alpha": None}
    ),
]


class TestSteamTurbine:

    def test_steamturbine_dry_expansion(self, steamturbine_design):
        setup: SimpleNamespace = steamturbine_design
        assert setup.instance.eta_s.val == approx(setup.eta_s_dry, abs=1e-4)

    def test_steamturbine_eta_s_one_is_isentropic(self, steamturbine_design):
        setup: SimpleNamespace = steamturbine_design
        setup.instance.set_attr(eta_s_dry=1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.instance.eta_s.val == approx(calc_eta_expansion(
            setup.c1,
            setup.c2))
        assert setup.c1.calc_s() == approx(setup.c2.calc_s(), abs=1e-4)

    def test_steamturbine_outlet_wet(self, steamturbine_design):
        setup: SimpleNamespace = steamturbine_design
        setup.c2.set_attr(td_dew=None, x=0.9)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.eta_s.val != approx(setup.eta_s_dry, abs=1e-4)

    def test_steamturbine_inlet_and_outlet_wet(self, steamturbine_design):
        setup: SimpleNamespace = steamturbine_design
        setup.c1.set_attr(T=None, x=0.99)
        setup.c2.set_attr(td_dew=None, x=0.9)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.eta_s.val != approx(setup.eta_s_dry, abs=1e-4)

    @mark.parametrize("T", [191.5, 191.55, 192.0])
    def test_steamturbine_outlet_near_saturation(self, build_network, T):
        """Expansion ending marginally wet or marginally superheated must
        converge, see https://github.com/oemof/tespy/pull/1065."""
        setup: SimpleNamespace = build_network(SteamTurbine("turbine"))
        setup.instance.set_attr(eta_s_dry=0.9, alpha=1)
        setup.c1.set_attr(fluid={"H2O": 1}, m=1, p=8.763839, T=T)
        setup.c2.set_attr(p=6.307527)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

    def test_steamturbine_residual_continuous_at_saturation(self, build_network):
        """The residuals of dry and wet expansion must have the same unit and
        sign, otherwise the residual jumps at the saturation line."""
        setup: SimpleNamespace = build_network(SteamTurbine("turbine"))
        setup.instance.set_attr(eta_s_dry=0.9, alpha=1)
        setup.c1.set_attr(fluid={"H2O": 1}, m=1, p=12, T=200)
        setup.c2.set_attr(p=8)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        h_sat = h_mix_pQ(setup.c2.p.val_SI, 1, setup.c2.fluid_data)
        residuals = []
        for offset in [-1, 1]:
            setup.c2.h._val_SI = h_sat + offset
            residuals.append(setup.instance.eta_s_wet_func())

        assert residuals[0] == approx(residuals[1], abs=2e-3)

    @mark.parametrize("line_search", ["always", "stagnation", "off"])
    def test_steamturbines_in_series_wet_expansion(self, line_search):
        """The solver must not stop at the saturation line."""
        nw = Network(iterinfo=False)
        nw.units.set_defaults(pressure="bar", temperature="degC")
        t1 = SteamTurbine("turbine 1")
        t2 = SteamTurbine("turbine 2")
        c1 = Connection(Source("source"), "out1", t1, "in1", label="c1")
        c2 = Connection(t1, "out1", t2, "in1", label="c2")
        c3 = Connection(t2, "out1", Sink("sink"), "in1", label="c3")
        nw.add_conns(c1, c2, c3)
        t1.set_attr(eta_s_dry=0.9, alpha=1)
        t2.set_attr(eta_s_dry=0.9, alpha=1)
        c1.set_attr(fluid={"H2O": 1}, m=1, p=12, T=200)
        c2.set_attr(p=8)
        c3.set_attr(p=6)
        nw.solve("design", line_search=line_search)
        nw.assert_convergence()

        assert t1.eta_s_wet_func() == approx(0, abs=1e-6)
        assert t2.eta_s_wet_func() == approx(0, abs=1e-6)
        assert t1.eta_s.val_SI == approx(0.8986, abs=1e-4)
        assert c2.x.val_SI == approx(0.98859, abs=1e-5)

    @mark.parametrize("outlet_pressure", [250, 1])
    def test_steamturbine_reports_unsupported_saturation_pressure(
            self, build_network, caplog, outlet_pressure):
        setup = build_network(SteamTurbine("turbine"))
        setup.c1.set_attr(fluid={"H2O": 1}, m=1, p=300, T=600)
        setup.c2.set_attr(p=outlet_pressure)
        setup.instance.set_attr(eta_s_dry=0.9, alpha=1)

        setup.nw.solve("design", skip_fallbacks=False)

        assert not setup.nw.converged
        assert "SteamTurbine 'turbine' cannot apply the Baumann wet-expansion" in caplog.text
        assert "Set eta_s directly" in caplog.text

        setup.instance.set_attr(eta_s_dry=None, alpha=None, eta_s=0.9)
        setup.nw.solve("design", init_previous=False)
        setup.nw.assert_convergence()

    def test_steamturbine_supercritical_inlet_dry_expansion(self, build_network):
        setup = build_network(SteamTurbine("turbine"))
        setup.c1.set_attr(fluid={"H2O": 1}, m=1, p=300, T=600)
        setup.c2.set_attr(p=50)
        setup.instance.set_attr(eta_s_dry=0.9, alpha=1)

        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.instance.eta_s.val_SI == approx(0.9)

    def test_postprocessing_eta_s(self, steamturbine_design):
        setup: SimpleNamespace = steamturbine_design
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
        assert_round_trip_coverage(SteamTurbine, ROUNDTRIP_CASES)
