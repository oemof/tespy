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

from tespy.components import SteamTurbine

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
