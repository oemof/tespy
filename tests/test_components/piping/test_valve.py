# -*- coding: utf-8

"""Module for testing valves.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/piping/test_valve.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace

import numpy as np
from pytest import approx
from pytest import mark

from tespy.components import Valve
from tespy.tools.characteristics import CharLine


class TestValve:

    def test_valve_pressure_ratio(self, valve_design):
        setup: SimpleNamespace = valve_design
        assert setup.nw.status == 0
        assert setup.instance.pr.val == approx(
            setup.c2.p.val / setup.c1.p.val
        )

    def test_valve_dp_char(self, valve_design):
        setup: SimpleNamespace = valve_design
        x = np.array([8, 9, 10, 11, 12])
        y = np.array([5, 8, 9, 9.5, 9.6]) * 1e5
        dp_char = CharLine(x, y, y_unit="Pa")
        setup.instance.set_attr(
            pr=None,
            dp_char={"char_func": dp_char, "is_set": True}
        )
        m = 11
        setup.c1.set_attr(m=m)
        setup.c2.set_attr(p=None)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.c1.p.val_SI - setup.c2.p.val_SI == approx(
            dp_char.evaluate(m)
        )

    @mark.filterwarnings("ignore:A block did not converge:FutureWarning")
    def test_valve_Kv_mixture_is_nan(self, build_network):
        setup: SimpleNamespace = build_network(Valve("valve"))
        setup.c1.set_attr(
            fluid={"N2": 0.8, "O2": 0.2}, p=5, m=5000 / 3600, v=5 / 3600
        )
        setup.c2.set_attr(p=4)
        setup.nw.solve("design")
        assert np.isnan(setup.instance.Kv.val_SI)

    @mark.filterwarnings("ignore:A block did not converge:FutureWarning")
    def test_volumetric_flow_in_mixture_property_gap(self, build_network):
        """The condensation of the mixture components makes the volume jump,
        no state has a volumetric flow inside of the gap."""
        setup: SimpleNamespace = build_network(Valve("valve"))
        setup.c1.set_attr(
            fluid={"N2": 0.8, "O2": 0.2}, p=5, m=5000 / 3600, v=5 / 3600
        )
        setup.c2.set_attr(p=4)
        setup.nw.solve("design")
        assert setup.nw.status == 2

    def test_valve_Kv_equals_volumetric_flow(self, valve_kv_design):
        setup: SimpleNamespace = valve_kv_design
        # 1000 kg/m3 at one bar pressure loss
        assert setup.instance.Kv.val_SI == approx(setup.c1.v.val * 3600)

    def test_valve_Kv_char(self, valve_kv_design):
        setup: SimpleNamespace = valve_kv_design
        # data from online available resource:
        # https://www.samsongroup.com/document/t80003en.pdf
        kv_data = np.array([
            0.09, 0.63, 1.1, 2.1, 3.1, 4.2, 5.2, 6.2, 7.2, 8.2, 9.2, 10.3, 11.3
        ])
        opening_data = np.array(
            [0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110]
        ) / 100
        Kv_char = {
            "char_func": CharLine(x=opening_data, y=kv_data), "is_set": True
        }
        setup.instance.set_attr(Kv_char=Kv_char, opening="var")
        setup.nw.solve("design")
        # 5 -> 0.4 + (5 - 4.2) / (5.2 - 4.2) * (0.5 - 0.4)
        assert setup.instance.opening.val == approx(0.48)

    def test_valve_Kv_analytical(self, build_network):
        setup: SimpleNamespace = build_network(Valve("valve"))

        def analytical_Kv(opening, param):
            return param * opening

        setup.c1.set_attr(fluid={"H2O": 1}, p=5, m=5000 / 3600, v=5 / 3600)
        setup.c2.set_attr(p=4)
        setup.instance.set_attr(
            opening="var",
            Kv_analytical={"method": analytical_Kv, "params": [10]}
        )
        setup.nw.solve("design")
        assert setup.instance.opening.val_SI == approx(0.5)
