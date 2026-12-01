# -*- coding: utf-8

"""Module for testing components of the piping module.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_piping.py

SPDX-License-Identifier: MIT
"""
import math

import numpy as np
from pytest import approx

from tespy.components import Pipe
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Valve
from tespy.connections import Connection
from tespy.networks import Network
from tespy.tools.characteristics import CharLine


class TestPiping:

    def setup_piping_network(self, instance):
        self.nw = Network()
        self.nw.units.set_defaults(**{
            "pressure": "bar", "temperature": "degC",
            "pressure_difference": "bar"
        })
        self.source = Source('source')
        self.sink = Sink('sink')
        self.c1 = Connection(self.source, 'out1', instance, 'in1')
        self.c2 = Connection(instance, 'out1', self.sink, 'in1')
        self.nw.add_conns(self.c1, self.c2)

    def test_Valve(self):
        """Test component properties of valves."""
        instance = Valve('valve')
        self.setup_piping_network(instance)

        # parameter specification
        self.c1.set_attr(fluid={'CH4': 1}, m=10, p=10, T=120)
        self.c2.set_attr(p=1)

        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.nw.status == 0
        pr = round(self.c2.p.val / self.c1.p.val, 2)
        msg = (
            f'Value of pressure ratio must be {pr}, is {instance.pr.val}.'
        )
        assert pr == round(instance.pr.val, 2), msg

        # dp char
        x = np.array([8, 9, 10, 11, 12])
        y = np.array([5, 8, 9, 9.5, 9.6]) * 1e5
        dp_char = CharLine(x, y)
        instance.set_attr(
            pr=None,
            dp_char={"char_func": dp_char, "is_set": True}
        )
        m = 11
        self.c1.set_attr(m=m)
        self.c2.set_attr(p=None)
        self.nw.solve('design')
        self.nw.assert_convergence()
        self.nw.print_results()
        dp = round(-dp_char.evaluate(m), 0)
        dp_act = round(self.c2.p.val_SI - self.c1.p.val_SI)
        msg = f"The pressure drop at the valve should be {dp} but is {dp_act}."
        assert dp == dp_act, msg

    def test_Valve_Kv_mixture(self):
        instance = Valve('valve')
        self.setup_piping_network(instance)

        # parameter specification
        # mass and volumetric flow 5 at the same time to find temperature that
        # exactly is according to 1000 kg/m3 density
        self.c1.set_attr(fluid={'N2': 0.8, 'O2': 0.2}, p=5, m=5000 / 3600, v=5 / 3600)
        # one bar pressure loss
        self.c2.set_attr(p=4)
        self.nw.solve("design")

        # volumetric flow must then be exactly equal to Kv
        assert np.isnan(instance.Kv.val_SI)

    def test_Valve_Kv(self):
        instance = Valve('valve')
        self.setup_piping_network(instance)

        # parameter specification
        # mass and volumetric flow 5 at the same time to find temperature that
        # exactly is according to 1000 kg/m3 density
        self.c1.set_attr(fluid={'H2O': 1}, p=5, m=5000 / 3600, v=5 / 3600)
        # one bar pressure loss
        self.c2.set_attr(p=4)
        self.nw.solve("design")

        # volumetric flow must then be exactly equal to Kv
        assert approx(self.c1.v.val * 3600) == instance.Kv.val_SI

        # data from online available resource:
        # https://www.samsongroup.com/document/t80003en.pdf
        kv_data = np.array([
            0.09,0.63,1.1,2.1,3.1,4.2,5.2,6.2,7.2,8.2,9.2,10.3,11.3
        ])
        opening_data = np.array([0,5,10,20,30,40,50,60,70,80,90,100,110]) / 100
        Kv_char = {
            "char_func": CharLine(x=opening_data, y=kv_data) , "is_set": True
        }
        # 5 -> 0.4 + (5 - 4.2) / (5.2 - 4.2) * (0.5 - 0.4)
        instance.set_attr(Kv_char=Kv_char, opening="var")
        self.nw.solve("design")
        assert approx(instance.opening.val) == 0.48

    def test_Valve_Kv_analytical(self):
        instance = Valve('valve')
        self.setup_piping_network(instance)

        def analytical_Kv(opening, param):
            return param * opening

        # parameter specification
        # mass and volumetric flow 5 at the same time to find temperature that
        # exactly is according to 1000 kg/m3 density
        self.c1.set_attr(fluid={'H2O': 1}, p=5, m=5000 / 3600, v=5 / 3600)
        # one bar pressure loss
        self.c2.set_attr(p=4)
        instance.set_attr(
            opening="var",
            Kv_analytical={"method": analytical_Kv, "params": [10]}
        )

        self.nw.solve("design")
        assert approx(instance.opening.val_SI) == 0.5

    def test_Pipe(self):
        """Test component properties of pipe."""
        instance = Pipe('pipe')
        self.setup_piping_network(instance)

        # parameter specification
        self.c1.set_attr(fluid={'H2O': 1}, m=10, p=10, T=220)

        instance.set_attr(
            pr=0.99, Tamb=20, L=1000, D=0.2,
            insulation_thickness=0.1 ,insulation_tc=0.035,
            pipe_thickness=0.002, material='Steel',
            environment_media='air', wind_velocity=2,
        )
        self.nw.solve('design')
        self.nw.assert_convergence()
        Q = -62683.0
        msg = (
            f"The Heat loss of surface pipe should be {Q} but is "
            f"{round(instance.Q.val, 1)}."
        )
        assert Q == round(instance.Q.val, 1), msg

        instance.set_attr(
            wind_velocity=None, environment_media='moist soil', pipe_depth=5
            )
        self.nw.solve('design')
        self.nw.assert_convergence()
        Q = -58600.8
        msg = (
            f"The Heat loss of sub surface pipe should be {Q} but is "
            f"{round(instance.Q.val, 1)}."
        )
        assert Q == round(instance.Q.val, 1), msg

    def _surface_pipe(self, **kwargs):
        instance = Pipe("pipe")
        self.setup_piping_network(instance)
        self.c1.set_attr(fluid={"H2O": 1}, m=10, p=10, T=220)
        instance.set_attr(
            pr=0.99, Tamb=20, L=1000, D=0.2, insulation_thickness=0.1,
            insulation_tc=0.035, pipe_thickness=0.002,
            environment_media="air", wind_velocity=2, **kwargs
        )
        self.nw.solve("design")
        self.nw.assert_convergence()
        return instance

    def test_Pipe_wall_material_defaults_to_steel(self):
        """The wall material is an optional element, steel unless set."""
        instance = self._surface_pipe()
        assert instance.Q_ohc_group_surface.is_set
        assert not instance.material.is_set
        assert round(instance.Q.val, 1) == -62683.0

    def test_Pipe_wall_conductivity_overrides_material(self):
        steel = self._surface_pipe(wall_tc=46.5, material="PVC")
        assert round(steel.Q.val, 1) == -62683.0
        pvc = self._surface_pipe(material="PVC")
        assert pvc.Q.val > steel.Q.val

    def test_Pipe_wall_conductivity_is_settable(self):
        instance = Pipe("pipe")
        assert not instance.wall_tc.result_only
        instance.set_attr(wall_tc=20)
        assert instance.wall_tc.is_set

    def test_Pipe_flow_speed(self):
        """Test flow speed specification of pipe."""
        instance = Pipe('pipe')
        self.setup_piping_network(instance)

        # parameter specification
        self.c1.set_attr(fluid={'H2O': 1}, v=2, p=10, T=50)

        # find the diameter corresponding to flow speed of 2 m/s
        instance.set_attr(dp=0.5, Q=0, D="var", flow_speed=2)
        self.nw.solve('design')
        self.nw.assert_convergence()

        # v=2, flow_speed=2 -> area = 1m2 -> D = (4 / pi) ** 0.5
        assert approx(instance.D.val) == (4 / np.pi) ** 0.5

        # find flow volume based on diameter and flow speed
        self.c1.set_attr(v=None)
        instance.set_attr(D=0.25)
        self.nw.solve('design')
        self.nw.assert_convergence()

        # reverse order: v = speed * area
        assert approx(self.c1.v.val) == 2 * np.pi * (0.25 / 2) ** 2

    def test_Pipe_surface_wall_resistance_matches_homogeneous_layer(self):
        """Splitting a uniform wall+insulation layer keeps heat loss unchanged."""
        def solve_surface(pipe_thickness, insulation_thickness):
            instance = Pipe("pipe")
            self.setup_piping_network(instance)
            self.c1.set_attr(fluid={"H2O": 1}, m=10, p=10, T=100)
            instance.set_attr(
                pr=0.99, Tamb=20, L=100, D=0.2,
                pipe_thickness=pipe_thickness,
                insulation_thickness=insulation_thickness,
                wall_tc=0.23, insulation_tc=0.23,
                environment_media="air", wind_velocity=2
            )
            self.nw.solve("design")
            self.nw.assert_convergence()
            return instance.Q.val

        split_q = solve_surface(pipe_thickness=0.05, insulation_thickness=0.05)
        single_q = solve_surface(pipe_thickness=0.0, insulation_thickness=0.10)
        assert approx(split_q, rel=1e-6) == single_q

    def test_Pipe_subsurface_shallow_pipe_uses_outer_radius(self):
        """Shallow buried pipe (H > r_o) loses heat and matches Wallenten 1991."""
        instance = Pipe("pipe")
        self.setup_piping_network(instance)
        self.c1.set_attr(fluid={"H2O": 1}, m=10, p=10, T=100)
        instance.set_attr(
            pr=0.99, Tamb=20, L=100, D=0.2,
            pipe_thickness=0.0, insulation_thickness=0.001,
            insulation_tc=2.2, environment_media="moist soil", pipe_depth=0.15
        )
        self.nw.solve("design")
        self.nw.assert_convergence()
        assert instance.Q.val < 0
        assert self.c2.T.val < self.c1.T.val

        # With insulation_tc == gc, Wallenten first-order matches exact
        # arccosh(H / r_o) for a bare cylinder at depth H = 0.15, r_o = 0.101
        r_o = 0.101
        u = 2 * 0.15 / r_o
        beta = math.log(0.202 / 0.2)
        h_expected = (
            math.log(u) + beta + (1 - beta) / (1 - beta - u ** 2 * (1 + beta))
        )
        r_soil = h_expected / (2 * math.pi * 2.2)
        q_expected = -instance._calculate_lmtd() * 100 / r_soil
        assert approx(instance.Q.val_SI, rel=1e-6) == q_expected

    def test_Pipe_subsurface_beta_unity(self):
        """Subsurface pipe heat loss handles Beta == 1 without ZeroDivisionError."""
        instance = Pipe("pipe")
        self.setup_piping_network(instance)
        self.c1.set_attr(fluid={"H2O": 1}, m=10, p=10, T=100)
        # dry soil gc = 0.5 W/(m*K), d2/d1 = 0.4/0.2 = 2 -> Beta == 1 exactly
        ins_tc = 0.5 * math.log(2.0)
        instance.set_attr(
            pr=0.99, Tamb=20, L=100, D=0.2,
            pipe_thickness=0.0, insulation_thickness=0.1,
            insulation_tc=ins_tc, environment_media="dry soil", pipe_depth=1.0
        )
        self.nw.solve("design")
        self.nw.assert_convergence()
        # At Beta == 1, the dipole correction vanishes: h_1 = ln(2H/r_o) + 1
        r_soil = (math.log(4 * 1.0 / 0.4) + 1.0) / (2 * math.pi * 0.5)
        q_expected = -instance._calculate_lmtd() * 100 / r_soil
        assert approx(instance.Q.val_SI, rel=1e-6) == q_expected
