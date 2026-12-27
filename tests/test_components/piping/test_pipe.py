# -*- coding: utf-8

"""Module for testing pipes.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/piping/test_pipe.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace

import numpy as np
from pytest import approx
from pytest import mark

from tespy.components import Pipe

from .helpers import calc_buried_pipe_resistance
from .helpers import calc_hazen_williams_pressure_drop

# (id, pipe specification, radii of the insulation, conductivity of the ground)
BURIED_CASES = [
    (
        # depth of the pipe centre smaller than the inner diameter
        "shallow",
        {
            "insulation_thickness": 0.001, "insulation_tc": 2.2,
            "environment_media": "moist soil", "pipe_depth": 0.15
        },
        (0.1, 0.101), 2.2
    ),
    (
        # beta = dry soil conductivity / insulation_tc * ln(0.2 / 0.1) = 1
        "beta_unity",
        {
            "insulation_thickness": 0.1, "insulation_tc": 0.5 * np.log(2),
            "environment_media": "dry soil", "pipe_depth": 1
        },
        (0.1, 0.2), 0.5
    ),
]


class TestPipe:

    def test_pipe_surface_heat_loss(self, pipe_surface_design):
        setup: SimpleNamespace = pipe_surface_design
        assert setup.instance.Q_ohc_group_surface.is_set
        assert setup.instance.Q.val == approx(-62683.0, abs=0.1)

    def test_pipe_subsurface_heat_loss(self, pipe_surface_design):
        setup: SimpleNamespace = pipe_surface_design
        setup.instance.set_attr(
            wind_velocity=None, environment_media="moist soil", pipe_depth=5
        )
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.Q_ohc_group_subsurface.is_set
        assert setup.instance.Q.val == approx(-58600.8, abs=0.1)

    def test_pipe_wall_material_defaults_to_steel(self, pipe_surface_design):
        setup: SimpleNamespace = pipe_surface_design
        assert not setup.instance.material.is_set
        setup.instance.set_attr(material="Steel")
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.Q.val == approx(setup.Q_design)

    def test_pipe_wall_conductivity_overrides_material(
            self, pipe_surface_design
        ):
        setup: SimpleNamespace = pipe_surface_design
        setup.instance.set_attr(material="PVC")
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.Q.val > setup.Q_design

        # conductivity of steel
        setup.instance.set_attr(wall_tc=46.5)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.Q.val == approx(setup.Q_design)

    def test_pipe_wall_conductivity_is_settable(self):
        instance = Pipe("pipe")
        assert not instance.wall_tc.result_only
        instance.set_attr(wall_tc=20)
        assert instance.wall_tc.is_set

    def test_pipe_surface_split_of_uniform_layer(self, pipe_heat_loss):
        setup: SimpleNamespace = pipe_heat_loss
        setup.instance.set_attr(
            pipe_thickness=0.05, insulation_thickness=0.05,
            wall_tc=0.23, insulation_tc=0.23,
            environment_media="air", wind_velocity=2
        )
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        Q_split = setup.instance.Q.val

        setup.instance.set_attr(pipe_thickness=0, insulation_thickness=0.1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.Q.val == approx(Q_split)

    @mark.parametrize(
        "specification, radii, ground_tc",
        [case[1:] for case in BURIED_CASES],
        ids=[case[0] for case in BURIED_CASES]
    )
    def test_pipe_subsurface_first_order_formula(
            self, pipe_heat_loss, specification, radii, ground_tc
        ):
        setup: SimpleNamespace = pipe_heat_loss
        setup.instance.set_attr(pipe_thickness=0, **specification)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.instance.Q.val < 0

        resistance = calc_buried_pipe_resistance(
            specification["pipe_depth"], *radii, ground_tc,
            specification["insulation_tc"]
        )
        Q = -setup.instance._calculate_lmtd() * 100 / resistance
        assert setup.instance.Q.val_SI == approx(Q)

    def test_pipe_diameter_from_flow_speed(self, pipe_flow_speed_design):
        setup: SimpleNamespace = pipe_flow_speed_design
        # v = 2, flow_speed = 2 -> area = 1 m2
        assert setup.instance.D.val == approx((4 / np.pi) ** 0.5)

    def test_pipe_volumetric_flow_from_flow_speed(
            self, pipe_flow_speed_design
        ):
        setup: SimpleNamespace = pipe_flow_speed_design
        setup.c1.set_attr(v=None)
        setup.instance.set_attr(D=0.25)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.c1.v.val == approx(2 * np.pi * (0.25 / 2) ** 2)

    @mark.parametrize(
        "c1_specification, c2_specification",
        [
            ({"p": 10, "m": 10}, {}),
            ({"p": 10, "m": -10}, {}),
            ({"p": 10}, {"p": 8}),
            ({"p": 8}, {"p": 10}),
            # starting value on the wrong side of the specified pressure
            ({"p0": 2, "m": 10}, {"p": 10}),
        ],
        ids=[
            "forward_flow", "reverse_flow", "forward_pressure_difference",
            "reverse_pressure_difference", "low_starting_pressure"
        ]
    )
    def test_pipe_hazen_williams_flow_direction(
            self, pipe_hazen_williams, c1_specification, c2_specification
        ):
        setup: SimpleNamespace = pipe_hazen_williams
        setup.c1.set_attr(**c1_specification)
        setup.c2.set_attr(**c2_specification)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        dp = calc_hazen_williams_pressure_drop(
            setup.c1.m.val_SI, (setup.c1.vol.val_SI + setup.c2.vol.val_SI) / 2,
            L=1000, D=0.1, ks_HW=130
        )
        assert setup.c1.p.val_SI - setup.c2.p.val_SI == approx(dp, rel=1e-4)
