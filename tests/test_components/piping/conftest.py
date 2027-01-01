# -*- coding: utf-8

"""Module for testing components of the piping module.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/piping/conftest.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace
from typing import Callable

from pytest import fixture

from tespy.components import Pipe
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Valve
from tespy.components.component import Component
from tespy.connections import Connection
from tespy.networks import Network


@fixture
def build_network() -> Callable[[Component], SimpleNamespace]:
    def _build(instance: Component) -> SimpleNamespace:
        nw: Network = Network()
        nw.units.set_defaults(
            **{
                "pressure": "bar",
                "pressure_difference": "bar",
                "temperature": "degC",
            }
        )
        source: Source = Source("source")
        sink: Sink = Sink("sink")
        c1: Connection = Connection(source, "out1", instance, "in1")
        c2: Connection = Connection(instance, "out1", sink, "in1")
        nw.add_conns(c1, c2)
        return SimpleNamespace(
            nw=nw, source=source, sink=sink, c1=c1, c2=c2, instance=instance
        )

    return _build


@fixture
def valve_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Valve("valve"))
    setup.c1.set_attr(fluid={"CH4": 1}, m=10, p=10, T=120)
    setup.c2.set_attr(p=1)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    return setup


@fixture
def valve_kv_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Valve("valve"))
    # mass flow in t/h equal to the volumetric flow in m3/h fixes the
    # temperature to a density of exactly 1000 kg/m3
    setup.c1.set_attr(fluid={"H2O": 1}, p=5, m=5000 / 3600, v=5 / 3600)
    # one bar pressure loss
    setup.c2.set_attr(p=4)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    return setup


@fixture
def pipe_surface_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Pipe("pipe"))
    setup.c1.set_attr(fluid={"H2O": 1}, m=10, p=10, T=220)
    setup.instance.set_attr(
        pr=0.99, Tamb=20, L=1000, D=0.2,
        insulation_thickness=0.1, insulation_tc=0.035, pipe_thickness=0.002,
        environment_media="air", wind_velocity=2
    )
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    setup.Q_design = setup.instance.Q.val
    return setup


@fixture
def pipe_heat_loss(build_network) -> SimpleNamespace:
    """Unsolved pipe, the tests specify the insulation and the environment."""
    setup: SimpleNamespace = build_network(Pipe("pipe"))
    setup.c1.set_attr(fluid={"H2O": 1}, m=10, p=10, T=100)
    setup.instance.set_attr(pr=0.99, Tamb=20, L=100, D=0.2)
    return setup


@fixture
def pipe_flow_speed_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Pipe("pipe"))
    setup.c1.set_attr(fluid={"H2O": 1}, v=2, p=10, T=50)
    setup.instance.set_attr(dp=0.5, Q=0, D="var", flow_speed=2)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    return setup


@fixture
def pipe_hazen_williams(build_network) -> SimpleNamespace:
    """Unsolved adiabatic pipe, the tests specify two of p_in, p_out and m."""
    setup: SimpleNamespace = build_network(Pipe("pipe"))
    setup.c1.set_attr(fluid={"H2O": 1}, T=20)
    setup.instance.set_attr(Q=0, L=1000, D=0.1, ks_HW=130)
    return setup
