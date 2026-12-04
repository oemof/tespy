# -*- coding: utf-8

"""Module for testing components of type turbomachinery.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/turbomachinery/conftest.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace
from typing import Callable

import numpy as np
from pytest import fixture

from tespy.components import Compressor
from tespy.components import Pump
from tespy.components import Sink
from tespy.components import Source
from tespy.components import SteamTurbine
from tespy.components import Turbine
from tespy.components import TurboCompressor
from tespy.components.component import Component
from tespy.components.turbomachinery.base import Turbomachine
from tespy.connections import Connection
from tespy.networks import Network
from tespy.tools.characteristics import CharLine
from tespy.tools.characteristics import CharMap

from .helpers import calc_eta_compression
from .helpers import calc_eta_expansion


@fixture
def build_network() -> Callable[[Component], SimpleNamespace]:
    def _build(instance: Component) -> SimpleNamespace:
        nw: Network = Network()
        nw.units.set_defaults(
            **{
                "pressure": "bar",
                "pressure_difference": "bar",
                "temperature": "degC",
                "volumetric_flow": "m3/s",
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
def turbocompressor_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(TurboCompressor("compressor"))
    setup.c1.set_attr(fluid={"N2": 1}, v=1, p=1, T=5)
    setup.c2.set_attr(p=6)
    setup.instance.set_attr(eta_s=0.8)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    setup.design_state = setup.nw.save()
    setup.eta_s_design = calc_eta_compression(setup.c1, setup.c2)
    return setup


@fixture
def turbocompressor_offdesign(turbocompressor_design) -> SimpleNamespace:
    setup: SimpleNamespace = turbocompressor_design
    setup.c2.set_attr(p=None)
    setup.instance.set_attr(
        char_map_pr={"is_set": True},
        char_map_eta_s={"is_set": True},
        eta_s=None,
        igva=0,
    )
    return setup


@fixture
def compressor_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Compressor("compressor"))
    setup.c1.set_attr(fluid={"N2": 1}, v=1, p=1, T=5)
    setup.c2.set_attr(p=6)
    setup.instance.set_attr(eta_s=0.8, design=["eta_s"])
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    setup.design_state = setup.nw.save()
    setup.eta_s_design = calc_eta_compression(setup.c1, setup.c2)
    return setup


@fixture
def compressor_offdesign(compressor_design) -> SimpleNamespace:
    setup: SimpleNamespace = compressor_design
    setup.instance.set_attr(
        eta_s_char={"is_set": True, "param": "m"}
    )
    return setup


@fixture
def pump_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Pump("pump"))
    setup.c1.set_attr(fluid={"INCOMP::DowQ": 1}, v=1, p=5, T=50)
    setup.c2.set_attr(p=7)
    setup.instance.set_attr(eta_s=0.8)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    setup.design_state = setup.nw.save()
    setup.eta_s_design = calc_eta_compression(setup.c1, setup.c2)
    return setup


@fixture
def pump_offdesign(pump_design) -> SimpleNamespace:
    setup: SimpleNamespace = pump_design
    setup.c2.set_attr(p=None)
    # pressure rise vs. volumetric flow
    x = [0, 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4]
    y = [14, 13.5, 12.5, 11, 9, 6.5, 3.5, 0]
    setup.instance.set_attr(
        flow_char={"char_func": CharLine(x, y, y_unit="bar"), "is_set": True},
        eta_s=None,
        eta_s_char={"is_set": True},
    )
    return setup


@fixture
def pump_flow_char_design(pump_design) -> SimpleNamespace:
    setup: SimpleNamespace = pump_design
    setup.c2.set_attr(p=None)
    # pressure rise vs. volumetric flow
    x = [0, 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4]
    y = [14, 13.5, 12.5, 11, 9, 6.5, 3.5, 0]
    setup.instance.set_attr(
        flow_char={"char_func": CharLine(x, y, y_unit="bar"), "is_set": True}
    )
    return setup


@fixture
def pump_maps(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Pump("pump"))
    setup.c1.set_attr(fluid={"INCOMP::Water": 1}, v=0.715, p=5, T=50)

    frequencies = np.array([1500, 1750, 2000, 2250]) / 60  # SI units!
    flows = np.array([
        [0.   , 0.715, 1.431],  # corresponds to 1500
        [0.   , 1.141, 2.284],  # corresponds to 1750...
        [0.   , 1.568, 3.137],
        [0.   , 1.995, 3.772]
    ])
    head = np.array([
        [ 3.229,  3.023,  1.786],
        [ 8.239,  7.712,  4.559],
        [15.554, 14.558,  8.602],
        [20.   , 20.   , 12.431]
    ])
    efficiency = np.array([
        [0. , 0.45, 0.4 ],
        [0. , 0.5 , 0.45],
        [0. , 0.52, 0.5 ],
        [0. , 0.5 , 0.45]
    ])
    pump_H_map = CharMap(x=frequencies, y=flows, z=head)
    pump_eta_map = CharMap(x=frequencies, y=flows, z=efficiency)

    setup.instance.set_attr(
        head_flow_map={"char_func": pump_H_map, "is_set": True},
        eta_flow_map={"char_func": pump_eta_map, "is_set": True},
        frequency=1500 / 60
    )
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    return setup


@fixture
def pump_eta(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Pump("pump"))
    setup.c1.set_attr(fluid={"INCOMP::LiBr[0.05]|mass": 1}, v=1, p=5, T=50)
    setup.c2.set_attr(p=7)
    setup.instance.set_attr(eta=0.75)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    return setup


@fixture
def turbine_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Turbine("turbine"))
    fl = {"N2": 0.7556, "O2": 0.2315, "Ar": 0.0129}
    setup.c1.set_attr(fluid=fl, m=15, p=10)
    setup.c2.set_attr(p=1, T=25)
    setup.instance.set_attr(eta_s=0.85)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    setup.design_state = setup.nw.save()
    setup.eta_s_design = calc_eta_expansion(setup.c1, setup.c2)
    return setup


@fixture
def turbine_offdesign(turbine_design) -> SimpleNamespace:
    setup: SimpleNamespace = turbine_design
    # inlet pressure from cone law, eta_s from characteristic
    setup.c1.set_attr(p=None)
    setup.instance.set_attr(
        eta_s=None,
        cone=True,
        eta_s_char={"is_set": True, "param": "m"}
    )
    return setup


@fixture
def steamturbine_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(SteamTurbine("turbine"))
    # start in gas, end in gas
    setup.c1.set_attr(fluid={"H2O": 1}, m=15, p=100, T=500)
    setup.c2.set_attr(td_dew=0.5)
    setup.eta_s_dry = 0.9
    setup.instance.set_attr(eta_s_dry=setup.eta_s_dry, alpha=1)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    return setup


@fixture
def turbomachine_design(build_network) -> SimpleNamespace:
    setup: SimpleNamespace = build_network(Turbomachine("turbomachine"))
    fl = {"N2": 0.7556, "O2": 0.2315, "Ar": 0.0129}
    setup.c1.set_attr(fluid=fl, m=10, p=1, h=1e5)
    setup.c2.set_attr(p=3, h=2e5)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    return setup
