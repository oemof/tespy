# -*- coding: utf-8

"""Module for testing components of type turbomachinery.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_turbomachinery.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace
from typing import Callable

import numpy as np
from pytest import approx
from pytest import fixture
from pytest import mark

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
from tespy.tools.characteristics import load_default_char as ldc
from tespy.tools.fluid_properties import isentropic


def calc_eta_compression(c1: Connection, c2: Connection) -> float:
    h_s: float = isentropic(
        c1.p.val_SI,
        c1.h.val_SI,
        c2.p.val_SI,
        c1.fluid_data,
        c1.mixing_rule
    )
    return (h_s - c1.h.val_SI) / (c2.h.val_SI - c1.h.val_SI)


def calc_eta_expansion(c1: Connection, c2: Connection) -> float:
    h_s: float = isentropic(
        c1.p.val_SI,
        c1.h.val_SI,
        c2.p.val_SI,
        c1.fluid_data,
        c1.mixing_rule
    )
    return  (c2.h.val_SI - c1.h.val_SI) / (h_s - c1.h.val_SI)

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
        return SimpleNamespace(nw=nw, source=source, sink=sink, c1=c1, c2=c2,
                               instance=instance
                               )

    return _build


@fixture
def turbocompressor_design(build_network) -> SimpleNamespace:
    net: SimpleNamespace = build_network(TurboCompressor("compressor"))
    net.c1.set_attr(fluid={"N2": 1}, v=1, p=1, T=5)
    net.c2.set_attr(p=6)
    net.instance.set_attr(eta_s=0.8)
    net.nw.solve("design")
    net.nw.assert_convergence()
    net.design_state = net.nw.save()
    net.eta_s_design = calc_eta_compression(net.c1, net.c2)
    return net

@fixture
def turbocompressor_offdesign(turbocompressor_design) -> SimpleNamespace:
    net: SimpleNamespace = turbocompressor_design
    net.c2.set_attr(p=None)
    net.instance.set_attr(
        char_map_pr={
            "char_func": ldc(
                "TurboCompressor", "char_map_pr", "DEFAULT", CharMap
            ),
            "is_set": True,
        },
        char_map_eta_s={
            "char_func": ldc(
                "TurboCompressor", "char_map_eta_s", "DEFAULT", CharMap
            ),
            "is_set": True,
        },
        eta_s=None,
        igva=0,
    )
    return net


@fixture
def compressor_design(build_network) -> SimpleNamespace:
    net: SimpleNamespace = build_network(Compressor("compressor"))
    net.c1.set_attr(fluid={"N2": 1}, v=1, p=1, T=5)
    net.c2.set_attr(p=6)
    net.instance.set_attr(eta_s=0.8, design=["eta_s"])
    net.nw.solve("design")
    net.nw.assert_convergence()
    net.design_state = net.nw.save()
    net.eta_s_design = calc_eta_compression(net.c1, net.c2)
    return net


@fixture
def compressor_offdesign(compressor_design) -> SimpleNamespace:
    net: SimpleNamespace = compressor_design
    net.instance.set_attr(
        eta_s_char={
            "char_func": ldc("Compressor", "eta_s_char", "DEFAULT", CharLine),
            "is_set": True,
            "param": "m",
        }
    )
    return net


@fixture
def pump_design(build_network) -> SimpleNamespace:
    net: SimpleNamespace = build_network(Pump("pump"))
    net.c1.set_attr(fluid={"INCOMP::DowQ": 1}, v=1, p=5, T=50)
    net.c2.set_attr(p=7)
    net.instance.set_attr(eta_s=0.8)
    net.nw.solve("design")
    net.nw.assert_convergence()
    net.design_state = net.nw.save()
    net.eta_s_design = calc_eta_compression(net.c1, net.c2)
    return net


@fixture
def pump_offdesign(pump_design) -> SimpleNamespace:
    net: SimpleNamespace = pump_design
    net.c2.set_attr(p=None)
    # pressure rise vs. volumetric flow
    x = [0, 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4]
    y = np.array([14, 13.5, 12.5, 11, 9, 6.5, 3.5, 0]) * 1e5
    net.instance.set_attr(
        flow_char={"char_func": CharLine(x, y), "is_set": True},
        eta_s=None,
        eta_s_char={
            "char_func": ldc("Pump", "eta_s_char", "DEFAULT", CharLine),
            "is_set": True,
        },
    )
    return net


@fixture
def pump_flow_char_design(pump_offdesign) -> SimpleNamespace:
    net: SimpleNamespace = pump_offdesign
    net.instance.eta_s_char.is_set = False
    net.instance.set_attr(eta_s=0.8)
    return net


@fixture
def pump_maps(build_network) -> SimpleNamespace:
    net: SimpleNamespace = build_network(Pump("pump"))
    net.c1.set_attr(fluid={"INCOMP::Water": 1}, v=0.715, p=5, T=50)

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

    net.instance.set_attr(
        head_flow_map={"char_func": pump_H_map, "is_set": True},
        eta_flow_map={"char_func": pump_eta_map, "is_set": True},
        frequency=1500 / 60
    )
    net.nw.solve("design")
    net.nw.assert_convergence()
    return net


@fixture
def pump_eta(build_network) -> SimpleNamespace:
    net: SimpleNamespace = build_network(Pump("pump"))
    net.c1.set_attr(fluid={"INCOMP::LiBr[0.05]|mass": 1}, v=1, p=5, T=50)
    net.c2.set_attr(p=7)
    net.instance.set_attr(eta=0.75)
    net.nw.solve("design")
    net.nw.assert_convergence()
    return net


@fixture
def turbine_design(build_network) -> SimpleNamespace:
    net: SimpleNamespace = build_network(Turbine("turbine"))
    fl = {"N2": 0.7556, "O2": 0.2315, "Ar": 0.0129}
    net.c1.set_attr(fluid=fl, m=15, p=10)
    net.c2.set_attr(p=1, T=25)
    net.instance.set_attr(eta_s=0.85)
    net.nw.solve("design")
    net.nw.assert_convergence()
    net.design_state = net.nw.save()
    # inverse for expansion
    net.eta_s_design = calc_eta_expansion(net.c1, net.c2)
    return net


@fixture
def turbine_offdesign(turbine_design) -> SimpleNamespace:
    net: SimpleNamespace = turbine_design
    # inlet pressure from cone law, eta_s from characteristic
    net.c1.set_attr(p=None)
    net.instance.cone.is_set = True
    net.instance.eta_s_char.is_set = True
    net.instance.eta_s.is_set = False
    return net


@fixture
def steamturbine_design(build_network) -> SimpleNamespace:
    net: SimpleNamespace = build_network(SteamTurbine("turbine"))
    # start in gas, end in gas
    net.c1.set_attr(fluid={"H2O": 1}, m=15, p=100, T=500)
    net.c2.set_attr(td_dew=0.5)
    net.eta_s_dry = 0.9
    net.instance.set_attr(eta_s_dry=net.eta_s_dry, alpha=1)
    net.nw.solve("design")
    net.nw.assert_convergence()
    return net


@fixture
def turbomachine_design(build_network) -> SimpleNamespace:
    net: SimpleNamespace = build_network(Turbomachine("turbomachine"))
    fl = {"N2": 0.7556, "O2": 0.2315, "Ar": 0.0129}
    net.c1.set_attr(fluid=fl, m=10, p=1, h=1e5)
    net.c2.set_attr(p=3, h=2e5)
    net.nw.solve("design")
    net.nw.assert_convergence()
    return net


class TestTurbomachinery:

    def test_eta_s_design(self, turbocompressor_design):
        net: SimpleNamespace = turbocompressor_design
        assert net.nw.status == 0
        assert net.instance.eta_s.val == approx(net.eta_s_design, abs=1e-3)

    def test_eta_s_above_one(self, turbocompressor_design):
        net: SimpleNamespace = turbocompressor_design
        net.instance.set_attr(eta_s=1.1)
        net.nw.solve("design")
        net.nw.assert_convergence()

        eta_s = calc_eta_compression(net.c1, net.c2)
        assert net.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_offdesign_at_design_point(
        self,
        turbocompressor_offdesign
    ):
        net: SimpleNamespace = turbocompressor_offdesign
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        assert net.instance.eta_s.val == approx(net.eta_s_design, abs=1e-2)

    def test_offdesign_highest_speedline_low_mass_flow(
        self,
        turbocompressor_offdesign
    ):
        net: SimpleNamespace = turbocompressor_offdesign
        net.c1.set_attr(v=None, m=net.c1.m.val * 0.8, T=-30)
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        z = net.instance.char_map_eta_s.char_func.z
        assert net.instance.eta_s.val == approx(net.eta_s_design * z[6, 0],
                                                abs=1e-4
                                                )

    def test_offdesign_lowest_speedline_high_mass_flow(
        self,
        turbocompressor_offdesign
    ):
        net: SimpleNamespace = turbocompressor_offdesign
        net.c1.set_attr(v=None, m=net.c1.m.val * 0.8, T=175)
        net.nw.solve("offdesign", design_path=net.design_state,
                     init_path=net.design_state
                     )
        net.nw.assert_convergence()
        z = net.instance.char_map_eta_s.char_func.z
        assert net.instance.eta_s.val == approx(net.eta_s_design * z[0, 9],
                                                abs=1e-4
                                                )

    def test_compressor_eta_s_design(self, compressor_design):
        net: SimpleNamespace = compressor_design
        assert net.nw.status == 0
        assert net.instance.eta_s.val == approx(net.eta_s_design, abs=1e-3)

    def test_compressor_offdesign_at_design_point(self, compressor_offdesign):
        net: SimpleNamespace = compressor_offdesign
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        assert net.instance.eta_s.val == approx(net.eta_s_design, abs=1e-3)

    def test_compressor_offdesign_eta_s_char_mass_flow(
        self,
        compressor_offdesign
    ):
        net: SimpleNamespace = compressor_offdesign
        net.c1.set_attr(v=1.5)
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        expr = net.c1.m.val_SI / net.c1.m.design
        eta_s = net.eta_s_design * net.instance.eta_s_char.char_func.evaluate(
            expr
        )
        assert net.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_compressor_offdesign_eta_s_char_pressure_ratio(
        self,
        compressor_offdesign
    ):
        net: SimpleNamespace = compressor_offdesign
        net.instance.eta_s_char.set_attr(param="pr")
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        expr = (
            net.c2.p.val_SI * net.c1.p.design
            / (net.c2.p.design * net.c1.p.val_SI)
        )
        eta_s = net.eta_s_design * net.instance.eta_s_char.char_func.evaluate(
            expr
        )
        assert net.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_pump_eta_s_design(self, pump_design):
        net: SimpleNamespace = pump_design
        assert net.nw.status == 0
        assert net.instance.eta_s.val == approx(net.eta_s_design, abs=1e-3)

    def test_pump_eta_s_one_is_isentropic(self, pump_design):
        net: SimpleNamespace = pump_design
        net.instance.set_attr(eta_s=1)
        net.nw.solve("design")
        net.nw.assert_convergence()

        assert net.instance.eta_s.val == approx(calc_eta_compression(net.c1, net.c2))
        assert net.c1.calc_s() == approx(net.c2.calc_s(), abs=1e-4)

    def test_pump_offdesign_at_design_point(self, pump_offdesign):
        net: SimpleNamespace = pump_offdesign
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        dp = net.c2.p.val_SI - net.c1.p.val_SI
        assert dp == approx(650000.0, abs=1)

    def test_pump_offdesign_partload(self, pump_offdesign):
        net: SimpleNamespace = pump_offdesign
        net.c1.set_attr(v=0.9)
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        dp = net.c2.p.val_SI - net.c1.p.val_SI
        assert dp == approx(775000.0, abs=1)

        expr = net.c1.v.val_SI / net.c1.v.design
        eta_s = net.eta_s_design * net.instance.eta_s_char.char_func.evaluate(
            expr
        )
        assert net.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_pump_flow_char_lower_boundary(self, pump_flow_char_design):
        net: SimpleNamespace = pump_flow_char_design
        net.c1.set_attr(m=0, v=None)
        net.nw.solve("design")
        net.nw.assert_convergence()
        dp = net.c2.p.val_SI - net.c1.p.val_SI
        assert dp == approx(14e5, abs=1)

    def test_pump_flow_char_upper_boundary(self, pump_flow_char_design):
        net: SimpleNamespace = pump_flow_char_design
        net.c1.set_attr(v=1.5, m=None)
        net.nw.solve("design")
        net.nw.assert_convergence()
        dp = net.c2.p.val_SI - net.c1.p.val_SI
        assert dp == approx(0, abs=1)

    def test_pump_maps_design_frequency(self, pump_maps):
        net: SimpleNamespace = pump_maps
        assert net.instance.eta.val == approx(0.45)
        assert net.instance.head.val == approx(3.023)

    def test_pump_maps_characteristics_in_use(self, pump_maps):
        net: SimpleNamespace = pump_maps
        assert net.instance.characteristics_in_use() == [
            "eta_flow_map", "head_flow_map"
        ]
        frequency, flow = net.instance.get_char_inputs("head_flow_map")
        assert frequency == approx(1500 / 60)
        assert flow == approx(net.c1.m.val_SI * net.c1.calc_vol())

    def test_pump_maps_flow_from_head(self, pump_maps):
        net: SimpleNamespace = pump_maps
        net.c1.set_attr(v=None)
        net.instance.set_attr(head=2.5)
        net.nw.solve("design")
        net.nw.assert_convergence()
        assert net.c1.v.val == approx(1.017723)

    def test_pump_maps_variable_frequency(self, pump_maps):
        net: SimpleNamespace = pump_maps
        net.c1.set_attr(v=2)
        net.instance.set_attr(head=2.5, frequency="var")
        net.nw.solve("design")
        net.nw.assert_convergence()
        assert net.instance.frequency.val == approx(26.07, rel=1e-3)

    def test_pump_eta(self, pump_eta):
        net: SimpleNamespace = pump_eta
        eta = (
            net.c1.vol.val_SI * (net.c2.p.val_SI - net.c1.p.val_SI)
            / (net.c2.h.val_SI - net.c1.h.val_SI)
        )
        assert net.instance.eta.val == approx(eta)

    def test_turbine_eta_s_design(self, turbine_design):
        net: SimpleNamespace = turbine_design
        assert net.nw.status == 0
        assert net.instance.eta_s.val == approx(net.eta_s_design, abs=1e-3)

    def test_turbine_eta_s_above_one(self, turbine_design):
        net: SimpleNamespace = turbine_design
        net.instance.set_attr(eta_s=1.1)
        net.nw.solve("design")
        net.nw.assert_convergence()

        eta_s = calc_eta_expansion(net.c1, net.c2)
        assert net.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_turbine_offdesign_at_design_point(self, turbine_offdesign):
        net: SimpleNamespace = turbine_offdesign
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        assert net.instance.eta_s.val == approx(net.eta_s_design, abs=1e-2)
        assert net.c1.p.val_SI == approx(net.c1.p.design, abs=1)

    def test_turbine_offdesign_cone_law(self, turbine_offdesign):
        net: SimpleNamespace = turbine_offdesign
        net.c1.set_attr(m=net.c1.m.val * 0.8)
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        assert net.instance.pr.val == approx(0.128, abs=1e-3)

    def test_turbine_offdesign_eta_s_char_volumetric_flow(
        self,
        turbine_offdesign
    ):
        net: SimpleNamespace = turbine_offdesign
        net.c1.set_attr(m=10)
        net.instance.eta_s_char.param = "v"
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        expr = net.c1.v.val_SI / net.c1.v.design
        eta_s = net.eta_s_design * net.instance.eta_s_char.char_func.evaluate(
            expr
        )
        assert net.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_turbine_offdesign_eta_s_char_pressure_ratio(
        self,
        turbine_offdesign
    ):
        net: SimpleNamespace = turbine_offdesign
        net.c1.set_attr(m=10)
        net.instance.eta_s_char.param = "pr"
        net.nw.solve("offdesign", design_path=net.design_state)
        net.nw.assert_convergence()
        expr = (
            net.c2.p.val_SI * net.c1.p.design
            / (net.c2.p.design * net.c1.p.val_SI)
        )
        eta_s = net.eta_s_design * net.instance.eta_s_char.char_func.evaluate(
            expr
        )
        assert net.instance.eta_s.val == approx(eta_s, abs=1e-3)

    @mark.parametrize(
        "T_in, T_out",
        [(600, None), (None, 500)],
        ids=["outlet_guess", "inlet_guess"],
    )
    def test_turbine_supercritical(self, build_network, T_in, T_out):
        net: SimpleNamespace = build_network(Turbine("turbine"))
        net.c1.set_attr(fluid={"H2O": 1}, m=1, p=300, T=T_in)
        net.c2.set_attr(p=250, T=T_out)
        net.instance.set_attr(eta_s=0.9)
        net.nw.solve("design")
        net.nw.assert_convergence()

    def test_steamturbine_dry_expansion(self, steamturbine_design):
        net: SimpleNamespace = steamturbine_design
        assert net.instance.eta_s.val == approx(net.eta_s_dry, abs=1e-4)

    def test_steamturbine_outlet_wet(self, steamturbine_design):
        net: SimpleNamespace = steamturbine_design
        net.c2.set_attr(td_dew=None, x=0.9)
        net.nw.solve("design")
        net.nw.assert_convergence()
        assert net.instance.eta_s.val != approx(net.eta_s_dry, abs=1e-4)

    def test_steamturbine_inlet_and_outlet_wet(self, steamturbine_design):
        net: SimpleNamespace = steamturbine_design
        net.c1.set_attr(T=None, x=0.99)
        net.c2.set_attr(td_dew=None, x=0.9)
        net.nw.solve("design")
        net.nw.assert_convergence()
        assert net.instance.eta_s.val != approx(net.eta_s_dry, abs=1e-4)

    @mark.parametrize("T", [191.5, 191.55, 192.0])
    def test_steamturbine_outlet_near_saturation(self, build_network, T):
        """Expansion ending marginally wet or marginally superheated must
        converge, see https://github.com/oemof/tespy/pull/1065."""
        net: SimpleNamespace = build_network(SteamTurbine("turbine"))
        net.instance.set_attr(eta_s_dry=0.9, alpha=1)
        net.c1.set_attr(fluid={"H2O": 1}, m=1, p=8.763839, T=T)
        net.c2.set_attr(p=6.307527)
        net.nw.solve("design")
        net.nw.assert_convergence()

    # pressure ratio and power are the basic functions for turbomachines,
    # these are inherited by all children, thus only tested here
    def test_turbomachine_design(self, turbomachine_design):
        net: SimpleNamespace = turbomachine_design
        power = net.c1.m.val_SI * (net.c2.h.val_SI - net.c1.h.val_SI)
        pr = net.c2.p.val_SI / net.c1.p.val_SI
        assert net.instance.P.val == approx(power)
        assert net.instance.pr.val == approx(pr)

    def test_turbomachine_pressure_ratio_specified(self, turbomachine_design):
        net: SimpleNamespace = turbomachine_design
        net.c2.set_attr(p=None)
        net.instance.set_attr(pr=5)
        net.nw.solve("design")
        net.nw.assert_convergence()
        assert net.c2.p.val_SI / net.c1.p.val_SI == approx(5)

    def test_turbomachine_power_specified(self, turbomachine_design):
        net: SimpleNamespace = turbomachine_design
        net.c2.set_attr(p=None, h=None)
        net.instance.set_attr(pr=5, P=1e5)
        net.nw.solve("design")
        net.nw.assert_convergence()
        power = net.c1.m.val_SI * (net.c2.h.val_SI - net.c1.h.val_SI)
        assert power == approx(1e5)
