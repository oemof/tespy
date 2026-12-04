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
from tespy.components.component import ComponentParameter
from tespy.components.turbomachinery.base import Turbomachine
from tespy.connections import Connection
from tespy.networks import Network
from tespy.tools.characteristics import CharLine
from tespy.tools.characteristics import CharMap
from tespy.tools.fluid_properties import isentropic
from tespy.tools.global_vars import GRAVITY

ROUNDTRIP_CASES = [("turbomachine_design", "pr", 3, "c2", "p", {}),
    ("turbomachine_design", "P", 1e6, "c2", "h", {}),
    ("compressor_design", "eta_s", 0.8, "c2", "h", {}),
    ("turbocompressor_design", "eta_s", 0.8, "c2", "h", {}),
    ("pump_design", "eta_s", 0.8, "c2", "h", {}),
    ("turbine_design", "eta_s", 0.85, "c1", "T", {}),
    (
        "steamturbine_design", "eta_s", 0.9, "c2", "h",
        {"eta_s_dry": None, "alpha": None}
    )]

DESIGN_FIXTURE_CLASS = {
    "turbomachine_design": Turbomachine,
    "compressor_design": Compressor,
    "turbocompressor_design": TurboCompressor,
    "pump_design": Pump,
    "turbine_design": Turbine,
    "steamturbine_design": SteamTurbine,
}

ROUNDTRIP_EXEMPT = {}


def roundtrip_params(cls):
    parameters = cls("x").get_parameters()
    inherited = cls.__mro__[1]("x").get_parameters()
    return {
        name for name, data in parameters.items()
        if name not in inherited
        and type(data) is ComponentParameter
        and data.num_eq_sets == 1
    }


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


def calc_P(c1: Connection, c2: Connection) -> float:
    return c1.m.val_SI * (c2.h.val_SI - c1.h.val_SI)


def calc_pr(c1: Connection, c2: Connection) -> float:
    return c2.p.val_SI / c1.p.val_SI


def calc_dp(c1: Connection, c2: Connection) -> float:
    return c1.p.val_SI - c2.p.val_SI


def calc_eta_pump(c1: Connection, c2: Connection) -> float:
    return c1.v.val_SI / c1.m.val_SI * (c2.p.val_SI - c1.p.val_SI) / (
        c2.h.val_SI - c1.h.val_SI
    )


def calc_head(c1: Connection, c2: Connection) -> float:
    return (c2.p.val_SI - c1.p.val_SI) * c1.v.val_SI / c1.m.val_SI / GRAVITY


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


class TestTurbomachinery:

    def test_eta_s_above_one(self, turbocompressor_design):
        setup: SimpleNamespace = turbocompressor_design
        setup.instance.set_attr(eta_s=1.1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        eta_s = calc_eta_compression(setup.c1, setup.c2)
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_turbocompressor_eta_s_one_is_isentropic(
            self,
            turbocompressor_design):
        setup: SimpleNamespace = turbocompressor_design
        setup.instance.set_attr(eta_s=1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.instance.eta_s.val == approx(
            calc_eta_compression(setup.c1, setup.c2)
        )
        assert setup.c1.calc_s() == approx(setup.c2.calc_s(), abs=1e-4)

    def test_offdesign_at_design_point(
        self,
        turbocompressor_offdesign
    ):
        setup: SimpleNamespace = turbocompressor_offdesign
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        assert setup.instance.eta_s.val == approx(setup.eta_s_design, abs=1e-2)

    def test_offdesign_highest_speedline_low_mass_flow(
        self,
        turbocompressor_offdesign
    ):
        setup: SimpleNamespace = turbocompressor_offdesign
        setup.c1.set_attr(v=None, m=setup.c1.m.val * 0.8, T=-30)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        # clipped to the first point of the highest speedline
        z = setup.instance.char_map_eta_s.char_func.z
        assert setup.instance.eta_s.val == approx(
            setup.eta_s_design * z[-1, 0], abs=1e-4
        )

    def test_offdesign_lowest_speedline_high_mass_flow(
        self,
        turbocompressor_offdesign
    ):
        setup: SimpleNamespace = turbocompressor_offdesign
        setup.c1.set_attr(v=None, m=setup.c1.m.val * 0.8, T=175)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        # clipped to the last point of the lowest speedline
        z = setup.instance.char_map_eta_s.char_func.z
        assert setup.instance.eta_s.val == approx(
            setup.eta_s_design * z[0, -1], abs=1e-4
        )

    def test_turbocompressor_igva(self, turbocompressor_offdesign):
        setup: SimpleNamespace = turbocompressor_offdesign
        igva = 10
        setup.instance.set_attr(igva=igva)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        # unchanged inlet state: speedline 1 at nondimensional mass flow 1
        # on the scaled axis
        y = 1 / (1 - igva / 100)
        pr_map = setup.instance.char_map_pr.char_func.evaluate(1, y)
        eta_map = setup.instance.char_map_eta_s.char_func.evaluate(1, y)
        assert setup.instance.pr.val == approx(
            setup.instance.pr.design * pr_map * (1 - igva / 100)
        )
        assert setup.instance.eta_s.val == approx(
            setup.eta_s_design * eta_map * (1 - igva ** 2 / 10000)
        )

    def test_compressor_offdesign_at_design_point(self, compressor_offdesign):
        setup: SimpleNamespace = compressor_offdesign
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        assert setup.instance.eta_s.val == approx(setup.eta_s_design, abs=1e-3)

    def test_compressor_offdesign_eta_s_char_mass_flow(
        self,
        compressor_offdesign
    ):
        setup: SimpleNamespace = compressor_offdesign
        setup.c1.set_attr(v=1.5)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        expr = setup.c1.m.val_SI / setup.c1.m.design
        eta_s = setup.eta_s_design * setup.instance.eta_s_char.char_func.evaluate(
            expr
        )
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_compressor_offdesign_eta_s_char_pressure_ratio(
        self,
        compressor_offdesign
    ):
        setup: SimpleNamespace = compressor_offdesign
        setup.instance.set_attr(eta_s_char={"param": "pr"})
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        expr = (
            setup.c2.p.val_SI * setup.c1.p.design
            / (setup.c2.p.design * setup.c1.p.val_SI)
        )
        eta_s = (
            setup.eta_s_design
            * setup.instance.eta_s_char.char_func.evaluate(expr)
        )
        assert setup.instance.eta_s.val == approx(eta_s, abs=1e-3)

    def test_compressor_eta_s_one_is_isentropic(self, compressor_design):
        setup: SimpleNamespace = compressor_design
        setup.instance.set_attr(eta_s=1)
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.instance.eta_s.val == approx(
            calc_eta_compression(setup.c1, setup.c2)
        )
        assert setup.c1.calc_s() == approx(setup.c2.calc_s(), abs=1e-4)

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

    def test_turbomachine_pressure_ratio_specified(self, turbomachine_design):
        setup: SimpleNamespace = turbomachine_design
        setup.c2.set_attr(p=None)
        setup.instance.set_attr(pr=5)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.c2.p.val_SI / setup.c1.p.val_SI == approx(5)

    def test_turbomachine_power_specified(self, turbomachine_design):
        setup: SimpleNamespace = turbomachine_design
        setup.c2.set_attr(p=None, h=None)
        setup.instance.set_attr(pr=5, P=1e5)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        power = setup.c1.m.val_SI * (setup.c2.h.val_SI - setup.c1.h.val_SI)
        assert power == approx(1e5)

    @mark.parametrize(
        "design",
        [
            "turbomachine_design",
            "compressor_design",
            "turbocompressor_design",
            "pump_design",
            "turbine_design",
            "steamturbine_design",
        ],
    )
    def test_postprocessing(self, design, request):
        setup: SimpleNamespace = request.getfixturevalue(design)
        assert setup.instance.P.val_SI == approx(calc_P(setup.c1, setup.c2))
        assert setup.instance.pr.val_SI == approx(calc_pr(setup.c1, setup.c2))
        assert setup.instance.dp.val_SI == approx(calc_dp(setup.c1, setup.c2))

    @mark.parametrize(
        "design, calc_eta_s",
        [
            ("compressor_design", calc_eta_compression),
            ("turbocompressor_design", calc_eta_compression),
            ("pump_design", calc_eta_compression),
            ("turbine_design", calc_eta_expansion),
            ("steamturbine_design", calc_eta_expansion),
        ],
    )
    def test_postprocessing_eta_s(self, design, calc_eta_s, request):
        setup: SimpleNamespace = request.getfixturevalue(design)
        assert setup.instance.eta_s.val_SI == approx(
            calc_eta_s(setup.c1, setup.c2)
        )

    @mark.parametrize(
<<<<<<< Updated upstream
        "design, param, value, conn, attr, unset",
        [
            ("turbomachine_design", "pr", 4, "c2", "p", {}),
            ("turbomachine_design", "dp", -3, "c2", "p", {}),
            ("turbomachine_design", "P", 1e6, "c2", "h", {}),
            ("compressor_design", "eta_s", 0.7, "c2", "h", {}),
            ("turbocompressor_design", "eta_s", 0.7, "c2", "h", {}),
            ("pump_design", "eta_s", 0.7, "c2", "h", {}),
            ("turbine_design", "eta_s", 0.75, "c1", "T", {}),
            (
                "steamturbine_design", "eta_s", 0.8, "c2", "h",
                {"eta_s_dry": None, "alpha": None}
            ),
        ],
=======
        "design, param, value, conn, attr, unset", ROUNDTRIP_CASES
>>>>>>> Stashed changes
    )
    def test_round_trip(
        self, design, param, value, conn, attr, unset, request
    ):
        setup: SimpleNamespace = request.getfixturevalue(design)
        connection: Connection = getattr(setup, conn)

        connection.set_attr(**{attr: None})
        setup.instance.set_attr(**unset, **{param: value})
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        result = getattr(connection, attr).val

        setup.instance.set_attr(**{param: None})
        connection.set_attr(**{attr: result})
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert getattr(setup.instance, param).val == approx(value)

    def test_round_trip_covers_all_parameters(self):
        covered = {
            (DESIGN_FIXTURE_CLASS[design], param)
            for design, param, *_ in ROUNDTRIP_CASES
        }
        missing = [
            (cls.__name__, name)
            for cls in DESIGN_FIXTURE_CLASS.values()
            for name in sorted(roundtrip_params(cls))
            if (cls, name) not in covered
            and (cls, name) not in ROUNDTRIP_EXEMPT
        ]
        assert not missing, f"no round-trip test for: {missing}"

    def test_pump_postprocessing(self, pump_design):
        setup: SimpleNamespace = pump_design
        assert setup.instance.eta.val_SI == approx(
            calc_eta_pump(setup.c1, setup.c2)
        )
        assert setup.instance.head.val_SI == approx(
            calc_head(setup.c1, setup.c2)
        )
