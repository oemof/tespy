# -*- coding: utf-8

"""Module for testing starting values, which contradict the specifications.

The values of a previous solution or of an init file can violate the
temperature conditions of a heat exchanger after a specification has changed,
e.g. a cold side outlet hotter than the condensation temperature of the hot
side. Every case in this module has a physical solution.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_networks/test_starting_value_feasibility.py

SPDX-License-Identifier: MIT
"""
import logging
from types import SimpleNamespace
from typing import Callable

import numpy as np
from pytest import approx
from pytest import fixture
from pytest import mark

from tespy.components import Compressor
from tespy.components import Condenser
from tespy.components import CycleCloser
from tespy.components import HeatExchanger
from tespy.components import Merge
from tespy.components import Motor
from tespy.components import ParallelFlowHeatExchanger
from tespy.components import PowerSink
from tespy.components import PowerSource
from tespy.components import Pump
from tespy.components import SimpleHeatExchanger
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Splitter
from tespy.components import Turbine
from tespy.components import Valve
from tespy.connections import Connection
from tespy.connections import HAConnection
from tespy.connections import PowerConnection
from tespy.connections import Ref
from tespy.connections import SolutionConnection
from tespy.networks import Network


def _network() -> Network:
    nw: Network = Network(iterinfo=False)
    nw.units.set_defaults(temperature="degC", pressure="bar")
    return nw


def _condenser() -> SimpleNamespace:
    """Steam with free mass flow condensing against water."""
    nw = _network()
    cd = Condenser("condenser")
    c = {
        "steam": Connection(Source("steam"), "out1", cd, "in1", label="steam"),
        "drain": Connection(cd, "out1", Sink("drain"), "in1", label="drain"),
        "w1": Connection(Source("water"), "out1", cd, "in2", label="w1"),
        "w2": Connection(cd, "out2", Sink("water out"), "in1", label="w2"),
    }
    nw.add_conns(*c.values())
    c["steam"].set_attr(p=1.6, x=1, fluid={"water": 1})
    c["w1"].set_attr(p=10, T=85, m=1, fluid={"water": 1})
    cd.set_attr(pr1=1, pr2=1, ttd_u=5, design=["ttd_u"], offdesign=["UA_char"])
    return SimpleNamespace(nw=nw, **c)


def _superheated_condenser() -> SimpleNamespace:
    """Steam superheated by 60 K with free mass flow condensing against
    water, the heat transfer equation refers to the condensation
    temperature."""
    setup = _condenser()
    setup.steam.set_attr(x=None, td_dew=60)
    return setup


def _desuperheating_condenser() -> SimpleNamespace:
    """Ammonia entering 80 K above its condensation temperature of 60 degC
    without a heat transfer equation: the water leaves hotter than the
    condensation temperature."""
    nw = _network()
    cd = Condenser("condenser")
    c = {
        "r1": Connection(Source("gas"), "out1", cd, "in1", label="r1"),
        "r2": Connection(cd, "out1", Sink("liquid"), "in1", label="r2"),
        "w1": Connection(Source("water"), "out1", cd, "in2", label="w1"),
        "w2": Connection(cd, "out2", Sink("water out"), "in1", label="w2"),
    }
    nw.add_conns(*c.values())
    c["r1"].set_attr(p=26.16, T=140, m=1, fluid={"NH3": 1})
    c["w1"].set_attr(p=2, T=40, fluid={"water": 1})
    cd.set_attr(pr1=1, pr2=1)
    return SimpleNamespace(nw=nw, **c)


def _motor() -> SimpleNamespace:
    """Motor between two power connections."""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(power="kW")
    motor = Motor("motor")
    e1 = PowerConnection(
        PowerSource("source"), "power", motor, "power_in", label="e1"
    )
    e2 = PowerConnection(
        motor, "power_out", PowerSink("sink"), "power", label="e2"
    )
    nw.add_conns(e1, e2)
    motor.set_attr(eta=0.95, design=["eta"], offdesign=["eta_char"])
    e1.set_attr(E=100)
    return SimpleNamespace(nw=nw, e1=e1, e2=e2)


def _evaporator() -> SimpleNamespace:
    """Hot water evaporating a stream with free mass flow."""
    nw = _network()
    ev = HeatExchanger("evaporator")
    c = {
        "h1": Connection(Source("hot"), "out1", ev, "in1", label="h1"),
        "h2": Connection(ev, "out1", Sink("hot out"), "in1", label="h2"),
        "c1": Connection(Source("cold"), "out1", ev, "in2", label="c1"),
        "c2": Connection(ev, "out2", Sink("cold out"), "in1", label="c2"),
    }
    nw.add_conns(*c.values())
    c["h1"].set_attr(p=20, T=150, m=1, fluid={"water": 1})
    c["c1"].set_attr(p=1, x=0, fluid={"water": 1})
    c["c2"].set_attr(x=1)
    ev.set_attr(pr1=1, pr2=1, ttd_l=5, design=["ttd_l"], offdesign=["UA_char"])
    return SimpleNamespace(nw=nw, **c)


def _two_stage_heating() -> SimpleNamespace:
    """Two condensers in series on the water side: the water outlet of the
    first one is the water inlet of the second one."""
    nw = _network()
    cd1 = Condenser("condenser 1")
    cd2 = Condenser("condenser 2")
    c = {
        "s1": Connection(Source("steam 1"), "out1", cd1, "in1", label="s1"),
        "d1": Connection(cd1, "out1", Sink("drain 1"), "in1", label="d1"),
        "s2": Connection(Source("steam 2"), "out1", cd2, "in1", label="s2"),
        "d2": Connection(cd2, "out1", Sink("drain 2"), "in1", label="d2"),
        "w1": Connection(Source("water"), "out1", cd1, "in2", label="w1"),
        "w2": Connection(cd1, "out2", cd2, "in2", label="w2"),
        "w3": Connection(cd2, "out2", Sink("water out"), "in1", label="w3"),
    }
    nw.add_conns(*c.values())
    c["s1"].set_attr(p=1, x=1, fluid={"water": 1})
    c["s2"].set_attr(p=2, x=1, fluid={"water": 1})
    c["w1"].set_attr(p=10, T=60, m=1, fluid={"water": 1})
    for cd in (cd1, cd2):
        cd.set_attr(
            pr1=1, pr2=1, ttd_u=5, design=["ttd_u"], offdesign=["UA_char"]
        )
    return SimpleNamespace(nw=nw, **c)


def _heat_pump() -> SimpleNamespace:
    """Simple heat pump cycle: both pressure levels and the refrigerant mass
    flow follow from the heat exchangers."""
    nw = _network()
    cc = CycleCloser("cycle closer")
    cp = Compressor("compressor")
    cd = Condenser("condenser")
    va = Valve("valve")
    ev = HeatExchanger("evaporator")
    c = {
        "r1": Connection(cc, "out1", cd, "in1", label="r1"),
        "r2": Connection(cd, "out1", va, "in1", label="r2"),
        "r3": Connection(va, "out1", ev, "in2", label="r3"),
        "r4": Connection(ev, "out2", cp, "in1", label="r4"),
        "r5": Connection(cp, "out1", cc, "in1", label="r5"),
        "k1": Connection(Source("sink in"), "out1", cd, "in2", label="k1"),
        "k2": Connection(cd, "out2", Sink("sink out"), "in1", label="k2"),
        "q1": Connection(Source("source in"), "out1", ev, "in1", label="q1"),
        "q2": Connection(ev, "out1", Sink("source out"), "in1", label="q2"),
    }
    nw.add_conns(*c.values())
    c["r4"].set_attr(x=1, fluid={"R290": 1})
    c["k1"].set_attr(p=2, T=40, m=1, fluid={"water": 1})
    c["k2"].set_attr(T=50)
    c["q1"].set_attr(p=2, T=15, fluid={"water": 1})
    c["q2"].set_attr(T=10, design=["T"], offdesign=["m"])
    cd.set_attr(pr1=1, pr2=1, ttd_u=5, design=["ttd_u"], offdesign=["UA_char"])
    ev.set_attr(pr1=1, pr2=1, ttd_l=5, design=["ttd_l"], offdesign=["UA_char"])
    cp.set_attr(eta_s=0.8)
    return SimpleNamespace(nw=nw, **c)


def _steam_cycle() -> SimpleNamespace:
    """Steam cycle with a feed water preheater at a controlled extraction
    pressure, the extraction mass flow follows from the preheater."""
    nw = _network()
    cc = CycleCloser("cycle closer")
    sg = SimpleHeatExchanger("steam generator")
    hp = Turbine("hp turbine")
    lp = Turbine("lp turbine")
    sp = Splitter("extraction")
    cd = Condenser("main condenser")
    me = Merge("drain merge")
    va = Valve("drain valve")
    pu = Pump("feed pump")
    ph = Condenser("preheater")
    c = {
        "c1": Connection(cc, "out1", hp, "in1", label="1"),
        "c2": Connection(hp, "out1", sp, "in1", label="2"),
        "c3": Connection(sp, "out1", lp, "in1", label="3"),
        "c4": Connection(lp, "out1", me, "in1", label="4"),
        "c5": Connection(me, "out1", cd, "in1", label="5"),
        "c6": Connection(cd, "out1", pu, "in1", label="6"),
        "c7": Connection(pu, "out1", ph, "in2", label="7"),
        "c8": Connection(ph, "out2", sg, "in1", label="8"),
        "c9": Connection(sg, "out1", cc, "in1", label="9"),
        "c11": Connection(sp, "out2", ph, "in1", label="11"),
        "c12": Connection(ph, "out1", va, "in1", label="12"),
        "c13": Connection(va, "out1", me, "in2", label="13"),
        "w1": Connection(Source("cooling in"), "out1", cd, "in2", label="w1"),
        "w2": Connection(cd, "out2", Sink("cooling out"), "in1", label="w2"),
    }
    nw.add_conns(*c.values())
    c["c1"].set_attr(p=100, T=500, m=10, fluid={"water": 1}, design=["p"])
    c["c2"].set_attr(p=10)
    c["w1"].set_attr(p=2, T=20, fluid={"water": 1})
    c["w2"].set_attr(T=30, design=["T"], offdesign=["m"])
    hp.set_attr(eta_s=0.9, offdesign=["cone"])
    lp.set_attr(eta_s=0.9)
    pu.set_attr(eta_s=0.8)
    sg.set_attr(pr=1)
    cd.set_attr(pr1=1, pr2=1, ttd_u=5, design=["ttd_u"], offdesign=["UA_char"])
    ph.set_attr(pr1=1, pr2=1, ttd_u=5, design=["ttd_u"], offdesign=["UA_char"])
    return SimpleNamespace(nw=nw, **c)


def _water_heater() -> SimpleNamespace:
    """Single phase heat exchanger with both mass flows fixed."""
    nw = _network()
    hx = HeatExchanger("heat exchanger")
    c = {
        "h1": Connection(Source("hot"), "out1", hx, "in1", label="h1"),
        "h2": Connection(hx, "out1", Sink("hot out"), "in1", label="h2"),
        "c1": Connection(Source("cold"), "out1", hx, "in2", label="c1"),
        "c2": Connection(hx, "out2", Sink("cold out"), "in1", label="c2"),
    }
    nw.add_conns(*c.values())
    c["h1"].set_attr(p=5, T=90, m=1, fluid={"water": 1})
    c["c1"].set_attr(p=5, T=20, m=1, fluid={"water": 1})
    hx.set_attr(pr1=1, pr2=1, ttd_u=10, design=["ttd_u"], offdesign=["UA"])
    return SimpleNamespace(nw=nw, **c)


def _parallel_water_heater() -> SimpleNamespace:
    """Parallel flow heat exchanger with a controlled cold side outlet
    temperature, the cold side mass flow follows."""
    nw = _network()
    hx = ParallelFlowHeatExchanger("heat exchanger")
    c = {
        "h1": Connection(Source("hot"), "out1", hx, "in1", label="h1"),
        "h2": Connection(hx, "out1", Sink("hot out"), "in1", label="h2"),
        "c1": Connection(Source("cold"), "out1", hx, "in2", label="c1"),
        "c2": Connection(hx, "out2", Sink("cold out"), "in1", label="c2"),
    }
    nw.add_conns(*c.values())
    c["h1"].set_attr(p=5, T=90, m=1, fluid={"water": 1})
    c["c1"].set_attr(p=5, T=20, fluid={"water": 1})
    c["c2"].set_attr(T=50)
    hx.set_attr(pr1=1, pr2=1, ttd_u=10, design=["ttd_u"], offdesign=["UA"])
    return SimpleNamespace(nw=nw, **c)


def _air_evaporator() -> SimpleNamespace:
    """Air evaporating a stream of fixed enthalpy and mass flow, the
    evaporation pressure follows from the heat transfer."""
    nw = _network()
    ev = HeatExchanger("evaporator")
    c = {
        "h1": Connection(Source("air"), "out1", ev, "in1", label="h1"),
        "h2": Connection(ev, "out1", Sink("air out"), "in1", label="h2"),
        "c1": Connection(Source("cold"), "out1", ev, "in2", label="c1"),
        "c2": Connection(ev, "out2", Sink("cold out"), "in1", label="c2"),
    }
    nw.add_conns(*c.values())
    c["h1"].set_attr(p=1, T=7, fluid={"air": 1})
    c["h2"].set_attr(T=Ref(c["h1"], 1, -2))
    c["c1"].set_attr(h=3e5, m=0.03, fluid={"R290": 1})
    c["c2"].set_attr(x=1)
    ev.set_attr(pr1=1, pr2=1, ttd_u=5, design=["ttd_u"], offdesign=["UA_char"])
    return SimpleNamespace(nw=nw, **c)


def _desorber() -> SimpleNamespace:
    """Lithium bromide solution boiling against hot water, the pressure of
    the solution follows from the heat transfer in offdesign."""
    nw = _network()
    hx = HeatExchanger("desorber")
    c = {
        "h1": Connection(Source("hot"), "out1", hx, "in1", label="h1"),
        "h2": Connection(hx, "out1", Sink("hot out"), "in1", label="h2"),
        "c1": SolutionConnection(
            Source("solution"), "out1", hx, "in2", label="c1"
        ),
        "c2": SolutionConnection(
            hx, "out2", Sink("solution out"), "in1", label="c2"
        ),
    }
    nw.add_conns(*c.values())
    c["h1"].set_attr(p=5, T=110, m=1, fluid={"water": 1})
    c["c1"].set_attr(
        p=0.1, x=0, fluid={"LiBr": 0.5, "H2O": 0.5},
        design=["p"], offdesign=["m"]
    )
    c["c2"].set_attr(x=0.1)
    hx.set_attr(pr1=1, pr2=1, ttd_l=10, design=["ttd_l"], offdesign=["UA_char"])
    return SimpleNamespace(nw=nw, **c)


def _air_cooler() -> SimpleNamespace:
    """Humid air cooled by water with free mass flow."""
    nw = _network()
    hx = HeatExchanger("air cooler")
    c = {
        "h1": HAConnection(Source("air"), "out1", hx, "in1", label="h1"),
        "h2": HAConnection(hx, "out1", Sink("air out"), "in1", label="h2"),
        "c1": Connection(Source("water"), "out1", hx, "in2", label="c1"),
        "c2": Connection(hx, "out2", Sink("water out"), "in1", label="c2"),
    }
    nw.add_conns(*c.values())
    c["h1"].set_attr(p=1, T=60, w=0.005, m=1)
    c["c1"].set_attr(p=2, T=20, fluid={"water": 1})
    c["c2"].set_attr(T=30)
    hx.set_attr(pr1=1, pr2=1, ttd_l=10, design=["ttd_l"], offdesign=["UA_char"])
    return SimpleNamespace(nw=nw, **c)


MODELS = {
    "water_heater": _water_heater,
    "parallel_water_heater": _parallel_water_heater,
    "air_evaporator": _air_evaporator,
    "desorber": _desorber,
    "air_cooler": _air_cooler,
    "motor": _motor,
    "condenser": _condenser,
    "superheated_condenser": _superheated_condenser,
    "evaporator": _evaporator,
    "two_stage_heating": _two_stage_heating,
    "heat_pump": _heat_pump,
    "steam_cycle": _steam_cycle,
}

# model, changed specifications per connection
# every case converges on a network without any starting values
SEEDED_CASES = [
    # single components
    ("condenser", {"steam": {"p": 1.25}}),
    ("condenser", {"steam": {"p": 1.1}}),
    ("condenser", {"steam": {"p": 1.0}}),
    ("evaporator", {"c1": {"p": 1.5}}),
    ("evaporator", {"c1": {"p": 2}}),
    # the evaporation pressure is free, the air is colder than the
    # evaporation temperature of the design
    ("air_evaporator", {"h1": {"T": 0}}),
    ("air_evaporator", {"h1": {"T": -10}}),
    # the humid air outlet of the design is colder than the water inlet
    ("air_cooler", {"c1": {"T": 45}, "c2": {"T": 50}}),
    # the released water temperature between the stages is the cold inlet
    # of the second stage
    ("two_stage_heating", {"s1": {"p": 0.7}}),
    ("two_stage_heating", {"s1": {"p": 0.5}}),
    ("two_stage_heating", {"s2": {"p": 1.6}}),
    ("two_stage_heating", {"s2": {"p": 1.4}}),
    ("two_stage_heating", {"s1": {"p": 0.7}, "s2": {"p": 1.4}}),
    ("two_stage_heating", {"s1": {"p": 0.5}, "s2": {"p": 1.0}}),
    # the condensation pressure is linked to the whole high pressure side
    ("heat_pump", {"k1": {"T": 50}, "k2": {"T": 60}}),
    ("heat_pump", {"k1": {"T": 55}, "k2": {"T": 65}}),
    ("heat_pump", {"k1": {"T": 65}, "k2": {"T": 75}}),
]


# model, changed specifications, colder and hotter connection of the heat
# exchanger end the previous solution violates after the change
CROSSED_CASES = [
    ("water_heater", {"h1": {"T": 60}}, "c2", "h1"),
    ("water_heater", {"c1": {"T": 70}}, "c1", "h2"),
    ("parallel_water_heater", {"c2": {"T": 70}}, "c2", "h2"),
    ("condenser", {"steam": {"p": 1.25}}, "w2", "steam"),
    ("evaporator", {"c1": {"p": 2}}, "c1", "h2"),
]


def _case_id(case) -> str:
    model, changes = case
    specs = ", ".join(
        f"{conn} {key}={value}"
        for conn, data in changes.items() for key, value in data.items()
    )
    return f"{model}: {specs}"


def _apply(setup: SimpleNamespace, changes: dict) -> None:
    for conn, specs in changes.items():
        getattr(setup, conn).set_attr(**specs)


def _assert_same_solution(setup: SimpleNamespace, reference: SimpleNamespace):
    for c in setup.nw.conns["object"]:
        c_ref: Connection = reference.nw.get_conn(c.label)
        for prop in ("m", "p", "h"):
            assert c.get_attr(prop).val_SI == approx(
                c_ref.get_attr(prop).val_SI, rel=1e-4
            ), f"{prop} of connection {c.label} differs from the reference"


@fixture
def build_design() -> Callable[[str], SimpleNamespace]:
    def _build(model: str) -> SimpleNamespace:
        setup: SimpleNamespace = MODELS[model]()
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        setup.design_state = setup.nw.save()
        return setup

    return _build


@fixture
def build_reference() -> Callable[[str, dict, dict], SimpleNamespace]:
    def _build(model: str, design_state: dict, changes: dict) -> SimpleNamespace:
        setup: SimpleNamespace = MODELS[model]()
        _apply(setup, changes)
        setup.nw.solve("offdesign", design_path=design_state)
        setup.nw.assert_convergence()
        return setup

    return _build


@fixture
def condenser_design(build_design) -> SimpleNamespace:
    return build_design("condenser")


@fixture
def heat_pump_design(build_design) -> SimpleNamespace:
    return build_design("heat_pump")


@fixture
def steam_cycle_design(build_design) -> SimpleNamespace:
    return build_design("steam_cycle")


class TestInfeasibleSeeds:

    @mark.parametrize("case", SEEDED_CASES, ids=_case_id)
    def test_start_from_design_file(self, build_design, build_reference, case):
        model, changes = case
        design_state: dict = build_design(model).design_state
        reference: SimpleNamespace = build_reference(
            model, design_state, changes
        )

        setup: SimpleNamespace = MODELS[model]()
        _apply(setup, changes)
        setup.nw.solve(
            "offdesign", design_path=design_state, init_path=design_state
        )
        setup.nw.assert_convergence()
        _assert_same_solution(setup, reference)

    @mark.parametrize("case", SEEDED_CASES, ids=_case_id)
    def test_start_from_previous_solution(
            self, build_design, build_reference, case
        ):
        model, changes = case
        setup: SimpleNamespace = build_design(model)
        reference: SimpleNamespace = build_reference(
            model, setup.design_state, changes
        )

        _apply(setup, changes)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        _assert_same_solution(setup, reference)

    @mark.parametrize("pressure", [6, 5, 4])
    def test_steam_cycle_extraction_pressure_step(
            self, build_design, steam_cycle_design, pressure
        ):
        # the cycle does not converge without starting values, the
        # reference is reached in small steps of the extraction pressure
        reference: SimpleNamespace = build_design("steam_cycle")
        p = 10
        while p > pressure:
            p -= 0.5
            reference.c2.set_attr(p=p)
            reference.nw.solve(
                "offdesign", design_path=reference.design_state
            )
            reference.nw.assert_convergence()

        setup: SimpleNamespace = steam_cycle_design
        setup.c2.set_attr(p=pressure)
        setup.nw.solve("offdesign", design_path=setup.design_state)
        setup.nw.assert_convergence()
        _assert_same_solution(setup, reference)

    @mark.parametrize("case", CROSSED_CASES, ids=lambda case: _case_id(case[:2]))
    def test_starting_temperatures_do_not_cross(self, build_design, case):
        model, changes, colder, hotter = case
        setup: SimpleNamespace = build_design(model)
        _apply(setup, changes)
        setup.nw.solve(
            "offdesign", design_path=setup.design_state, init_only=True
        )
        assert (
            getattr(setup, colder).calc_T() <= getattr(setup, hotter).calc_T()
        )

    def test_condensation_temperature_limits_start_with_heat_transfer_equation(
            self, build_design
        ):
        setup: SimpleNamespace = build_design("superheated_condenser")
        setup.steam.set_attr(p=1.25)
        setup.nw.solve(
            "offdesign", design_path=setup.design_state, init_only=True
        )
        assert setup.w2.calc_T() <= setup.steam.calc_T_dew()

    def test_two_phase_start_moves_pressure(self, build_design):
        setup: SimpleNamespace = build_design("air_evaporator")
        setup.h1.set_attr(T=0)
        setup.nw.solve(
            "offdesign", design_path=setup.design_state, init_only=True
        )
        assert setup.c2.calc_T() <= setup.h1.calc_T()
        assert setup.c2.calc_x() == approx(1)
        assert 0 < setup.c1.calc_x() < 1

    @mark.filterwarnings("ignore:The absorption cycle modeling")
    def test_boiling_solution_start_moves_pressure(self, build_design):
        # without starting values this case does not converge
        setup: SimpleNamespace = build_design("desorber")
        setup.h1.set_attr(T=70)
        setup.nw.solve(
            "offdesign", design_path=setup.design_state,
            init_path=setup.design_state
        )
        setup.nw.assert_convergence()
        assert setup.c2.calc_T() < setup.h1.calc_T()
        assert setup.c1.calc_T() < setup.h2.calc_T()
        assert setup.c2.calc_x() == approx(0.1)

    def test_mass_flow_of_previous_solution_is_kept(self, condenser_design):
        setup: SimpleNamespace = condenser_design
        m = setup.steam.m.val_SI
        setup.steam.set_attr(p=1.25)
        setup.nw.solve(
            "offdesign", design_path=setup.design_state, init_only=True
        )
        assert setup.steam.m.val_SI == approx(m)


class TestUnrepairedCondition:

    def test_specifications_are_logged_on_debug_level(
            self, condenser_design, caplog
        ):
        # condensation at 83.7 degC against water entering at 85 degC
        setup: SimpleNamespace = condenser_design
        setup.steam.set_attr(p=0.55)
        with caplog.at_level(logging.DEBUG):
            setup.nw.solve(
                "offdesign", design_path=setup.design_state, init_only=True
            )
        records = [
            record for record in caplog.records
            if "condensation temperature at connection steam" in record.message
            and "is below" in record.message
        ]
        assert records
        assert all(record.levelno == logging.DEBUG for record in records)

    def test_silent_if_feasible(self, heat_pump_design, caplog):
        setup: SimpleNamespace = heat_pump_design
        with caplog.at_level(logging.DEBUG):
            setup.nw.solve("offdesign", design_path=setup.design_state)
        assert not any("is below" in msg for msg in caplog.messages)


class TestStartingValueOrigin:

    def test_init_previous_false_discards_previous_solution(
            self, condenser_design, build_reference
        ):
        setup: SimpleNamespace = condenser_design
        changes = {"steam": {"p": 1.25}}
        reference: SimpleNamespace = build_reference(
            "condenser", setup.design_state, changes
        )
        fresh: SimpleNamespace = _condenser()
        _apply(fresh, changes)
        fresh.nw.solve(
            "offdesign", design_path=setup.design_state, init_only=True
        )

        _apply(setup, changes)
        setup.nw.solve(
            "offdesign", design_path=setup.design_state, init_previous=False,
            init_only=True
        )
        for c in setup.nw.conns["object"]:
            c_fresh: Connection = fresh.nw.get_conn(c.label)
            for prop in ("m", "p", "h"):
                assert c.get_attr(prop).val_SI == approx(
                    c_fresh.get_attr(prop).val_SI
                ), f"starting value {prop} of connection {c.label}"

        setup.nw.solve(
            "offdesign", design_path=setup.design_state, init_previous=False
        )
        setup.nw.assert_convergence()
        _assert_same_solution(setup, reference)

    def test_feasible_previous_solution_is_kept(self, heat_pump_design):
        # guard: without a violated condition the previous solution is the
        # starting point, unchanged
        setup: SimpleNamespace = heat_pump_design
        solution = {
            c.label: {prop: c.get_attr(prop).val_SI for prop in ("m", "p", "h")}
            for c in setup.nw.conns["object"]
        }
        # the specifications of sink and source side stay inside the
        # temperature levels of the previous solution
        setup.k1.set_attr(T=41)
        setup.q1.set_attr(T=14.5)
        setup.nw.solve(
            "offdesign", design_path=setup.design_state, init_only=True
        )
        for c in setup.nw.conns["object"]:
            for prop in ("m", "p", "h"):
                variable = c.get_attr(prop)
                if variable.is_var:
                    assert variable.val_SI == approx(solution[c.label][prop]), (
                        f"starting value {prop} of connection {c.label}"
                    )

    def test_cold_outlet_above_condensation_temperature_is_resolved(self):
        # the start moves below the condensation temperature, the solution
        # with the cold side outlet above it is found again
        setup: SimpleNamespace = _desuperheating_condenser()
        setup.w1.set_attr(m=13)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.w2.calc_T() > setup.r1.calc_T_dew() + 1
        h = setup.w2.h.val_SI
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.w2.h.val_SI == approx(h)

    def test_user_starting_value_is_kept(self):
        # guard: a user provided starting value is not replaced, even if
        # it contradicts the specifications
        setup: SimpleNamespace = _condenser()
        setup.steam.set_attr(p=1.25)
        # 108 degC at the water outlet, condensation at 106 degC
        setup.w2.set_attr(h0=453.6e3)
        setup.nw.solve("design", init_only=True)
        assert setup.w2.h.val_SI == approx(453.6e3)

    def test_user_starting_value_seeds_without_previous_solution(
            self, condenser_design
        ):
        setup: SimpleNamespace = condenser_design
        setup.w2.set_attr(h0=400e3)
        setup.nw.solve(
            "offdesign", design_path=setup.design_state, init_previous=False,
            init_only=True
        )
        assert setup.w2.h.val_SI == approx(400e3)

    def test_user_starting_value_wins_over_init_file(self, condenser_design):
        design_state: dict = condenser_design.design_state
        setup: SimpleNamespace = _condenser()
        setup.w2.set_attr(h0=400e3)
        setup.nw.solve(
            "offdesign", design_path=design_state, init_path=design_state,
            init_only=True
        )
        assert setup.w2.h.val_SI == approx(400e3)
        assert setup.steam.m.val_SI == approx(condenser_design.steam.m.val_SI)

    def test_user_starting_value_belongs_to_one_solve(self, build_reference):
        setup: SimpleNamespace = _condenser()
        setup.w2.set_attr(h0=400e3)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        design_state: dict = setup.nw.save()
        changes = {"steam": {"p": 1.25}}
        reference: SimpleNamespace = build_reference(
            "condenser", design_state, changes
        )

        _apply(setup, changes)
        setup.nw.solve("offdesign", design_path=design_state)
        setup.nw.assert_convergence()
        _assert_same_solution(setup, reference)

    @mark.filterwarnings("ignore:A block did not converge:FutureWarning")
    def test_user_starting_value_is_consumed_by_failed_solve(self):
        setup: SimpleNamespace = _condenser()
        fresh: SimpleNamespace = _condenser()
        fresh.nw.solve("design", init_only=True)

        setup.w2.set_attr(h0=400e3, T0=95)
        setup.nw.solve("design", max_iter=1)
        assert setup.nw.status == 2
        assert np.isnan(setup.w2.T.val0)

        setup.nw.solve("design", init_only=True)
        assert setup.w2.h.val_SI == fresh.w2.h.val_SI

    def test_user_starting_value_survives_initialization(self):
        setup: SimpleNamespace = _condenser()
        setup.w2.set_attr(h0=400e3)
        setup.nw.solve("design", init_only=True)
        setup.nw.solve("design", init_only=True)
        assert setup.w2.h.val_SI == approx(400e3)

    def test_origin_is_restored_with_specifications(self, condenser_design):
        setup: SimpleNamespace = condenser_design
        setup.w2.set_attr(h0=400e3)
        specifications: dict = setup.nw.save_specifications()
        setup.w2.set_attr(h0=None)
        setup.nw.restore_specifications(specifications)

        setup.nw.solve(
            "offdesign", design_path=setup.design_state, init_only=True
        )
        # the user value is back as such, the results of the solution are
        # not turned into user values
        assert setup.w2.h.val_SI == approx(400e3)
        assert setup.w2.h._val0_user
        assert not setup.steam.m._val0_user

    def test_init_previous_false_discards_previous_power(self, build_design):
        setup: SimpleNamespace = build_design("motor")
        fresh: SimpleNamespace = _motor()
        for model in (setup, fresh):
            model.e1.set_attr(E=50)
            model.nw.solve(
                "offdesign", design_path=setup.design_state,
                init_previous=False, init_only=True
            )
        assert setup.e2.E.val_SI == fresh.e2.E.val_SI

    def test_user_starting_value_of_power_is_kept(self, build_design):
        design_state: dict = build_design("motor").design_state
        setup: SimpleNamespace = _motor()
        setup.e2.set_attr(E0=70)
        setup.nw.solve("offdesign", design_path=design_state, init_only=True)
        assert setup.e2.E.val_SI == approx(70e3)
