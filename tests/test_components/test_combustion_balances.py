# -*- coding: utf-8

"""Module for testing mass and energy balances of combustion components.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_combustion_balances.py

SPDX-License-Identifier: MIT
"""
import logging
from types import SimpleNamespace

import CoolProp.CoolProp as CP
from pytest import approx
from pytest import fixture
from pytest import mark
from pytest import raises

from tespy.components import CombustionChamber
from tespy.components import CombustionEngine
from tespy.components import DiabaticCombustionChamber
from tespy.components import PowerSink
from tespy.components import Sink
from tespy.components import Source
from tespy.connections import Connection
from tespy.connections import PowerConnection
from tespy.networks import Network
from tespy.tools.fluid_properties import h_mix_pT
from tespy.tools.global_vars import COMBUSTION_FLUIDS
from tespy.tools.helpers import TESPyComponentError

AIR = {"N2": 0.7556, "O2": 0.2315, "Ar": 0.0129}
# formation enthalpy of nitric oxide in J/mol
HF_NO = 90.3e3


@fixture
def register_fuel():
    """Register fuels for one test and restore the global registry after."""
    registered = dict(COMBUSTION_FLUIDS.fluids)
    yield COMBUSTION_FLUIDS.add_fluid
    COMBUSTION_FLUIDS.fluids = registered


def _chamber_network(cls, fuel, air=AIR, **specs) -> SimpleNamespace:
    nw = Network(iterinfo=False)
    nw.units.set_defaults(temperature="degC", pressure="bar")
    chamber = cls("chamber")
    c1 = Connection(Source("air"), "out1", chamber, "in1", label="air")
    c2 = Connection(Source("fuel"), "out1", chamber, "in2", label="fuel")
    c3 = Connection(chamber, "out1", Sink("flue gas"), "in1", label="fluegas")
    nw.add_conns(c1, c2, c3)
    c1.set_attr(p=1, T=25, fluid=air)
    c2.set_attr(T=25, fluid=fuel)
    if cls is DiabaticCombustionChamber:
        c2.set_attr(p=1)
        chamber.set_attr(pr=1, eta=1)
    chamber.set_attr(**specs)
    return SimpleNamespace(
        nw=nw, chamber=chamber, air=c1, fuel=c2, fluegas=c3
    )


def _engine_network(fuel, T, **specs) -> SimpleNamespace:
    nw = Network(iterinfo=False)
    nw.units.set_defaults(temperature="degC", pressure="bar")
    engine = CombustionEngine("engine")
    c1 = Connection(Source("air"), "out1", engine, "in3", label="air")
    c2 = Connection(Source("fuel"), "out1", engine, "in4", label="fuel")
    c3 = Connection(engine, "out3", Sink("flue gas"), "in1", label="fluegas")
    c4 = Connection(Source("water 1"), "out1", engine, "in1", label="w1")
    c5 = Connection(Source("water 2"), "out1", engine, "in2", label="w2")
    c6 = Connection(engine, "out1", Sink("water sink 1"), "in1", label="w3")
    c7 = Connection(engine, "out2", Sink("water sink 2"), "in1", label="w4")
    e1 = PowerConnection(engine, "power", PowerSink("grid"), "power")
    nw.add_conns(c1, c2, c3, c4, c5, c6, c7, e1)

    engine.set_attr(pr1=0.99, pr2=0.99, lamb=2, ti=1e6, **specs)
    c1.set_attr(p=5, T=T, fluid=AIR)
    c2.set_attr(T=T, fluid=fuel)
    c4.set_attr(p=3, T=60, m=50, fluid={"H2O": 1})
    c5.set_attr(p=3, T=80, m=50, fluid={"H2O": 1})
    return SimpleNamespace(
        nw=nw, engine=engine, air=c1, fuel=c2, fluegas=c3
    )


def _atoms(connections):
    """Molar flow of every chemical element over the connections."""
    atoms = {}
    for c in connections:
        for fluid, data in c.fluid_data.items():
            molar_flow = (
                c.m.val_SI * data["mass_fraction"]
                / data["wrapper"]._molar_mass
            )
            # nitric oxide is not a CoolProp fluid
            formula = "N_{1}O_{1}" if fluid == "NO" else (
                CP.get_fluid_param_string(fluid, "formula")
            )
            for part in formula.split("}"):
                if part:
                    element, number = part.split("_{")
                    atoms[element] = (
                        atoms.get(element, 0) + molar_flow * int(number)
                    )
    return atoms


def _enthalpy_flow(connections):
    """Enthalpy flow relative to 25 °C with gaseous water."""
    return sum(
        c.m.val_SI * (
            c.h.val_SI
            - h_mix_pT(1e5, 298.15, c.fluid_data, mixing_rule="forced-gas")
        ) for c in connections
    )


def _no_formation_heat(inlets, outlet):
    M = outlet.fluid_data["NO"]["wrapper"]._molar_mass
    m_NO = outlet.m.val_SI * outlet.fluid.val["NO"] - sum(
        c.m.val_SI * c.fluid.val.get("NO", 0) for c in inlets
    )
    return m_NO / M * HF_NO


def test_fuel_with_other_elements_is_rejected(register_fuel):
    """Only C, H and O have reaction products in the combustion model."""
    register_fuel("Ammonia", hf=-45.9)
    setup: SimpleNamespace = _chamber_network(
        CombustionChamber, {"Ammonia": 1}, lamb=2
    )
    setup.fuel.set_attr(m=1)
    with raises(TESPyComponentError, match="Ammonia"):
        setup.nw.solve("design")


@mark.parametrize("fuel", [
    {"Dichloroethane": 1}, {"Dichloroethane": 0.5, "CH4": 0.5}
])
def test_dichloroethane_is_rejected(fuel):
    setup: SimpleNamespace = _chamber_network(
        CombustionChamber, fuel, lamb=2
    )
    setup.fuel.set_attr(m=1)
    with raises(TESPyComponentError, match="Dichloroethane.*Cl"):
        setup.nw.solve("design")


def test_dodecane_lower_heating_value_of_liquid_fuel():
    """n-dodecane is a liquid at 25 °C and 1 bar."""
    setup: SimpleNamespace = _chamber_network(
        CombustionChamber, {"nDodecane": 1}, lamb=3
    )
    setup.fuel.set_attr(m=1)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    LHV = setup.chamber.fuels["nDodecane"]["LHV"]
    assert LHV == approx(44.12e6, rel=1e-3)


def test_fuel_vapour_carries_evaporation_enthalpy(register_fuel):
    """The same reactants release the same heat however they are fed.

    1 kg/s of a nitrogen stream with 20 % n-hexane vapour compared to
    0.2 kg/s of liquid n-hexane with the nitrogen in the air stream: the
    flue gas differs by the evaporation enthalpy of the fuel only.
    """
    register_fuel("n-Hexane", hf=-198.7)
    m_air = 20
    results = []
    for fuel, m_fuel, air, m_oxidizer in [
            ({"n-Hexane": 0.2, "N2": 0.8}, 1, AIR, m_air),
            (
                {"n-Hexane": 1}, 0.2,
                {
                    "N2": (AIR["N2"] * m_air + 0.8) / (m_air + 0.8),
                    "O2": AIR["O2"] * m_air / (m_air + 0.8),
                    "Ar": AIR["Ar"] * m_air / (m_air + 0.8),
                },
                m_air + 0.8
            ),
        ]:
        setup: SimpleNamespace = _chamber_network(
            CombustionChamber, fuel, air=air
        )
        setup.air.set_attr(m=m_oxidizer)
        setup.fuel.set_attr(m=m_fuel)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        fluegas = setup.fluegas
        results.append(
            (fluegas.m.val_SI, fluegas.h.val_SI, dict(fluegas.fluid.val))
        )

    (m_vapour, h_vapour, x_vapour), (m_liquid, h_liquid, x_liquid) = results
    assert m_vapour == approx(m_liquid)
    assert x_vapour == approx(x_liquid, rel=1e-6)

    dh_vap = (
        CP.PropsSI("H", "T", 298.15, "Q", 1, "n-Hexane")
        - CP.PropsSI("H", "T", 298.15, "Q", 0, "n-Hexane")
    )
    assert (h_vapour - h_liquid) * m_vapour == approx(0.2 * dh_vap, rel=1e-2)


@mark.parametrize("cls", [CombustionChamber, DiabaticCombustionChamber])
def test_nitric_oxide_mass_and_element_balance(cls):
    f_nox = 0.01
    setup: SimpleNamespace = _chamber_network(
        cls, {"CH4": 1}, lamb=2, f_nox=f_nox
    )
    setup.fuel.set_attr(m=1)
    setup.nw.solve("design")
    setup.nw.assert_convergence()

    fluegas = setup.fluegas
    assert sum(fluegas.fluid.val.values()) == approx(1, abs=1e-9)
    m_in = setup.air.m.val_SI + setup.fuel.m.val_SI
    assert fluegas.m.val_SI * fluegas.fluid.val["NO"] == approx(m_in * f_nox)

    atoms_in = _atoms([setup.air, setup.fuel])
    atoms_out = _atoms([setup.fluegas])
    # the molar mass of NO comes from a different back end
    assert atoms_out == approx(atoms_in, rel=1e-6)


def _f_nox_warnings(caplog):
    return [
        record.getMessage() for record in caplog.records
        if record.levelno == logging.WARNING and "f_nox" in record.getMessage()
    ]


def test_nitric_oxide_limited_by_excess_oxygen(caplog):
    """With too little excess oxygen less NO than specified is formed."""
    setup: SimpleNamespace = _chamber_network(
        CombustionChamber, {"CH4": 1}, lamb=1.02, f_nox=0.05
    )
    setup.fuel.set_attr(m=1)
    with caplog.at_level(logging.WARNING, logger="TESPyLogger"):
        setup.nw.solve("design")
    assert setup.nw.status == 1

    fluegas = setup.fluegas
    m_in = setup.air.m.val_SI + setup.fuel.m.val_SI
    assert fluegas.m.val_SI * fluegas.fluid.val["NO"] < 0.5 * m_in * 0.05
    assert fluegas.fluid.val["O2"] == approx(0, abs=1e-9)
    assert sum(fluegas.fluid.val.values()) == approx(1, abs=1e-9)
    assert len(_f_nox_warnings(caplog)) == 1
    assert setup.chamber.label in _f_nox_warnings(caplog)[0]


def test_nitric_oxide_as_specified_does_not_warn(caplog):
    setup: SimpleNamespace = _chamber_network(
        CombustionChamber, {"CH4": 1}, lamb=2, f_nox=0.01
    )
    setup.fuel.set_attr(m=1)
    with caplog.at_level(logging.WARNING, logger="TESPyLogger"):
        setup.nw.solve("design")
    assert setup.nw.status == 0
    assert _f_nox_warnings(caplog) == []


@mark.parametrize("cls", [CombustionChamber, DiabaticCombustionChamber])
def test_nitric_oxide_formation_enthalpy_in_energy_balance(cls):
    setup: SimpleNamespace = _chamber_network(
        cls, {"CH4": 1}, lamb=2, f_nox=0.01
    )
    setup.fuel.set_attr(m=1)
    setup.nw.solve("design")
    setup.nw.assert_convergence()

    inlets = [setup.air, setup.fuel]
    balance = (
        _enthalpy_flow(inlets) - _enthalpy_flow([setup.fluegas])
        + setup.chamber.ti.val_SI - _no_formation_heat(inlets, setup.fluegas)
    )
    assert balance == approx(0, abs=1e-6 * setup.chamber.ti.val_SI)
    if cls is DiabaticCombustionChamber:
        assert setup.chamber.eta.val_SI == approx(1)


def test_nitric_oxide_formation_enthalpy_in_engine():
    setup: SimpleNamespace = _engine_network(
        {"CO2": 0.04, "CH4": 0.96}, 30, f_nox=0.01
    )
    setup.nw.solve("design")
    setup.nw.assert_convergence()

    engine = setup.engine
    fluegas = setup.fluegas
    inlets = [setup.air, setup.fuel]
    assert fluegas.fluid.val["NO"] * fluegas.m.val_SI == approx(
        (setup.air.m.val_SI + setup.fuel.m.val_SI) * 0.01
    )
    balance = (
        _enthalpy_flow(inlets) - _enthalpy_flow([fluegas])
        + engine.ti.val_SI - _no_formation_heat(inlets, fluegas)
        + engine.Q1.val_SI + engine.Q2.val_SI
        + engine.P.val_SI + engine.Qloss.val_SI
    )
    assert balance == approx(0, abs=1e-6 * engine.ti.val_SI)
