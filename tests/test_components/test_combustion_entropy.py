# -*- coding: utf-8

"""Module for testing the entropy balance of combustion components.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_combustion_entropy.py

SPDX-License-Identifier: MIT
"""
import math

import CoolProp.CoolProp as CP
from pytest import approx
from pytest import fixture
from pytest import mark

from tespy.components import CombustionChamber
from tespy.components import CombustionEngine
from tespy.components import DiabaticCombustionChamber
from tespy.components import PowerSink
from tespy.components import Sink
from tespy.components import Source
from tespy.connections import Connection
from tespy.connections import PowerConnection
from tespy.networks import Network
from tespy.tools.fluid_properties import CoolPropWrapper
from tespy.tools.fluid_properties import s_mix_pT
from tespy.tools.global_vars import COMBUSTION_FLUIDS

AIR = {"N2": 0.7556, "O2": 0.2315, "Ar": 0.0129}
T_REF = 298.15
P_REF = 1e5


@fixture
def register_fuel():
    """Register fuels for one test and restore the global registry after."""
    registered = dict(COMBUSTION_FLUIDS.fluids)
    yield COMBUSTION_FLUIDS.add_fluid
    COMBUSTION_FLUIDS.fluids = registered


def _chamber_network(cls, fuel, **specs):
    nw = Network(iterinfo=False)
    nw.units.set_defaults(temperature="degC", pressure="bar")
    chamber = cls("chamber")
    c1 = Connection(Source("air"), "out1", chamber, "in1", label="air")
    c2 = Connection(Source("fuel"), "out1", chamber, "in2", label="fuel")
    c3 = Connection(chamber, "out1", Sink("flue gas"), "in1", label="fluegas")
    nw.add_conns(c1, c2, c3)
    c1.set_attr(p=1, T=25, fluid=AIR)
    c2.set_attr(T=25, fluid=fuel)
    if cls is DiabaticCombustionChamber:
        c2.set_attr(p=1)
        chamber.set_attr(pr=1, eta=1)
    chamber.set_attr(**specs)
    return nw, chamber, c1, c2, c3


def _fluid_data(fluids):
    return {
        fluid: {"mass_fraction": x, "wrapper": CoolPropWrapper(fluid)}
        for fluid, x in fluids.items()
    }


def test_forced_gas_entropy_equals_ideal_without_condensation():
    dry = _fluid_data({"N2": 0.75, "O2": 0.15, "CO2": 0.1})
    humid = _fluid_data({"N2": 0.75, "CO2": 0.15, "H2O": 0.1})
    assert s_mix_pT(P_REF, T_REF, dry, "forced-gas") == approx(
        s_mix_pT(P_REF, T_REF, dry, "ideal")
    )
    assert s_mix_pT(P_REF, 400, humid, "forced-gas") == approx(
        s_mix_pT(P_REF, 400, humid, "ideal")
    )


def test_forced_gas_entropy_is_continuous_at_dew_point():
    """Below the dew point the water stays a gas at its partial pressure."""
    humid = _fluid_data({"N2": 0.75, "CO2": 0.15, "H2O": 0.1})
    molar_fraction = (0.1 / 0.018015) / (
        0.75 / 0.028013 + 0.15 / 0.04401 + 0.1 / 0.018015
    )
    T_dew = CP.PropsSI("T", "P", P_REF * molar_fraction, "Q", 1, "H2O")

    above = s_mix_pT(P_REF, T_dew + 0.01, humid, "forced-gas")
    below = s_mix_pT(P_REF, T_dew - 0.01, humid, "forced-gas")
    assert below < above
    assert below == approx(above, rel=1e-4)

    # the heat capacity of the gaseous mixture is about 1.1 kJ/kgK
    at_reference = s_mix_pT(P_REF, T_REF, humid, "forced-gas")
    assert above - at_reference == approx(
        1100 * math.log(T_dew / T_REF), rel=0.05
    )


@mark.parametrize("cls", [CombustionChamber, DiabaticCombustionChamber])
@mark.parametrize("fuel", ["CH4", "nDodecane"])
def test_entropy_balance_of_chamber(cls, fuel):
    """All inlets are at reference state: the heat of combustion heats the
    flue gas from reference to outlet temperature."""
    nw, chamber, c1, c2, c3 = _chamber_network(cls, {fuel: 1}, lamb=2)
    c2.set_attr(m=1)
    nw.solve("design")
    nw.assert_convergence()
    chamber.entropy_balance()

    assert chamber.S_irr == 0
    assert chamber.S_comb == approx(c3.m.val_SI * (
        c3.s.val_SI - s_mix_pT(P_REF, T_REF, c3.fluid_data, "forced-gas")
    ))
    assert chamber.T_mcomb == approx(chamber.ti.val_SI / chamber.S_comb)
    T_logmean = (c3.T.val_SI - T_REF) / math.log(c3.T.val_SI / T_REF)
    assert chamber.T_mcomb == approx(T_logmean, rel=0.1)


def test_entropy_balance_with_fuel_vapour(register_fuel):
    """The reference state of the fuel is the pure fuel at 25 °C and 1 bar,
    as in the energy balance."""
    register_fuel("n-Hexane", hf=-198.7)
    nw, chamber, c1, c2, c3 = _chamber_network(
        CombustionChamber, {"n-Hexane": 0.2, "N2": 0.8}
    )
    c1.set_attr(m=20)
    c2.set_attr(m=1)
    nw.solve("design")
    nw.assert_convergence()
    chamber.entropy_balance()

    molar_fraction = (0.2 / 0.086175) / (0.2 / 0.086175 + 0.8 / 0.028013)
    s_vapour = CP.PropsSI("S", "T", T_REF, "P", P_REF * molar_fraction, "n-Hexane")
    s_liquid = CP.PropsSI("S", "T", T_REF, "P", P_REF, "n-Hexane")
    expected = c3.m.val_SI * (
        c3.s.val_SI - s_mix_pT(P_REF, T_REF, c3.fluid_data, "forced-gas")
    ) - 0.2 * (s_vapour - s_liquid)
    assert chamber.S_comb == approx(expected, rel=1e-4)


def test_entropy_balance_of_engine():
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

    engine.set_attr(pr1=0.99, pr2=0.99, lamb=2, ti=1e6)
    c1.set_attr(p=5, T=25, fluid=AIR)
    c2.set_attr(T=25, fluid={"CH4": 1})
    c4.set_attr(p=3, T=60, m=50, fluid={"H2O": 1})
    c5.set_attr(p=3, T=80, m=50, fluid={"H2O": 1})
    nw.solve("design")
    nw.assert_convergence()
    engine.entropy_balance()

    S_Qcomb = c3.m.val_SI * (
        c3.s.val_SI - s_mix_pT(P_REF, T_REF, c3.fluid_data, "forced-gas")
    ) - sum(
        c.m.val_SI * (
            c.s.val_SI - s_mix_pT(P_REF, T_REF, c.fluid_data, "forced-gas")
        ) for c in [c1, c2]
    )
    assert engine.S_Qcomb == approx(S_Qcomb)
    assert engine.S_comb > engine.S_Qcomb
    assert engine.T_mcomb == approx(engine.ti.val_SI / engine.S_comb)
    assert T_REF < engine.T_mcomb < 3000
    assert engine.S_irr > 0
