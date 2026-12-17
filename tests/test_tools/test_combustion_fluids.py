# -*- coding: utf-8

"""Module for testing the registry of combustion fluids.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_tools/test_combustion_fluids.py

SPDX-License-Identifier: MIT
"""
from types import SimpleNamespace

import pint
from pytest import approx
from pytest import fixture
from pytest import mark
from pytest import raises

from tespy.components import CombustionChamber
from tespy.components import Sink
from tespy.components import Source
from tespy.connections import Connection
from tespy.networks import Network
from tespy.tools.global_vars import COMBUSTION_FLUIDS


@fixture
def register_fuel():
    """Register fuels for one test and restore the global registry after."""
    registered = dict(COMBUSTION_FLUIDS.fluids)
    yield COMBUSTION_FLUIDS.add_fluid
    COMBUSTION_FLUIDS.fluids = registered


def _solved_chamber(fuel) -> SimpleNamespace:
    nw = Network(iterinfo=False)
    nw.units.set_defaults(temperature="degC", pressure="bar")
    chamber = CombustionChamber("chamber")
    c1 = Connection(Source("air"), "out1", chamber, "in1")
    c2 = Connection(Source("fuel"), "out1", chamber, "in2")
    c3 = Connection(chamber, "out1", Sink("flue gas"), "in1")
    nw.add_conns(c1, c2, c3)
    c1.set_attr(p=1, T=25, fluid={"N2": 0.7556, "O2": 0.2315, "Ar": 0.0129})
    c2.set_attr(m=1, T=25, fluid={fuel: 1})
    chamber.set_attr(lamb=3)
    nw.solve("design")
    nw.assert_convergence()
    return SimpleNamespace(nw=nw, chamber=chamber, air=c1, fuel=c2, fluegas=c3)


@mark.parametrize("value,unit", [
    (-277.6, "kJ/mol"), (-277600, "J/mol"), (-66.348, "kcal/mol")
])
def test_formation_enthalpy_as_quantity(register_fuel, value, unit):
    register_fuel("ethanol", hf=-277.6)
    setup: SimpleNamespace = _solved_chamber("ethanol")
    expected = setup.chamber.fuels["ethanol"]["LHV"]

    register_fuel("ethanol", hf=pint.UnitRegistry().Quantity(value, unit))
    hf = COMBUSTION_FLUIDS.fluids["ethanol"]["hf"]
    assert hf == approx(-277.6, rel=1e-4)
    setup: SimpleNamespace = _solved_chamber("ethanol")
    LHV = setup.chamber.fuels["ethanol"]["LHV"]
    assert LHV == approx(expected, rel=1e-4)


@mark.parametrize("value,unit", [
    (28.603e6, "J/kg"), (28.603, "MJ/kg"), (7.94528, "kWh/kg")
])
def test_lower_heating_value_as_quantity(register_fuel, value, unit):
    register_fuel("acetone", LHV=pint.UnitRegistry().Quantity(value, unit))
    assert COMBUSTION_FLUIDS.fluids["acetone"]["LHV"] == approx(28.603e6)
    setup: SimpleNamespace = _solved_chamber("acetone")
    assert setup.chamber.fuels["acetone"]["LHV"] == approx(28.603e6)
    assert setup.chamber.ti.val_SI == approx(28.603e6)


def test_quantity_of_network_registry(register_fuel):
    Q = Network().units.ureg.Quantity
    register_fuel("acetone", hf=Q(-248.4, "kJ/mol"), LHV=Q(28.603, "MJ/kg"))
    assert COMBUSTION_FLUIDS.fluids["acetone"] == {
        "hf": approx(-248.4), "LHV": approx(28.603e6)
    }


def test_plain_numbers_keep_their_units(register_fuel):
    register_fuel("ethanol", hf=-277.6)
    register_fuel("acetone", LHV=28.603e6)
    assert COMBUSTION_FLUIDS.fluids["ethanol"] == {"hf": -277.6, "LHV": None}
    assert COMBUSTION_FLUIDS.fluids["acetone"] == {"hf": None, "LHV": 28.603e6}


@mark.parametrize("kwargs", [
    {"hf": (-277.6, "kJ/kg")}, {"LHV": (28.603, "MJ/mol")}
])
def test_quantity_of_wrong_dimension(register_fuel, kwargs):
    ureg = pint.UnitRegistry()
    kwargs = {key: ureg.Quantity(*value) for key, value in kwargs.items()}
    with raises(pint.DimensionalityError):
        register_fuel("ethanol", **kwargs)
    assert "ethanol" not in COMBUSTION_FLUIDS.fluids


def test_fluid_without_data(register_fuel):
    with raises(ValueError, match="ethanol"):
        register_fuel("ethanol")
