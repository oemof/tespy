# -*- coding: utf-8

"""Module for testing fluid properties of gas mixtures.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_tools/test_fluid_properties/test_humid_mixtures.py

SPDX-License-Identifier: MIT
"""
from pytest import approx
from pytest import fixture
from pytest import mark
from scipy.optimize import brentq

from tespy.tools.fluid_properties import CoolPropWrapper
from tespy.tools.fluid_properties import T_mix_ph
from tespy.tools.fluid_properties import h_mix_pT
from tespy.tools.fluid_properties import v_mix_pT
from tespy.tools.fluid_properties import viscosity_mix_pT
from tespy.tools.fluid_properties.mixtures import cond_check


def build_fluid_data(composition):
    return {
        fluid: {"mass_fraction": x, "wrapper": CoolPropWrapper(fluid, "HEOS")}
        for fluid, x in composition.items()
    }


@fixture
def flue_gas():
    return build_fluid_data({"N2": 0.72, "CO2": 0.18, "O2": 0.05, "H2O": 0.05})


@fixture
def humid_gas():
    return build_fluid_data({"air": 0.75, "H2O": 0.25})


def make_p_sat_and_pp_water_equal(x, fluid_data):
    _, _, _, _, p_sat, pp_water = cond_check(1e5, x, fluid_data, "water")
    return p_sat - pp_water


def test_humid_air_at_saturation():
    fluid_data = build_fluid_data({"air": 0.8, "water": 0.2})

    temperature = brentq(make_p_sat_and_pp_water_equal, 330, 350, fluid_data)
    assert temperature == approx(341.2075)

    p = 1e5
    h = h_mix_pT(p, temperature, fluid_data, "ideal-cond")
    assert T_mix_ph(p, h, fluid_data, "ideal-cond") == approx(temperature)


def test_v_mix_ideal_cond_liquid_fraction_negligible_volume():
    """With 1 % liquid water the specific volume must stay close to the one
    of dry air, because the liquid takes up a negligible share of the volume.
    """
    p = 1e5
    T = 285.0
    fluid_data = build_fluid_data({"air": 0.99, "water": 0.01})
    fluid_data_dry = build_fluid_data({"air": 1.0})

    _, _, mass_liquid, _, _, _ = cond_check(p, T, fluid_data, "water")
    assert mass_liquid > 0

    v_dry = v_mix_pT(p, T, fluid_data_dry, "ideal")
    v_cond = v_mix_pT(p, T, fluid_data, "ideal-cond")
    assert v_cond == approx(v_dry, rel=0.05)


@mark.parametrize("mixing_rule", ["ideal", "ideal-cond"])
@mark.parametrize("T", [285.0, 315.0, 350.0, 370.0])
def test_viscosity_water_vapor_below_boiling_point(flue_gas, mixing_rule, T):
    """The viscosity of the mixture must be between those of its gaseous
    components, the water must not contribute as a liquid."""
    p = 1e5
    components = [
        data["wrapper"].viscosity_pT(p, T)
        for fluid, data in flue_gas.items() if fluid != "H2O"
    ]
    water = flue_gas["H2O"]["wrapper"]
    components.append(water.viscosity_pQ(water.p_sat(T), 1))

    viscosity = viscosity_mix_pT(p, T, flue_gas, mixing_rule)
    assert min(components) < viscosity < max(components)


@mark.parametrize("mixing_rule", ["ideal", "ideal-cond"])
def test_viscosity_continuous_at_boiling_point(flue_gas, mixing_rule):
    p = 1e5
    T_sat = flue_gas["H2O"]["wrapper"].T_sat(p)

    below = viscosity_mix_pT(p, T_sat - 0.01, flue_gas, mixing_rule)
    above = viscosity_mix_pT(p, T_sat + 0.01, flue_gas, mixing_rule)
    assert below == approx(above, rel=1e-3)


@mark.parametrize("T", [285.0, 300.0, 330.0])
def test_viscosity_ideal_cond_gas_phase_only(humid_gas, T):
    """With condensation the viscosity is the one of the saturated gas phase,
    the liquid water is neglected."""
    p = 1e5
    mass_fractions_gas, _, mass_liquid, _, _, _ = cond_check(
        p, T, humid_gas, "H2O"
    )
    assert mass_liquid > 0.01

    gas_phase = {
        fluid: {**data, "mass_fraction": mass_fractions_gas[fluid]}
        for fluid, data in humid_gas.items()
    }
    viscosity = viscosity_mix_pT(p, T, humid_gas, "ideal-cond")
    assert viscosity == approx(viscosity_mix_pT(p, T, gas_phase, "ideal"))
    assert viscosity == approx(
        viscosity_mix_pT(p, T, humid_gas, "humidair"), rel=5e-3
    )


def test_viscosity_ideal_cond_equal_to_ideal_without_condensation(humid_gas):
    p = 1e5
    T = 360
    viscosity = viscosity_mix_pT(p, T, humid_gas, "ideal-cond")
    assert viscosity == approx(viscosity_mix_pT(p, T, humid_gas, "ideal"))


def test_viscosity_ideal_cond_continuous_at_dew_point(humid_gas):
    p = 1e5
    water = humid_gas["H2O"]["wrapper"]
    _, _, _, _, _, pp_water = cond_check(p, 400, humid_gas, "H2O")
    T_dew = water.T_sat(pp_water)

    below = viscosity_mix_pT(p, T_dew - 0.01, humid_gas, "ideal-cond")
    above = viscosity_mix_pT(p, T_dew + 0.01, humid_gas, "ideal-cond")
    assert below == approx(above, rel=1e-3)
