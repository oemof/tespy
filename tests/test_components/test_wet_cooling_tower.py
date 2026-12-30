# -*- coding: utf-8

"""Module for testing component WetCoolingTower.


This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_wet_cooling_tower.py

SPDX-License-Identifier: MIT
"""

import logging

from CoolProp.CoolProp import HAPropsSI
from pytest import approx
from pytest import fixture
from pytest import mark
from pytest import raises

from tespy.components import Condenser
from tespy.components import Merge
from tespy.components import Pump
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Splitter
from tespy.components import WetCoolingTower
from tespy.connections import Connection
from tespy.connections import HAConnection
from tespy.networks import Network
from tespy.tools.helpers import TESPyNetworkError


@fixture()
def cooling_tower_network():
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        pressure="bar",
        pressure_difference="bar",
        temperature="degC",
        heat="MW",
    )
    ct = WetCoolingTower("cooling tower")
    cw_in = Connection(Source("water in"), "out1", ct, "in1", label="cw_in")
    cw_out = Connection(ct, "out1", Sink("water out"), "in1", label="cw_out")
    air_in = HAConnection(Source("air in"), "out1", ct, "in2", label="air_in")
    air_out = HAConnection(ct, "out2", Sink("air out"), "in1", label="air_out")
    nw.add_conns(cw_in, cw_out, air_in, air_out)
    return nw, ct, cw_in, cw_out, air_in, air_out


def _assert_tower_balances(ct, cw_in, cw_out, air_in, air_out):
    assert air_in.m.val_SI == approx(air_out.m.val_SI, rel=1e-10)
    assert air_in.p.val_SI == approx(air_out.p.val_SI, rel=1e-10)
    assert cw_in.fluid.val == approx(cw_out.fluid.val, abs=1e-12)

    m_evap_water = cw_in.m.val_SI - cw_out.m.val_SI
    m_evap_air = air_in.m.val_SI * (air_out.w.val_SI - air_in.w.val_SI)
    assert m_evap_water == approx(m_evap_air, rel=1e-6)
    assert ct.m_evap.val_SI == approx(m_evap_water, rel=1e-8)

    h_in = cw_in.m.val_SI * cw_in.h.val_SI + air_in.m.val_SI * air_in.h.val_SI
    h_out = (
        cw_out.m.val_SI * cw_out.h.val_SI + air_out.m.val_SI * air_out.h.val_SI
    )
    assert h_in == approx(h_out, rel=1e-6)

    q_water = cw_out.m.val_SI * cw_out.h.val_SI - cw_in.m.val_SI * cw_in.h.val_SI
    q_air = (
        air_out.m.val_SI * air_out.h.val_SI - air_in.m.val_SI * air_in.h.val_SI
    )
    assert ct.Q.val_SI == approx(q_water, rel=1e-8)
    assert ct.Q.val_SI == approx(-q_air, rel=1e-6)
    assert ct.pr1.val_SI == approx(cw_out.p.val_SI / cw_in.p.val_SI, rel=1e-8)
    assert ct.dp1.val_SI == approx(cw_in.p.val_SI - cw_out.p.val_SI, abs=1e-4)

    T_wb = HAPropsSI(
        "B", "P", air_in.p.val_SI, "T", air_in.T.val_SI, "W", air_in.w.val_SI
    )
    assert ct.td_wb.val_SI == approx(cw_out.T.val_SI - T_wb, abs=1e-6)


@mark.parametrize("block_solve", [False, True])
def test_standalone_design_balances(cooling_tower_network, block_solve):
    nw, ct, cw_in, cw_out, air_in, air_out = cooling_tower_network
    cw_in.set_attr(fluid={"water": 1}, m=100, p=2, T=35)
    cw_out.set_attr(p=1.013, T=20)
    air_in.set_attr(
        p=1.013,
        T=15,
        r=0.5,
        fluid0={"air": 0.99, "water": 0.01},
        fluid_balance=True,
    )
    air_out.set_attr(T=28, r=1, fluid_balance=True)

    nw.solve("design", block_solve_fluid_composition=block_solve)
    nw.assert_convergence()

    _assert_tower_balances(ct, cw_in, cw_out, air_in, air_out)
    assert ct.m_evap.val_SI > 0
    assert ct.Q.val_SI < 0
    assert cw_out.m.val_SI < cw_in.m.val_SI
    assert air_out.w.val_SI > air_in.w.val_SI


def test_sub_dry_bulb_cooling_with_wet_bulb_approach(cooling_tower_network):
    """Cooling water outlet can be cooled below dry-bulb ambient air
    temperature while staying above the air inlet wet-bulb temperature."""
    nw, ct, cw_in, cw_out, air_in, air_out = cooling_tower_network
    cw_in.set_attr(fluid={"water": 1}, m=100, p=1.5, T=35)
    cw_out.set_attr(p=1.013)
    air_in.set_attr(
        p=1.013,
        T=35,
        r=0.2,
        fluid0={"air": 0.99, "water": 0.01},
        fluid_balance=True,
    )
    air_out.set_attr(T=30, r=1, fluid_balance=True)
    ct.set_attr(td_wb=5)

    nw.solve("design")
    nw.assert_convergence()

    _assert_tower_balances(ct, cw_in, cw_out, air_in, air_out)
    assert cw_out.T.val < air_in.T.val
    assert ct.td_wb.val == approx(5.0, abs=1e-5)


def test_td_wb_with_enthalpy_specified_air_inlet(cooling_tower_network):
    """Evaluate air inlet wet-bulb temperature from state when air_in.T is
    not directly specified."""
    nw, ct, cw_in, cw_out, air_in, air_out = cooling_tower_network
    w_in = HAPropsSI("W", "P", 1.013e5, "T", 288.15, "RH", 0.5)
    h_in = HAPropsSI("H", "P", 1.013e5, "T", 288.15, "W", w_in)
    T_wb = HAPropsSI("B", "P", 1.013e5, "T", 288.15, "W", w_in)

    cw_in.set_attr(fluid={"water": 1}, m=100, p=2, T=35)
    cw_out.set_attr(p=1.013)
    air_in.set_attr(p=1.013, h=h_in, w=w_in)
    air_out.set_attr(T=28, r=1, fluid_balance=True)
    ct.set_attr(td_wb=6)

    nw.solve("design")
    nw.assert_convergence()

    _assert_tower_balances(ct, cw_in, cw_out, air_in, air_out)
    assert cw_out.T.val_SI == approx(T_wb + 6.0, abs=1e-4)


def test_parameter_specification_switches(cooling_tower_network):
    """Verify Q, m_evap, pr1, dp1, and fixed dry air mass flow
    specifications recover consistent physical solutions."""
    nw, ct, cw_in, cw_out, air_in, air_out = cooling_tower_network
    cw_in.set_attr(fluid={"water": 1}, m=100, p=2, T=35)
    cw_out.set_attr(p=1.0, T=20)
    air_in.set_attr(p=1.013, T=15, w=0.005)
    air_out.set_attr(T=28, r=1, fluid_balance=True)

    nw.solve("design")
    nw.assert_convergence()
    ref_m_in = cw_in.m.val_SI
    ref_m_air = air_in.m.val_SI
    ref_Q = ct.Q.val
    ref_m_evap = ct.m_evap.val
    ref_T_air_out = air_out.T.val

    # Specify Q instead of cooling water mass flow
    cw_in.set_attr(m=None)
    ct.set_attr(Q=ref_Q)
    nw.solve("design")
    nw.assert_convergence()
    assert cw_in.m.val_SI == approx(ref_m_in, rel=1e-5)

    # Specify m_evap instead of Q
    ct.set_attr(Q=None, m_evap=ref_m_evap)
    nw.solve("design")
    nw.assert_convergence()
    assert cw_in.m.val_SI == approx(ref_m_in, rel=1e-5)

    # Specify pr1 instead of cw_out.p
    ct.set_attr(m_evap=None, pr1=0.5)
    cw_in.set_attr(m=100)
    cw_out.set_attr(p=None)
    nw.solve("design")
    nw.assert_convergence()
    assert cw_out.p.val == approx(1.0, rel=1e-6)

    # Specify dp1 instead of pr1
    ct.set_attr(pr1=None, dp1=1.0)
    nw.solve("design")
    nw.assert_convergence()
    assert cw_out.p.val == approx(1.0, rel=1e-6)

    # Specify air dry mass flow and solve for saturated air outlet temperature
    air_out.set_attr(T=None)
    air_in.set_attr(m=ref_m_air)
    nw.solve("design")
    nw.assert_convergence()
    assert air_out.T.val == approx(ref_T_air_out, abs=1e-4)


def test_fluid_aliases(cooling_tower_network):
    """CoolProp aliases such as H2O and Air work on both streams."""
    nw, ct, cw_in, cw_out, air_in, air_out = cooling_tower_network
    cw_in.set_attr(fluid={"H2O": 1}, m=50, p=1.5, T=32)
    cw_out.set_attr(p=1.013, T=20)
    air_in.set_attr(
        p=1.013,
        T=15,
        r=0.5,
        fluid0={"Air": 0.99, "H2O": 0.01},
        fluid_balance=True,
    )
    air_out.set_attr(T=26, r=1, fluid_balance=True)

    nw.solve("design")
    nw.assert_convergence()
    _assert_tower_balances(ct, cw_in, cw_out, air_in, air_out)


def test_bypass_mode(cooling_tower_network):
    """In bypass mode both streams pass through unchanged."""
    nw, ct, cw_in, cw_out, air_in, air_out = cooling_tower_network
    cw_in.set_attr(fluid={"water": 1}, m=100, p=1.5, T=30)
    air_in.set_attr(p=1.013, T=15, w=0.005, m=80)
    ct.set_attr(bypass=True)

    nw.solve("design")
    nw.assert_convergence()

    assert cw_out.m.val_SI == approx(cw_in.m.val_SI, rel=1e-10)
    assert cw_out.p.val_SI == approx(cw_in.p.val_SI, rel=1e-10)
    assert cw_out.T.val_SI == approx(cw_in.T.val_SI, abs=1e-6)
    assert air_out.m.val_SI == approx(air_in.m.val_SI, rel=1e-10)
    assert air_out.p.val_SI == approx(air_in.p.val_SI, rel=1e-10)
    assert air_out.T.val_SI == approx(air_in.T.val_SI, abs=1e-6)
    assert air_out.w.val_SI == approx(air_in.w.val_SI, abs=1e-10)
    assert ct.m_evap.val_SI == approx(0.0, abs=1e-9)
    assert ct.Q.val_SI == approx(0.0, abs=1e-6)


@mark.parametrize(
    "swap_port,match",
    [
        ("in1", "in1.*cooling water"),
        ("out1", "out1.*cooling water"),
        ("in2", "in2.*HAConnection"),
        ("out2", "out2.*HAConnection"),
    ],
)
def test_connection_type_validation(swap_port, match):
    nw = Network(iterinfo=False)
    ct = WetCoolingTower("cooling tower")
    cls_in1 = HAConnection if swap_port == "in1" else Connection
    cls_out1 = HAConnection if swap_port == "out1" else Connection
    cls_in2 = Connection if swap_port == "in2" else HAConnection
    cls_out2 = Connection if swap_port == "out2" else HAConnection

    c1 = cls_in1(Source("w_in"), "out1", ct, "in1")
    c2 = cls_out1(ct, "out1", Sink("w_out"), "in1")
    c3 = cls_in2(Source("a_in"), "out1", ct, "in2")
    c4 = cls_out2(ct, "out2", Sink("a_out"), "in1")
    nw.add_conns(c1, c2, c3, c4)

    with raises(TESPyNetworkError, match=match):
        nw.solve("design")


def test_below_wet_bulb_temperature_violates_bounds(
    cooling_tower_network, caplog
):
    """Cooling water below the air inlet wet-bulb temperature violates the
    non-negative td_wb bound."""
    nw, ct, cw_in, cw_out, air_in, air_out = cooling_tower_network
    cw_in.set_attr(fluid={"water": 1}, m=100, p=2, T=30)
    # Wet-bulb temperature at 25 degC, 80 % RH is ~22.3 degC; 15 degC is unphysical
    cw_out.set_attr(p=1.013, T=15)
    air_in.set_attr(
        p=1.013,
        T=25,
        r=0.8,
        fluid0={"air": 0.99, "water": 0.01},
        fluid_balance=True,
    )
    air_out.set_attr(T=28, r=1, fluid_balance=True)

    with caplog.at_level(logging.WARNING, logger="TESPyLogger"):
        nw.solve("design")
    assert ct.td_wb.val_SI < ct.td_wb.min_val
    assert any("Invalid value for td_wb" in rec.message for rec in caplog.records)


def test_condenser_cooling_tower_cycle_system():
    """System test coupling a steam condenser, cooling water pump, wet cooling
    tower, basin splitter (blowdown), and makeup water merge."""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        pressure="bar",
        pressure_difference="bar",
        temperature="degC",
        heat="MW",
    )

    cond = Condenser("condenser")
    merge = Merge("makeup merge")
    pump = Pump("cw pump")
    ct = WetCoolingTower("cooling tower")
    basin = Splitter("basin")

    steam_in = Connection(Source("steam"), "out1", cond, "in1", label="steam")
    cond_out = Connection(cond, "out1", Sink("condensate"), "in1", label="cond")
    cw1 = Connection(basin, "out1", cond, "in2", label="cw1")
    cw2 = Connection(cond, "out2", merge, "in1", label="cw2")
    makeup = Connection(Source("makeup"), "out1", merge, "in2", label="makeup")
    cw3 = Connection(merge, "out1", pump, "in1", label="cw3")
    cw4 = Connection(pump, "out1", ct, "in1", label="cw4")
    cw5 = Connection(ct, "out1", basin, "in1", label="cw5")
    blowdown = Connection(basin, "out2", Sink("blowdown"), "in1", label="bd")
    air_in = HAConnection(Source("air in"), "out1", ct, "in2", label="air_in")
    air_out = HAConnection(ct, "out2", Sink("air out"), "in1", label="air_out")
    nw.add_conns(
        steam_in, cond_out, cw1, cw2, makeup, cw3, cw4, cw5, blowdown,
        air_in, air_out,
    )

    steam_in.set_attr(fluid={"water": 1}, p=0.1, x=0.9, m=10)
    cond.set_attr(pr1=1, pr2=1)
    pump.set_attr(eta_s=0.85)
    cw1.set_attr(fluid={"water": 1}, p=1.013, T=20)
    cw2.set_attr(T=32)
    makeup.set_attr(fluid={"water": 1}, T=15)
    blowdown.set_attr(m=2.0)
    cw4.set_attr(p=2.0)
    air_in.set_attr(
        p=1.013,
        T=15,
        r=0.5,
        fluid0={"air": 0.99, "water": 0.01},
        fluid_balance=True,
    )
    air_out.set_attr(T=27, r=1, fluid_balance=True)

    nw.solve("design")
    nw.assert_convergence()

    _assert_tower_balances(ct, cw4, cw5, air_in, air_out)
    # Closed-loop water balance: makeup replaces blowdown plus evaporation
    assert makeup.m.val_SI == approx(
        blowdown.m.val_SI + ct.m_evap.val_SI, rel=1e-6
    )
    assert ct.m_evap.val_SI > 0
    assert cond.Q.val_SI < 0
    assert ct.Q.val_SI < 0
