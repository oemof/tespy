# -*- coding: utf-8

"""Tests of the phase boundary steps of the sectioned and the moving boundary
heat exchanger for mixtures whose mixing rule provides the phase and the saturation enthalpy,
e.g. the NH3-water working pair.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_sectioned_hx_mixture_phases.py

SPDX-License-Identifier: MIT
"""
import importlib.util
from types import SimpleNamespace

import numpy as np
from pytest import approx
from pytest import fixture
from pytest import mark

from tespy.components import MovingBoundaryHeatExchanger
from tespy.components import SectionedHeatExchanger
from tespy.components import Sink
from tespy.components import Source
from tespy.connections import Connection
from tespy.connections import SolutionConnection
from tespy.networks import Network
from tespy.tools.fluid_properties import T_mix_ph
from tespy.tools.fluid_properties import h_mix_pQ

pytestmark = mark.skipif(
    importlib.util.find_spec("teqp") is None, reason="teqp is not installed"
)

HEAT_EXCHANGER_CASES = [
    (SectionedHeatExchanger, {"num_sections": 4}),
    (SectionedHeatExchanger, {"num_sections": 10}),
    (MovingBoundaryHeatExchanger, {}),
]
HEAT_EXCHANGER_IDS = ["sectioned-4", "sectioned-10", "moving-boundary"]


def build_evaporator(component_class, kwargs):
    """Hot water heats NH3-water from subcooled liquid into the two-phase
    region at constant pressure. The pinch lies at the bubble point of the
    cold stream."""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(temperature="degC", pressure="bar")
    instance = component_class("evaporator", **kwargs)
    c1 = Connection(Source("hot in"), "out1", instance, "in1")
    c2 = Connection(instance, "out1", Sink("hot out"), "in1")
    c3 = SolutionConnection(
        Source("cold in"), "out1", instance, "in2", mixing_rule="nh3-water"
    )
    c4 = SolutionConnection(instance, "out2", Sink("cold out"), "in1")
    nw.add_conns(c1, c2, c3, c4)
    c1.set_attr(fluid={"water": 1}, p=5, T=120, m=1)
    c3.set_attr(xi=0.6, p=15, T=40, m=0.3)
    instance.set_attr(dp1=0, dp2=0, td_pinch=8)
    return SimpleNamespace(nw=nw, instance=instance, c1=c1, c2=c2, c3=c3, c4=c4)


def temperature_difference(setup, num_points=401):
    """Temperature difference of both streams on a fine grid of the heat
    flow, independent of the sections of the heat exchanger."""
    fraction = np.linspace(0, 1, num_points)
    c1, c2, c3, c4 = setup.c1, setup.c2, setup.c3, setup.c4
    h_hot = c2.h.val_SI + fraction * (c1.h.val_SI - c2.h.val_SI)
    h_cold = c3.h.val_SI + fraction * (c4.h.val_SI - c3.h.val_SI)
    T_hot = np.array([T_mix_ph(c1.p.val_SI, h, c1.fluid_data) for h in h_hot])
    T_cold = np.array([
        T_mix_ph(c3.p.val_SI, h, c3.fluid_data, c3.mixing_rule) for h in h_cold
    ])
    return T_hot - T_cold


@fixture
def build_network():
    return build_evaporator


@mark.parametrize(("component_class", "kwargs"), HEAT_EXCHANGER_CASES, ids=HEAT_EXCHANGER_IDS)
class TestMixturePhaseBoundaries:

    def test_pinch_at_bubble_point(self, build_network, component_class, kwargs):
        setup: SimpleNamespace = build_network(component_class, kwargs)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.c4.calc_phase() == "tp"
        assert temperature_difference(setup).min() == approx(8, abs=0.05)

    def test_bubble_point_is_a_step(self, build_network, component_class, kwargs):
        setup: SimpleNamespace = build_network(component_class, kwargs)
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        c3, c4 = setup.c3, setup.c4
        steps, zone_phases = setup.instance._moving_steps(1)
        h_bubble = h_mix_pQ(c3.p.val_SI, 0, c3.fluid_data, c3.mixing_rule)
        fraction = (h_bubble - c3.h.val_SI) / (c4.h.val_SI - c3.h.val_SI)
        assert zone_phases == [0, 1]
        assert steps == approx([0, fraction, 1])
