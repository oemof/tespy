# -*- coding: utf-8

"""Module for testing components of type heat exchanger.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_heat_exchangers.py

SPDX-License-Identifier: MIT
"""
import math
import warnings

import numpy as np
import pytest
from CoolProp.CoolProp import PropsSI as PSI
from CoolProp.CoolProp import get_global_param_string
from pytest import approx
from pytest import fixture
from pytest import mark

from tespy.components import Condenser
from tespy.components import Desuperheater
from tespy.components import HeatExchanger
from tespy.components import HeatSink
from tespy.components import MovingBoundaryHeatExchanger
from tespy.components import NTUHeatExchanger
from tespy.components import ParabolicTrough
from tespy.components import ParallelFlowHeatExchanger
from tespy.components import Pipe
from tespy.components import SectionedHeatExchanger
from tespy.components import SimpleHeatExchanger
from tespy.components import Sink
from tespy.components import SolarCollector
from tespy.components import Source
from tespy.connections import Connection
from tespy.connections import HeatConnection
from tespy.networks import Network
from tespy.tools.fluid_properties import h_mix_pT


def _calc_Q(c1, c2):
    return c1.m.val_SI * (c2.h.val_SI - c1.h.val_SI)


def _calc_zeta(c1, c2):
    return (
        (c1.p.val_SI - c2.p.val_SI) * math.pi ** 2
        / (4 * c1.m.val_SI ** 2 * (c1.vol.val_SI + c2.vol.val_SI))
    )


def _calc_pr(c1, c2):
    return c2.p.val_SI / c1.p.val_SI


def _calc_dp(c1, c2):
    return c1.p.val_SI - c2.p.val_SI


def _calc_ttd_l(c2, c3):
    return c2.T.val_SI - c3.T.val_SI


def _calc_ttd_u(c1, c4):
    return c1.T.val_SI - c4.T.val_SI


def _calc_ttd_u_condenser(c1, c4):
    return c1.calc_T_sat() - c4.T.val_SI


def _calc_lmtd(ttd_u, ttd_l):
    return (ttd_l - ttd_u) / math.log(ttd_l / ttd_u)


def _calc_UA(Q, lmtd):
    return - Q / lmtd


def _calc_eff_hot(c1, c2, c3):
    h_at_T_in_cold = h_mix_pT(
        c2.p.val_SI, c3.T.val_SI, c2.fluid_data, c2.mixing_rule
    )
    return (c2.h.val_SI - c1.h.val_SI) / (h_at_T_in_cold - c1.h.val_SI)


def _calc_eff_cold(c3, c4, c1):
    h_at_T_in_hot = h_mix_pT(
        c4.p.val_SI, c1.T.val_SI, c4.fluid_data, c4.mixing_rule
    )
    return (c4.h.val_SI - c3.h.val_SI) / (h_at_T_in_hot - c3.h.val_SI)


@fixture
def heatexchanger_network(request):

    nw = Network()
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar",
        "temperature": "degC", "volumetric_flow": "m3/s"
    })

    inl1 = Source('inlet 1')
    outl1 = Sink('outlet 1')
    inl2 = Source('inlet 2')
    outl2 = Sink('outlet 2')
    instance = request.param('heat exchanger')

    c1 = Connection(inl1, 'out1', instance, 'in1', label='1')
    c2 = Connection(instance, 'out1', outl1, 'in1', label='2')
    c3 = Connection(inl2, 'out1', instance, 'in2', label='3')
    c4 = Connection(instance, 'out2', outl2, 'in1', label='4')

    nw.add_conns(c1, c2, c3, c4)

    return nw


@fixture
def heatexchanger_converged_network(heatexchanger_network):
    # rename for shorter variable name
    nw = heatexchanger_network

    c1, c2, c3, c4 = nw.get_conn(['1', '2', '3', '4'])
    instance = nw.get_comp('heat exchanger')

    c1.set_attr(T=120, p=1, fluid={'H2O': 1}, m=1)
    c2.set_attr(p=0.95)
    c3.set_attr(T=40, p=5, fluid={'Ar': 1})
    c4.set_attr(T=90, p=4.9)

    if type(instance) == HeatExchanger:
        c2.set_attr(T=105)

    nw.solve('design')
    nw.assert_convergence()

    return nw


class TestHeatExchanger:

    @mark.parametrize(
        'heatexchanger_network',
        [HeatExchanger, Condenser, Desuperheater],
        indirect=True
    )
    def test_postprocessing(self, heatexchanger_converged_network):
        # rename for shorter variable name
        nw = heatexchanger_converged_network

        c1, c2, c3, c4 = nw.get_conn(['1', '2', '3', '4'])
        instance = nw.get_comp('heat exchanger')

        assert approx(instance.Q.val) == _calc_Q(c1, c2)

        assert approx(instance.pr1.val) == _calc_pr(c1, c2)
        assert approx(instance.pr2.val) == _calc_pr(c3, c4)

        # this already utilizes SI values, it should be changed!
        assert approx(instance.dp1.val_SI) == _calc_dp(c1, c2)
        assert approx(instance.dp2.val_SI) == _calc_dp(c3, c4)

        assert approx(instance.zeta1_d4.val) == _calc_zeta(c1, c2)
        assert approx(instance.zeta2_d4.val) == _calc_zeta(c3, c4)

        assert approx(instance.ttd_l.val) == _calc_ttd_l(c2, c3)
        # this is not really beautiful
        if type(instance) == Condenser:
            assert approx(instance.ttd_u.val) == _calc_ttd_u_condenser(c1, c4)
        else:
            assert approx(instance.ttd_u.val) == _calc_ttd_u(c1, c4)

        assert instance.ttd_min.val == min(instance.ttd_l.val, instance.ttd_u.val)

        assert approx(instance.lmtd.val) == _calc_lmtd(instance.ttd_u.val, instance.ttd_l.val)
        assert approx(instance.UA.val) == _calc_UA(instance.Q.val, instance.lmtd.val)

        assert approx(instance.eff_hot.val) == _calc_eff_hot(c1, c2, c3)
        assert approx(instance.eff_cold.val) == _calc_eff_cold(c3, c4, c1)

        assert instance.eff_max.val == max(instance.eff_cold.val, instance.eff_hot.val)

    @mark.parametrize(
        'heatexchanger_network',
        [HeatExchanger, Condenser, Desuperheater],
        indirect=True
    )
    def test_pr1(self, heatexchanger_converged_network):
        nw = heatexchanger_converged_network

        c1, c2 = nw.get_conn(['1', '2'])
        instance = nw.get_comp('heat exchanger')

        pr = 0.95
        c2.set_attr(p=None)
        instance.set_attr(pr1=pr)

        nw.solve('design')
        nw.assert_convergence()

        assert approx(pr) == _calc_pr(c1, c2)

    @mark.parametrize(
        'heatexchanger_network',
        [HeatExchanger, Condenser, Desuperheater],
        indirect=True
    )
    def test_zeta1(self, heatexchanger_converged_network):
        nw = heatexchanger_converged_network

        c1, c2 = nw.get_conn(['1', '2'])
        instance = nw.get_comp('heat exchanger')

        zeta = 100
        c2.set_attr(p=None)
        instance.set_attr(zeta1_d4=zeta)

        nw.solve('design')
        nw.assert_convergence()

        assert approx(zeta) == _calc_zeta(c1, c2)

    @mark.parametrize(
        'heatexchanger_network',
        [HeatExchanger, Condenser, Desuperheater],
        indirect=True
    )
    def test_pr2(self, heatexchanger_converged_network):
        nw = heatexchanger_converged_network

        c3, c4 = nw.get_conn(['3', '4'])
        instance = nw.get_comp('heat exchanger')

        pr = 0.95
        c4.set_attr(p=None)
        instance.set_attr(pr2=pr)

        nw.solve('design')
        nw.assert_convergence()

        assert approx(pr) == _calc_pr(c3, c4)

    @mark.parametrize(
        'heatexchanger_network',
        [HeatExchanger, Condenser, Desuperheater],
        indirect=True
    )
    def test_zeta2(self, heatexchanger_converged_network):
        nw = heatexchanger_converged_network

        c3, c4 = nw.get_conn(['3', '4'])
        instance = nw.get_comp('heat exchanger')

        zeta = 100
        c4.set_attr(p=None)
        instance.set_attr(zeta2_d4=zeta)

        nw.solve('design')
        nw.assert_convergence()

        assert approx(zeta) == _calc_zeta(c3, c4)

class TestHeatExchangers:

    def setup_method(self):

        self.nw = Network()
        self.nw.units.set_defaults(**{
            "pressure": "bar", "pressure_difference": "bar",
            "temperature": "degC", "volumetric_flow": "m3/s"
        })
        self.inl1 = Source('inlet 1')
        self.outl1 = Sink('outlet 1')

    def setup_SimpleHeatExchanger_network(self, instance):

        self.c1 = Connection(self.inl1, 'out1', instance, 'in1')
        self.c2 = Connection(instance, 'out1', self.outl1, 'in1')

        self.nw.add_conns(self.c1, self.c2)

    def setup_HeatExchanger_network(self, instance):

        self.inl2 = Source('inlet 2')
        self.outl2 = Sink('outlet 2')

        self.c1 = Connection(self.inl1, 'out1', instance, 'in1')
        self.c2 = Connection(instance, 'out1', self.outl1, 'in1')
        self.c3 = Connection(self.inl2, 'out1', instance, 'in2')
        self.c4 = Connection(instance, 'out2', self.outl2, 'in1')

        self.nw.add_conns(self.c1, self.c2, self.c3, self.c4)

    def test_SimpleHeatExchanger(self):
        """Test component properties of simple heat exchanger."""
        instance = SimpleHeatExchanger('heat exchanger')
        self.setup_SimpleHeatExchanger_network(instance)
        fl = {'H2O': 1}
        self.c1.set_attr(fluid=fl, m=1, p=10, T=100)
        # trigger heat exchanger parameter groups
        instance.set_attr(L=100, ks_HW=100, pr=0.99, Tamb=20)

        # test grouped parameter settings with missing parameters
        instance.darcy_group.is_set = True
        instance.UA_group.is_set = True
        instance.UA_char_group.is_set = True
        self.nw.solve('design', init_only=True)
        msg = ('Darcy group must no be set, if one parameter is missing!')
        assert not instance.darcy_group.is_set, msg
        msg = ('UA group must no be set, if one parameter is missing!')
        assert not instance.UA_group.is_set, msg
        msg = ('UA char group must no be set, if one parameter is missing!')
        assert not instance.UA_char_group.is_set, msg

        # test diameter calculation from specified dimensions (as pipe)
        # with Hazen-Williams method
        instance.set_attr(D='var')
        ambient = HeatSink('ambient')
        h1 = HeatConnection(instance, 'heat', ambient, 'heat', label='h1')
        self.nw.add_conns(h1)
        h1.set_attr(E=1e5)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.nw.status == 0
        pr = round(self.c2.p.val_SI / self.c1.p.val_SI, 3)
        msg = f"Value of pressure ratio must be {pr}, is {instance.pr.val}."
        assert pr == round(instance.pr.val, 3), msg

        # test heat transfer coefficient as variable of the system (ambient
        # temperature required)
        instance.set_attr(D=instance.D.val)
        instance.set_attr(UA='var', pr=None)
        h1.set_attr(E=5e4)
        self.nw.solve('design')
        self.nw.assert_convergence()

        # due to heat output being half of reference (for Tamb) UA should be
        # somewhere near to that (actual value is 677)
        msg = (
            "Value of heat transfer coefficient must be 677, is "
            f"{instance.UA.val}."
        )
        assert 677 == round(instance.UA.val, 0), msg

        # test UA as network results parameter
        instance.set_attr(Q=-5e4, Tamb=None, UA=None)
        h1.set_attr(E=None)
        self.nw.solve('design')
        self.nw.assert_convergence()
        UA_network = self.nw.results['SimpleHeatExchanger'].loc[
            instance.label, 'UA'
        ]
        msg = 'UA value must not be included in network results.'
        assert np.isnan(UA_network), msg

        # test UA as network results parameter
        instance.set_attr(Tamb=20)
        self.nw.solve('design')
        UA_network = self.nw.results['SimpleHeatExchanger'].loc[
            instance.label, 'UA']
        UA_comp = instance.UA.val
        msg = 'UA value needs to be identical on network and component level.'
        assert UA_network == UA_comp, msg

    def test_SimpleHeatExchanger_UA_convergence_cooling(self):
        """Test UA group equation convergence for near ambient temperature outflow."""
        instance = SimpleHeatExchanger("heatexchanger")
        self.setup_SimpleHeatExchanger_network(instance)
        self.c1.set_attr(fluid={"H2O": 1}, x=0, p=28, m=0.005)
        instance.D.min_val = 0.001
        instance.set_attr(
            pr=0.95,
            Tamb=20,
            UA=200,
            L=1000,
            D='var',
            ks=4.57e-5
        )
        self.nw.solve("design")
        self.nw.assert_convergence()
        assert round(self.c2.T.val - instance.Tamb.val, 3) == 0.019

    def test_SimpleHeatExchanger_UA_convergence_heating(self):
        instance = SimpleHeatExchanger("heatexchanger")
        self.setup_SimpleHeatExchanger_network(instance)

        instance.set_attr(Tamb=10, D=0.0215, L=50, ks=0.00001, UA=3000.0)
        self.c1.set_attr(p=4, m=0.1, fluid={"Water": 1}, T=0)
        self.nw.solve("design")
        self.nw.assert_convergence()
        assert round(instance.Tamb.val - self.c2.T.val, 3) == 0.008

        # an outlet approach below the threshold of the smoothed lmtd cannot
        # be resolved exactly and is rejected in postprocessing
        instance.set_attr(UA=4000.0)
        self.nw.solve("design")
        assert self.nw.status == 2

    def test_SimpleHeatExchanger_lmtd_zero_Q(self):
        """lmtd must be nan when Q=0 (UA=0), not raise ZeroDivisionError."""
        instance = SimpleHeatExchanger("heatexchanger")
        self.setup_SimpleHeatExchanger_network(instance)

        instance.set_attr(Q=0, Tamb=20, pr=1)
        self.c1.set_attr(fluid={"water": 1}, T=100, m=1, p=10)
        self.nw.solve("design")
        self.nw.assert_convergence()

        assert instance.UA.val_SI == 0
        assert np.isnan(instance.lmtd.val_SI)

    def test_ParabolicTrough(self):
        """Test component properties of parabolic trough."""
        instance = ParabolicTrough('parabolic trough')
        self.setup_SimpleHeatExchanger_network(instance)
        self.c1.set_attr(fluid={'INCOMP::S800': 1}, p=10, T=200)
        self.c2.set_attr(T=350)

        # test grouped parameter settings with missing parameters
        instance.darcy_group.is_set = True
        instance.energy_group.is_set = True
        self.nw.solve('design', init_only=True)
        msg = 'Darcy group must no be set, if one parameter is missing!'
        assert not instance.darcy_group.is_set, msg
        msg = 'Energy group must no be set, if one parameter is missing!'
        assert not instance.energy_group.is_set, msg

        # test solar collector params as system variables
        instance.set_attr(
            pr=1, aoi=10, doc=0.95, Q=1e6, Tamb=25, A='var', eta_opt=0.816,
            c_1=0.0622, c_2=0.00023, E=8e2, iam_1=-1.59e-3, iam_2=9.77e-5
        )
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.nw.status == 0
        # heat loss must be identical to E * A - Q (internal heat loss
        # calculation)
        T_diff = (self.c2.T.val + self.c1.T.val) / 2 - instance.Tamb.val
        iam = (
            1 - instance.iam_1.val * abs(instance.aoi.val) -
            instance.iam_2.val * instance.aoi.val ** 2)

        Q_loss = -round(instance.A.val * (
            instance.E.val * (
                1 - instance.eta_opt.val * instance.doc.val ** 1.5 * iam
            ) + T_diff * instance.c_1.val + T_diff ** 2 * instance.c_2.val), 0)
        msg = (
            f'Value for heat loss of parabolic trough must be {Q_loss}, is '
            f'{round(instance.Q_loss.val, 0)}.'
        )
        assert Q_loss == round(instance.Q_loss.val, 0), msg

        # test all parameters of the energy group: E
        # going to a different operating point first
        area = instance.A.val
        instance.set_attr(A=area * 1.2, E='var')
        self.nw.solve('design')
        instance.set_attr(A=area)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert Q_loss == round(instance.Q_loss.val, 0), msg

    def test_SolarCollector(self):
        """Test component properties of solar collector."""
        instance = SolarCollector('solar collector')
        self.setup_SimpleHeatExchanger_network(instance)
        fl = {'H2O': 1}
        self.c1.set_attr(fluid=fl, p=10, T=30)
        self.c2.set_attr(T=70)

        # test grouped parameter settings with missing parameters
        instance.darcy_group.is_set = True
        instance.energy_group.is_set = True
        self.nw.solve('design', init_only=True)
        msg = ('Darcy group must no be set, if one parameter is missing!')
        assert not instance.darcy_group.is_set, msg
        msg = ('Energy group must no be set, if one parameter is missing!')
        assert not instance.energy_group.is_set, msg

        # test solar collector params as system variables
        instance.set_attr(
            E=1e3, lkf_lin=1.0, lkf_quad=0.005, A='var',
            eta_opt=0.9, Q=1e5, Tamb=20, pr=0.99
        )
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.nw.status == 0
        # heat loss must be identical to E * A - Q (internal heat loss
        # calculation)
        T_diff = (self.c2.T.val_SI + self.c1.T.val_SI) / 2 - instance.Tamb.val_SI
        Q_loss = -round(instance.A.val_SI * (
            instance.E.val_SI * (1 - instance.eta_opt.val_SI) +
            T_diff * instance.lkf_lin.val_SI +
            T_diff ** 2 * instance.lkf_quad.val_SI), 0)
        msg = (
            f"Value for heat loss of solar collector must be {Q_loss}, is "
            f"{round(instance.Q_loss.val_SI, 0)}."
        )
        assert Q_loss == round(instance.Q_loss.val_SI, 0), msg

        # test all parameters of the energy group: E
        area = instance.A.val_SI
        instance.set_attr(A=area * 1.2, E='var')
        self.nw.solve('design')
        instance.set_attr(A=area)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert Q_loss == round(instance.Q_loss.val_SI, 0), msg

    def test_HeatExchanger(self):
        """Test component properties of heat exchanger."""
        instance = HeatExchanger('heat exchanger')
        self.setup_HeatExchanger_network(instance)

        # design specification
        instance.set_attr(
            pr1=0.98, pr2=0.98, ttd_u=5,
            design=['pr1', 'pr2', 'ttd_u'],
            offdesign=['zeta1_d4', 'zeta2_d4', 'UA_char']
        )
        self.c1.set_attr(T=120, p=3, fluid={'H2O': 1})
        self.c2.set_attr(T=70)
        self.c3.set_attr(T=40, p=5, fluid={'Ar': 1})
        instance.set_attr(Q=-80e3)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.nw.status == 0
        design_state = self.nw.save()
        Q_design = instance.Q.val

        # test specified UA value
        instance.set_attr(UA=instance.UA.val * 2 / 3, Q=None)
        self.nw.solve('design')
        self.nw.assert_convergence()

        # test heat transfer
        Q = self.c1.m.val_SI * (self.c2.h.val_SI - self.c1.h.val_SI)
        msg = (
            f'Value of heat flow must be {round(Q_design * 2 / 3, 0)}, is '
            f'{round(Q, 0)}.'
        )
        assert round(Q, 1) == round(Q_design * 2 / 3, 1), msg

        # back to design case
        instance.set_attr(UA=None, Q=Q_design)
        self.nw.solve('design')
        self.nw.assert_convergence()

        # check heat transfer
        Q = self.c1.m.val_SI * (self.c2.h.val_SI - self.c1.h.val_SI)
        lmtd = (
            (self.c2.T.val - self.c3.T.val - self.c1.T.val + self.c4.T.val)
            / math.log(
                (self.c2.T.val - self.c3.T.val)
                / (self.c1.T.val - self.c4.T.val)
            )
        )
        UA = round(-Q / lmtd, 0)
        msg = (
            f"Value of heat transfer must be {round(Q, 0)}, is "
            f"{round(instance.Q.val, 0)}."
        )
        assert round(Q, 0) == round(instance.Q.val, 0), msg

        # check upper terminal temperature difference
        msg = (
            'Value of terminal temperature difference must be '
            f'{round(instance.ttd_u.val, 1)}, is '
            f'{round(self.c1.T.val - self.c4.T.val, 1)}.'
        )
        ttd_u_calc = round(self.c1.T.val - self.c4.T.val, 1)
        ttd_u = round(instance.ttd_u.val, 1)
        assert ttd_u_calc == ttd_u, msg

        # check lower terminal temperature difference
        self.c2.set_attr(T=None)
        instance.set_attr(ttd_l=20)
        self.nw.solve('design')
        self.nw.assert_convergence()
        msg = (
            'Value of terminal temperature difference must be '
            f'{instance.ttd_l.val}, is {self.c2.T.val - self.c3.T.val}.'
        )
        ttd_l_calc = round(self.c2.T.val - self.c3.T.val, 1)
        ttd_l = round(instance.ttd_l.val, 1)
        assert ttd_l_calc == ttd_l, msg

        # check specified UA value (by offdesign parameter), reset temperatures
        # to design state
        self.c2.set_attr(T=70)
        instance.set_attr(ttd_l=None)
        self.nw.solve('offdesign', design_path=design_state)
        self.nw.assert_convergence()
        msg = f'Value of heat flow must be {instance.Q.val}, is {round(Q, 0)}.'
        assert round(Q, 0) == round(instance.Q.val, 0), msg
        msg = (
            f'Value of heat transfer coefficient must be {UA}, is '
            f'{round(instance.UA.val, 0)}.'
        )
        assert UA == round(instance.UA.val, 0), msg

        # trigger negative lower terminal temperature difference as result
        self.c4.set_attr(T=None)
        self.c2.set_attr(T=30)
        self.nw.solve('design')
        self.nw.assert_convergence()
        msg = (
            'Value of upper terminal temperature differences must be '
            f'smaller than zero, is {round(instance.ttd_l.val, 1)}.'
        )
        assert instance.ttd_l.val < 0, msg

        # trigger negative upper terminal temperature difference as result
        self.c4.set_attr(T=100)
        self.c2.set_attr(h=200e3, T=None)
        instance.set_attr(
            pr1=0.98, pr2=0.98, ttd_u=None, design=['pr1', 'pr2']
        )
        self.c1.set_attr(h=150e3, T=None)
        self.c3.set_attr(T=40)
        self.nw.solve('design')
        self.nw.assert_convergence()
        msg = (
            'Value of upper terminal temperature differences must be '
            f'smaller than zero, is {round(instance.ttd_u.val, 1)}.'
        )
        assert instance.ttd_u.val < 0, msg

        # test heat exchanger effectiveness
        instance.set_attr(Q=None)
        self.c1.set_attr(m=1, T=80, h=None)
        self.c2.set_attr(T=None, h=None)

        self.c3.set_attr(m=4, T=25)
        self.c4.set_attr(T=None)

        instance.set_attr(eff_max=0.9, ttd_u=None)
        self.nw.solve("design")
        self.nw.assert_convergence()
        msg = (
            'Value of cold side effectiveness must be equal to 0.9 but is '
            f'{round(instance.eff_cold.val, 1)}.'
        )
        assert round(instance.eff_cold.val, 1) == 0.9, msg

        self.c1.set_attr(p=None)
        self.c2.set_attr(p=3)
        self.c3.set_attr(m=None, p=None)
        self.c4.set_attr(p=5)
        instance.set_attr(eff_max=None, eff_hot=0.9, eff_cold=0.9)
        self.nw.solve("design")
        self.nw.assert_convergence()
        msg = (
            'Value of max effectiveness must be equal to 0.9 but is '
            f'{round(instance.eff_max.val, 1)}.'
        )
        assert round(instance.eff_max.val, 1) == 0.9, msg

        msg = (
            'Value of cold side mass flow must be equal to 7.96 but is '
            f'{round(self.c3.m.val, 2)}.'
        )
        assert round(self.c3.m.val, 2) == 7.96

    def test_HeatExchanger_effectiveness_invalid(self):

        instance = HeatExchanger('heat exchanger')
        self.setup_HeatExchanger_network(instance)

        # remove fluid specifications
        self.c1.set_attr(fluid={f: None for f in self.c1.fluid.val})
        self.c3.set_attr(fluid={f: None for f in self.c3.fluid.val})

        # add new fluids
        # temperature range > 300 °C
        self.c1.set_attr(fluid={"INCOMP::NaK": 1}, m=10, T=400, p=1)
        self.c2.set_attr(T=350, p=1)
        # temperature range < 100 °C at 1 bar
        self.c3.set_attr(fluid={"INCOMP::Water": 1}, T=25, p=1)
        self.c4.set_attr(T=50, p=1)
        instance.set_attr(eff_cold=None, eff_hot=None, pr1=None, pr2=None)

        self.nw.solve("design")
        self.nw.assert_convergence()
        msg = (
            'Value of cold effectiveness must be nan but is '
            f'{round(instance.eff_cold.val, 1)}.'
        )
        assert np.isnan(instance.eff_cold.val), msg
        msg = (
            'Value of hot effectiveness must be nan but is '
            f'{round(instance.eff_hot.val, 1)}.'
        )
        assert np.isnan(instance.eff_hot.val), msg

    def test_HeatExchanger_max_dh_at_saturation_temperature(self):
        # the other stream's inlet temperature exactly at the saturation
        # temperature leaves h(p, T) undetermined, the maximum enthalpy
        # change is bounded by the fully condensed or evaporated state
        nw = Network(iterinfo=False)
        instance = HeatExchanger("heat exchanger")
        c1 = Connection(Source("hot in"), "out1", instance, "in1")
        c2 = Connection(instance, "out1", Sink("hot out"), "in1")
        c3 = Connection(Source("cold in"), "out1", instance, "in2")
        c4 = Connection(instance, "out2", Sink("cold out"), "in1")
        nw.add_conns(c1, c2, c3, c4)
        p_hot = 10e5
        p_cold = 3e5
        T_sat_hot = PSI("T", "P", p_hot, "Q", 0, "R134a")
        T_sat_cold = PSI("T", "P", p_cold, "Q", 0, "R134a")
        c1.set_attr(fluid={"R134a": 1}, m=1, p=p_hot, T=T_sat_cold)
        c3.set_attr(fluid={"R134a": 1}, m=1, p=p_cold, T=T_sat_hot)
        instance.set_attr(dp1=0, dp2=0)
        nw.solve("design", init_only=True)

        expected_hot = PSI("H", "P", p_hot, "Q", 0, "R134a") - c1.h.val_SI
        expected_cold = PSI("H", "P", p_cold, "Q", 1, "R134a") - c3.h.val_SI
        assert instance.calc_dh_max_hot(clip=True) == approx(expected_hot)
        assert instance.calc_dh_max_cold(clip=True) == approx(expected_cold)

    def test_HeatExchanger_ttd_zero(self):

        instance = HeatExchanger('heat exchanger')
        self.setup_HeatExchanger_network(instance)

        # add new fluids
        # temperature range > 300 °C
        self.c1.set_attr(fluid={"H2O": 1}, m=10, T=100, p=1)
        self.c2.set_attr(T=50)
        # temperature range < 100 °C at 1 bar
        self.c3.set_attr(fluid={"air": 1}, T=50, p=1)
        self.c4.set_attr(T=75)
        instance.set_attr(dp1=0, dp2=0)

        self.nw.solve("design")
        self.nw.assert_convergence()
        msg = (
            'Value of heat transfer coefficient must be nan but is '
            f'{round(instance.UA.val, 1)}.'
        )
        assert np.isnan(instance.UA.val), msg

    def test_Condenser(self):
        """Test component properties of Condenser."""
        instance = Condenser('condenser')
        self.setup_HeatExchanger_network(instance)

        # design specification
        instance.set_attr(
            pr1=0.98, pr2=0.98, ttd_u=5, offdesign=['zeta2_d4', 'UA_char']
        )
        self.c1.set_attr(T=100, p0=0.5, fluid={'H2O': 1})
        self.c2.set_attr(p0=0.5)
        self.c3.set_attr(T=30, p=5, fluid={'H2O': 1})
        self.c4.set_attr(T=40)
        instance.set_attr(Q=-80e3)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.nw.status == 0
        design_state = self.nw.save()
        Q_design = instance.Q.val

        # test specified UA value
        instance.set_attr(UA=instance.UA.val * 2 / 3, Q=None)
        self.nw.solve('design')
        self.nw.assert_convergence()

        # test heat transfer
        Q = self.c1.m.val_SI * (self.c2.h.val_SI - self.c1.h.val_SI)
        msg = (
            f'Value of heat flow must be {round(Q_design * 2 / 3, 0)}, is '
            f'{round(Q, 0)}.'
        )
        assert round(Q, 1) == round(Q_design * 2 / 3, 1), msg

        # back to design case
        instance.set_attr(UA=None, Q=Q_design)
        self.nw.solve('design')
        self.nw.assert_convergence()

        # test heat transfer
        Q = self.c1.m.val_SI * (self.c2.h.val_SI - self.c1.h.val_SI)
        msg = (
            f'Value of heat flow must be {round(instance.Q.val, 0)}, is '
            f'{round(Q, 0)}.'
        )
        assert round(Q, 1) == round(instance.Q.val, 1), msg

        # test upper terminal temperature difference. For the component
        # condenser the temperature of the condensing fluid is relevant.
        ttd_u = round(self.c1.calc_T_sat() - self.c4.T.val_SI, 1)
        p = self.c1.p.val_SI
        msg = (
            'Value of terminal temperature difference must be '
            f'{round(instance.ttd_u.val, 1)}, is {ttd_u}.'
        )
        assert ttd_u == round(instance.ttd_u.val, 1), msg

        # test lower terminal temperature difference
        instance.set_attr(ttd_l=20, ttd_u=None, design=['pr2', 'ttd_l'])
        self.nw.solve('design')
        self.nw.assert_convergence()
        msg = (
            'Value of terminal temperature difference must be '
            f'{instance.ttd_l.val}, is {self.c2.T.val - self.c3.T.val}.'
        )
        ttd_l_calc = round(self.c2.T.val - self.c3.T.val, 1)
        ttd_l = round(instance.ttd_l.val, 1)
        assert ttd_l_calc == ttd_l, msg

        # check UA value with condensing pressure in offdesign mode:
        # no changes to design point means: identical pressure
        self.nw.solve('offdesign', design_path=design_state)
        self.nw.assert_convergence()
        msg = (
            f'Value of condensing pressure be {p}, is {self.c1.p.val_SI}.'
        )
        assert self.c1.p.val_SI == approx(p, rel=1e-8), msg

    def test_CondenserWithEvaporation(self):
        """Test a Condenser that evaporates a fluid."""
        instance = Condenser('condenser')
        self.setup_HeatExchanger_network(instance)

        # design specification
        instance.set_attr(pr1=1, pr2=1, offdesign=["UA"])
        self.c1.set_attr(x=1, p=1, fluid={'H2O': 1}, m=1)
        self.c3.set_attr(x=0, p=0.7, fluid={'H2O': 1}, m=2, design=["m"])
        self.nw.solve('design')
        self.nw.assert_convergence()
        ttd_l = round(instance.ttd_l.val, 3)
        ttd_u = round(instance.ttd_u.val, 3)
        lmtd = round(instance.lmtd.val, 3)
        msg = (
            "Value of upper and lower terminal temperature differences must be "
            f"identical, but they are not: ttd_u={ttd_u}, ttd_l={ttd_l}."
        )
        assert approx(instance.ttd_l.val) == instance.ttd_u.val, msg

        msg = (
            "Value of logarithmic and lower terminal temperature differences "
            f"must be identical, but they are not: lmtd={lmtd}, "
            f"ttd_l={ttd_l}."
        )
        assert instance.lmtd.val == instance.ttd_l.val, msg

    def test_Condenser_ttd_zero(self):

        instance = Condenser('condenser')
        self.setup_HeatExchanger_network(instance)

        # add new fluids
        # temperature range > 300 °C
        self.c1.set_attr(fluid={"H2O": 1}, m=1, T=100)
        self.c2.set_attr(p=0.5)
        # temperature range < 100 °C at 1 bar
        self.c3.set_attr(fluid={"air": 1}, p=1)
        self.c4.set_attr(T=75)
        instance.set_attr(dp1=0, dp2=0, ttd_l=0)

        self.nw.solve("design")
        self.nw.print_results()
        self.nw.assert_convergence()
        msg = (
            'Value of heat transfer coefficient must be nan but is '
            f'{round(instance.UA.val, 1)}.'
        )
        assert np.isnan(instance.UA.val), msg

    def test_ParallelFlowHeatExchanger(self):
        instance = ParallelFlowHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"air": 1}, m=1, T=85, p=1)
        self.c3.set_attr(fluid={"water": 1}, m=3, T=25, p=1)
        instance.set_attr(dp1=0.1, dp2=0.1, ttd_u=15)

        self.nw.solve("design")
        self.nw.assert_convergence()

        ttd_l = self.c1.T.val - self.c3.T.val
        ttd_u = self.c2.T.val - self.c4.T.val
        assert approx(instance.ttd_l.val) == ttd_l
        assert approx(instance.ttd_u.val) == ttd_u

        assert approx(instance.dp1.val_SI) == _calc_dp(self.c1, self.c2)
        assert approx(instance.dp2.val_SI) == _calc_dp(self.c3, self.c4)

        assert approx(instance.pr1.val_SI) == _calc_pr(self.c1, self.c2)
        assert approx(instance.pr2.val_SI) == _calc_pr(self.c3, self.c4)

        assert approx(instance.lmtd.val_SI) == _calc_lmtd(ttd_u, ttd_l)
        assert approx(instance.UA.val) == _calc_UA(
            instance.Q.val, instance.lmtd.val
        )

    def test_ParallelFlowHeatExchanger_sections_alignment(self):
        instance = ParallelFlowHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"air": 1}, m=1, T=85, p=1)
        self.c3.set_attr(fluid={"water": 1}, m=3, T=25, p=1)
        instance.set_attr(dp1=0, dp2=0, ttd_u=15)

        self.nw.solve("design")
        self.nw.assert_convergence()

        # index 0 sits at the common inlet end with the maximum temperature
        # difference and zero heat transferred, the last index at the
        # outlets with the temperatures having come closer
        assert approx(instance.T_hot_sections.val_SI[0]) == self.c1.T.val_SI
        assert approx(instance.T_cold_sections.val_SI[0]) == self.c3.T.val_SI
        assert approx(instance.T_hot_sections.val_SI[-1]) == self.c2.T.val_SI
        assert approx(instance.T_cold_sections.val_SI[-1]) == self.c4.T.val_SI
        assert instance.Q_sections.val_SI[0] == 0
        assert approx(instance.Q_sections.val_SI[-1]) == -instance.Q.val_SI

        # the section lmtd applies the parallel flow terminal temperature
        # differences
        ttd_u = self.c2.T.val_SI - self.c4.T.val_SI
        ttd_l = self.c1.T.val_SI - self.c3.T.val_SI
        assert approx(
            instance.lmtd_per_section.val_SI[0]
        ) == _calc_lmtd(ttd_u, ttd_l)

    def test_ParallelFlowHeatExchanger_offdesign(self):
        instance = ParallelFlowHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"air": 1}, m=1, T=85, p=1)
        self.c3.set_attr(fluid={"water": 1}, m=3, T=25, p=1)
        instance.set_attr(dp1=0.1, dp2=0.1, ttd_u=15)
        instance.set_attr(design=["ttd_u"], offdesign=["UA"])

        self.nw.solve("design")
        design_state = self.nw.save()
        self.nw.solve("offdesign", design_path=design_state)
        assert approx(instance.ttd_u.val) == 15
        self.c1.set_attr(m=1.5)
        self.nw.solve("offdesign", design_path=design_state)
        assert approx(instance.UA.val_SI) == instance.UA.design
        assert approx(instance.ttd_u.val, abs=0.01) == 23.01
        self.c1.set_attr(m=0.8)
        self.nw.solve("offdesign", design_path=design_state)
        assert approx(instance.UA.val_SI) == instance.UA.design
        assert approx(instance.ttd_u.val, abs=0.01) == 10.88

    def test_MovingBoundaryHeatExchanger(self):
        instance = MovingBoundaryHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=50)
        self.c4.set_attr(T=60)
        instance.set_attr(dp1=0.0, dp2=0.0)

        self.nw.solve("design")
        self.nw.assert_convergence()

        assert approx(instance.dp1.val_SI) == _calc_dp(self.c1, self.c2)
        assert approx(instance.dp2.val_SI) == _calc_dp(self.c3, self.c4)

        assert approx(instance.pr1.val_SI) == _calc_pr(self.c1, self.c2)
        assert approx(instance.pr2.val_SI) == _calc_pr(self.c3, self.c4)

        # the sum of heat transfer of all sections must be equal to Q
        assert approx(sum(instance.Q_per_section.val_SI)) == -instance.Q.val_SI
        # UA calculated over sections must be larger than the value from the
        # terminal temperature differences, this tests stays!
        assert instance.UA.val_SI > -instance.Q.val_SI / _calc_lmtd(
            instance.ttd_u.val_SI, instance.ttd_l.val_SI
        )
        # minimum temperature difference at section borders = pinch
        assert approx(
            min(instance.T_hot_sections.val_SI - instance.T_cold_sections.val_SI)
        ) == instance.td_pinch.val_SI

    def test_MovingBoundaryHeatExchanger_negative_pinch(self):
        instance = MovingBoundaryHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=60)
        self.c4.set_attr(T=70)
        instance.set_attr(dp1=0.0, dp2=0.0)

        self.nw.solve("design")
        assert self.nw.status == 1
        assert np.isnan(instance.UA.val)

    def test_MovingBoundaryHeatExchanger_set_pinch(self):
        instance = MovingBoundaryHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=50)
        self.c4.set_attr(T=60)
        instance.set_attr(dp1=0.0, dp2=0.0)

        self.nw.solve("design")

        self.c4.set_attr(T=None)
        instance.set_attr(td_pinch=5)

        self.nw.solve("design")
        self.nw.assert_convergence()

        # minimum temperature difference at section borders = pinch
        assert approx(
            min(instance.T_hot_sections.val_SI - instance.T_cold_sections.val_SI)
        ) == instance.td_pinch.val_SI

    def test_MovingBoundaryHeatExchanger_offdesign_UA(self):
        instance = MovingBoundaryHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=50)
        self.c4.set_attr(T=60)
        instance.set_attr(dp1=0.0, dp2=0.0)

        self.nw.solve("design")

        self.c4.set_attr(T=None)
        instance.set_attr(dp1=0.0, dp2=0.0, td_pinch=5)

        self.nw.solve("design")
        self.nw.assert_convergence()
        design_state = self.nw.save()

        instance.set_attr(design=["td_pinch"], offdesign=["UA"])

        self.nw.solve("offdesign", design_path=design_state)

        assert approx(instance.td_pinch.val_SI) == 5

        assert approx(
            sum(instance.Q_per_section.val_SI / instance.lmtd_per_section.val_SI)
        ) == instance.UA.val_SI

        # reduces heat transfer
        self.c1.set_attr(m=0.9)
        self.nw.solve("offdesign", design_path=design_state)

        # reducing heat transfer will reduce pinch at identical pinch
        assert instance.td_pinch.val_SI < 5

    def test_MovingBoundaryHeatExchanger_boundary_at_hot_side_outlet(self):
        instance = MovingBoundaryHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        # T_dew found be trial and error
        self.c1.set_attr(fluid={"NH3": 1}, T_dew=48.57142857142857, td_dew=20)
        self.c2.set_attr(x=1.0)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=10)
        self.c4.set_attr(T=20)
        instance.set_attr(zeta1_d4=2000, pr2=0.99, Q=-1e6)

        self.nw.solve("design")

        self.nw.assert_convergence()

    def test_MovingBoundaryHeatExchanger_boundary_at_cold_side_inlet(self):
        instance = MovingBoundaryHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        # T found by trial and error
        self.c1.set_attr(fluid={"water": 1}, T=20, p=1)
        self.c2.set_attr(T=10)
        self.c3.set_attr(fluid={"NH3": 1}, x=1.0)
        self.c4.set_attr(td_dew=5, T=-19.597989949748744)
        instance.set_attr(pr1=0.99, zeta2_d4=0.2, Q=-1e6)

        self.nw.solve("design")

        self.nw.assert_convergence()

    def test_SectionedHeatExchanger(self):
        instance = SectionedHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=50)
        self.c4.set_attr(T=60)
        instance.set_attr(dp1=0.1, dp2=0.001)

        self.nw.solve("design")
        self.nw.assert_convergence()

        assert approx(instance.dp1.val_SI) == _calc_dp(self.c1, self.c2)
        assert approx(instance.dp2.val_SI) == _calc_dp(self.c3, self.c4)

        assert approx(instance.pr1.val_SI) == _calc_pr(self.c1, self.c2)
        assert approx(instance.pr2.val_SI) == _calc_pr(self.c3, self.c4)

        # the sum of heat transfer of all sections must be equal to Q
        assert approx(sum(instance.Q_per_section.val_SI)) == -instance.Q.val_SI
        # UA calculated over sections must be larger than the value from the
        # terminal temperature differences, this tests stays!
        assert instance.UA.val_SI > -instance.Q.val_SI / _calc_lmtd(
            instance.ttd_u.val_SI, instance.ttd_l.val_SI
        )
        # minimum temperature difference at section borders = pinch
        assert approx(
            min(instance.T_hot_sections.val_SI - instance.T_cold_sections.val_SI)
        ) == instance.td_pinch.val_SI

    def test_SectionedHeatExchanger_phase_postprocessing(self):
        instance = SectionedHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        # NH3 hot side: superheated gas -> two-phase -> subcooled liquid (g/tp/l)
        # water cold side: liquid throughout (l)
        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=50)
        self.c4.set_attr(T=60)
        instance.set_attr(dp1=0.0, dp2=0.0, num_sections=10)

        self.nw.solve("design")
        self.nw.assert_convergence()

        ph_hot = instance.phase_hot_per_section.val_SI
        ph_cold = instance.phase_cold_per_section.val_SI

        assert len(ph_hot) == len(instance.Q_per_section.val_SI)
        assert len(ph_cold) == len(instance.Q_per_section.val_SI)

        # NH3 passes through all three subcritical zones
        assert set(ph_hot) == {0, 1, 2}
        # water stays liquid throughout
        assert set(ph_cold) == {0}

    def test_SectionedHeatExchanger_negative_pinch(self):
        instance = SectionedHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=60)
        self.c4.set_attr(T=70)
        instance.set_attr(dp1=0.1, dp2=0.001)

        self.nw.solve("design")
        assert self.nw.status == 1
        assert np.isnan(instance.UA.val)

    def test_SectionedHeatExchanger_set_pinch(self):
        instance = SectionedHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=50)
        self.c4.set_attr(T=60)
        instance.set_attr(dp1=0.1, dp2=0.001)

        self.nw.solve("design")

        self.c4.set_attr(T=None)
        instance.set_attr(dp1=0.0, dp2=0.0, td_pinch=5)

        self.nw.solve("design")
        self.nw.assert_convergence()

        # minimum temperature difference at section borders = pinch
        assert approx(
            min(instance.T_hot_sections.val_SI - instance.T_cold_sections.val_SI)
        ) == instance.td_pinch.val_SI

    def test_SectionedHeatExchanger_offdesign_UA(self):
        instance = SectionedHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=50)
        self.c4.set_attr(T=60)
        instance.set_attr(dp1=0.1, dp2=0.001)

        self.nw.solve("design")

        self.c4.set_attr(T=None)
        instance.set_attr(dp1=0.0, dp2=0.0, td_pinch=5)

        self.nw.solve("design")
        self.nw.assert_convergence()
        design_state = self.nw.save()

        instance.set_attr(design=["td_pinch"], offdesign=["UA"])

        self.nw.solve("offdesign", design_path=design_state)

        assert approx(instance.td_pinch.val_SI) == 5

        assert approx(
            sum(instance.Q_per_section.val_SI / instance.lmtd_per_section.val_SI)
        ) == instance.UA.val_SI

        # reduces heat transfer
        self.c1.set_attr(m=0.9)
        self.nw.solve("offdesign", design_path=design_state)

        # reducing heat transfer will reduce pinch at identical pinch
        assert instance.td_pinch.val_SI < 5

    def test_SectionedHeatExchanger_offdesign_UA_char(self):
        instance = SectionedHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
        self.c2.set_attr(td_bubble=5)
        self.c3.set_attr(fluid={"water": 1}, p=1, T=50)
        self.c4.set_attr(T=60)
        instance.set_attr(dp1=0.1, dp2=0.001)

        self.nw.solve("design")

        self.c1.set_attr(T=None)
        instance.set_attr(td_pinch=5)

        self.nw.solve("design")
        self.nw.assert_convergence()
        design_state = self.nw.save()

        instance.set_attr(design=["td_pinch"], offdesign=["UA_char"])

        self.nw.solve("offdesign", design_path=design_state)

        assert approx(instance.td_pinch.val_SI) == 5
        assert approx(instance.UA.val_SI) == instance.UA.design

        self.c1.set_attr(m=0.9)

        self.nw.solve("offdesign", design_path=design_state)

        expr1 = 0.9
        expr2 = self.c3.m.val_SI / self.c3.m.design
        UA_mod = (
            2 / (
                (1 / instance.UA_char1.char_func.evaluate(expr1))
                + (1 / instance.UA_char2.char_func.evaluate(expr2))
            )
        )
        assert approx(instance.UA.val_SI) == UA_mod * instance.UA.design

    @mark.skipif(
        get_global_param_string("REFPROP_version") == "n/a",
        reason='This test requires REFPROP, dependency is missing.'
    )
    def test_MovingBoundaryHeatExchanger_offdesign_cecchinato_condenser(self):
        instance = MovingBoundaryHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.nw.units.set_defaults(heat="kW")
        self.c1.set_attr(fluid={"REFPROP::R410A": 1}, T=70)
        self.c2.set_attr(td_bubble=0, T=52.4)
        self.c3.set_attr(fluid={"air": 1}, p=1, T=35)
        self.c4.set_attr(T=35 + 12.4)
        instance.set_attr(dp1=0.0, dp2=0.0, Q=-40.23)

        self.nw.solve("design")

        self.nw.assert_convergence()
        design_state = self.nw.save()

        instance.set_attr(
            area_ratio=21.64,
            alpha_ratio=8.4e-3,
            re_exp_hot=0.8,
            re_exp_cold=0.55,
            offdesign=["UA_cecchinato"]
        )
        self.c1.set_attr(design=["T"])

        self.nw.solve("offdesign", design_path=design_state)

        assert approx(instance.td_pinch.val_SI) == 7.61134

        assert approx(
            sum(instance.Q_per_section.val_SI / instance.lmtd_per_section.val_SI)
        ) == instance.UA.val_SI

        # reduce heat transfer
        instance.set_attr(Q=-35)
        self.nw.solve("offdesign", design_path=design_state)

        m_ratio_cold = self.c3.m.val_SI / self.c3.m.design
        m_ratio_hot = self.c1.m.val_SI / self.c1.m.design
        fUA = (
            (1 + 8.4e-3 * 21.64)
            / (
                m_ratio_cold ** -0.55
                + 8.4e-3 * 21.64 * m_ratio_hot ** -0.8
            )
        )
        assert approx(instance.UA.val_SI) == instance.UA.design * fUA

    @mark.skipif(
        get_global_param_string("REFPROP_version") == "n/a",
        reason='This test requires REFPROP, dependency is missing.'
    )
    def test_MovingBoundaryHeatExchanger_offdesign_cecchinato_new_api(self):
        instance = MovingBoundaryHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.nw.units.set_defaults(heat="kW")
        self.c1.set_attr(fluid={"REFPROP::R410A": 1}, T=70)
        self.c2.set_attr(td_bubble=0, T=52.4)
        self.c3.set_attr(fluid={"air": 1}, p=1, T=35)
        self.c4.set_attr(T=35 + 12.4)
        instance.set_attr(dp1=0.0, dp2=0.0, Q=-40.23)

        self.nw.solve("design")
        self.nw.assert_convergence()
        design_state = self.nw.save()

        instance.set_attr(
            area_ratio=21.64,
            alpha_ratio=8.4e-3,
            re_exp_hot=0.8,
            re_exp_cold=0.55,
            offdesign=["UA_cecchinato"],
        )
        self.c1.set_attr(design=["T"])

        self.nw.solve("offdesign", design_path=design_state)
        assert approx(instance.td_pinch.val_SI) == 7.61134

        instance.set_attr(Q=-35)
        self.nw.solve("offdesign", design_path=design_state)

        m_ratio_hot = self.c1.m.val_SI / self.c1.m.design
        m_ratio_cold = self.c3.m.val_SI / self.c3.m.design
        fUA = (
            (1 + 8.4e-3 * 21.64)
            / (
                m_ratio_cold ** -0.55
                + 8.4e-3 * 21.64 * m_ratio_hot ** -0.8
            )
        )
        assert approx(instance.UA.val_SI) == instance.UA.design * fUA

    @mark.skipif(
        get_global_param_string("REFPROP_version") == "n/a",
        reason='This test requires REFPROP, dependency is missing.'
    )
    def test_MovingBoundaryHeatExchanger_offdesign_cecchinato_evaporator(self):
        instance = MovingBoundaryHeatExchanger("heat exchanger")
        self.setup_HeatExchanger_network(instance)

        self.nw.units.set_defaults(heat="kW")
        self.c1.set_attr(fluid={"water": 1}, p=1, T=12)
        self.c2.set_attr(T=12 - 5.2)
        # condenser outlet state
        h = PSI("H", "T", 52.4 + 273.15, "Q", 0, "REFPROP::R410A")
        self.c3.set_attr(fluid={"REFPROP::R410A": 1}, h=h)
        self.c4.set_attr(td_dew=5, T=7.2)
        instance.set_attr(dp1=0.0, dp2=0.0, Q=-28.4)

        self.nw.solve("design")

        self.nw.assert_convergence()
        design_state = self.nw.save()

        # the refrigerant is on the cold side, the ratios are cold to hot
        instance.set_attr(
            area_ratio=1,
            alpha_ratio=1 / 1.013,
            re_exp_hot=0.5,
            re_exp_cold=0.5,
            offdesign=["UA_cecchinato"]
        )
        self.c2.set_attr(design=["T"])

        self.nw.solve("offdesign", design_path=design_state)

        assert approx(instance.td_pinch.val_SI) == 4.662423

        assert approx(
            sum(instance.Q_per_section.val_SI / instance.lmtd_per_section.val_SI)
        ) == instance.UA.val_SI

        # reduce heat transfer
        instance.set_attr(Q=-25)
        self.nw.solve("offdesign", design_path=design_state)

        m_ratio_hot = self.c1.m.val_SI / self.c1.m.design
        m_ratio_cold = self.c3.m.val_SI / self.c3.m.design
        fUA = (
            (1 + 1 / 1.013)
            / (
                m_ratio_cold ** -0.5
                + 1 / 1.013 * m_ratio_hot ** -0.5
            )
        )
        assert approx(instance.UA.val_SI) == instance.UA.design * fUA


# ---------------------------------------------------------------------------
# Tests for _parameter_aliases / deprecation-renaming feature
# ---------------------------------------------------------------------------

class TestParameterAliases:
    """The alias table maps a deprecated name to its successor and the
    version that removes it, for keyword arguments and for the design and
    offdesign lists. :code:`UA_cecchinato_hc` is the current alias."""

    def test_current_alias_in_offdesign_list(self):
        hx = SectionedHeatExchanger("heat exchanger")
        with pytest.warns(FutureWarning, match="UA_cecchinato_hc.*0.13"):
            hx.set_attr(offdesign=["UA_cecchinato_hc"])
        assert hx.offdesign == ["UA_cecchinato"]

    def test_alias_keyword_sets_successor_with_declared_version(self):

        class AliasedHeatExchanger(SectionedHeatExchanger):
            _parameter_aliases = {
                **SectionedHeatExchanger._parameter_aliases,
                "pinch": ("td_pinch", "9.9"),
            }

        hx = AliasedHeatExchanger("heat exchanger")
        with pytest.warns(FutureWarning, match="'pinch'.*version 9.9.*'td_pinch'"):
            hx.set_attr(pinch=5)
        assert hx.td_pinch.is_set
        assert hx.td_pinch.val == 5
        assert "pinch" not in hx.parameters
        with pytest.warns(FutureWarning, match="9.9"):
            hx.set_attr(design=["pinch"])
        assert hx.design == ["td_pinch"]

    def test_new_name_does_not_warn(self):
        hx = SectionedHeatExchanger("heat exchanger")
        with warnings.catch_warnings():
            warnings.simplefilter("error", FutureWarning)
            hx.set_attr(offdesign=["UA_cecchinato"], td_pinch=5)


class TestUndefinedResults:
    """Without temperature difference the heat transfer coefficient and the
    effectiveness are undefined. They must be reported as nan and not raise a
    ZeroDivisionError or return numerical noise."""

    @staticmethod
    def _solve(instance, T_hot, T_cold, fluid="water"):
        nw = Network(iterinfo=False)
        nw.units.set_defaults(temperature="degC", pressure="bar")
        c1 = Connection(Source("hot in"), "out1", instance, "in1")
        c2 = Connection(instance, "out1", Sink("hot out"), "in1")
        c3 = Connection(Source("cold in"), "out1", instance, "in2")
        c4 = Connection(instance, "out2", Sink("cold out"), "in1")
        nw.add_conns(c1, c2, c3, c4)
        c1.set_attr(fluid={fluid: 1}, m=1, T=T_hot, p=3)
        c3.set_attr(fluid={fluid: 1}, m=1, T=T_cold, p=3)
        instance.set_attr(pr1=1, pr2=1)
        nw.solve("design")
        nw.assert_convergence()

    @mark.parametrize("fluid", ["water", "air", "R134a"])
    @mark.parametrize("component", [
        HeatExchanger, ParallelFlowHeatExchanger, NTUHeatExchanger,
        MovingBoundaryHeatExchanger, SectionedHeatExchanger
    ])
    def test_equal_inlet_temperatures(self, component, fluid):
        instance = component("heat exchanger")
        instance.set_attr(Q=0)
        if component is NTUHeatExchanger:
            instance.set_attr(flow_arrangement="counterflow")
        self._solve(instance, 20, 20, fluid)

        for key in [
                "UA", "lmtd", "eff_hot", "eff_cold", "eff_max", "eps", "NTU"
            ]:
            if key in instance.parameters:
                assert np.isnan(instance.get_attr(key).val)

    @mark.parametrize("parameter", ["UA", "NTU", "eps", "eff_hot"])
    def test_ntu_equal_inlet_temperatures_keeps_specification(self, parameter):
        instance = NTUHeatExchanger("heat exchanger")
        instance.set_attr(flow_arrangement="counterflow", **{parameter: 0.5})
        self._solve(instance, 20, 20)

        assert instance.Q.val == approx(0, abs=1e-3)
        assert instance.get_attr(parameter).val_SI == 0.5

    @mark.parametrize("parameter", ["eff_hot", "eff_cold", "eff_max"])
    @mark.parametrize("component", [HeatExchanger, NTUHeatExchanger])
    def test_equal_inlet_temperatures_keeps_effectiveness(
            self, component, parameter
        ):
        instance = component("heat exchanger")
        instance.set_attr(**{parameter: 0.5})
        if component is NTUHeatExchanger:
            instance.set_attr(flow_arrangement="counterflow")
        self._solve(instance, 20, 20)

        assert instance.Q.val == approx(0, abs=1e-3)
        for key in ["eff_hot", "eff_cold", "eff_max"]:
            if key == parameter:
                assert instance.get_attr(key).val_SI == 0.5
            else:
                assert np.isnan(instance.get_attr(key).val)

    @mark.parametrize("component", [HeatExchanger, NTUHeatExchanger])
    def test_results_undefined_below_same_temperature_difference(
            self, component
        ):
        instance = component("heat exchanger")
        instance.set_attr(Q=0)
        if component is NTUHeatExchanger:
            instance.set_attr(flow_arrangement="counterflow")
        self._solve(instance, 20 + 4e-7, 20)

        for key in ["UA", "eff_hot", "eff_cold", "eff_max"]:
            assert np.isnan(instance.get_attr(key).val)

    @mark.parametrize("component", [
        HeatExchanger, NTUHeatExchanger, MovingBoundaryHeatExchanger,
        SectionedHeatExchanger
    ])
    def test_ideal_balanced_heat_exchanger(self, component):
        instance = component("heat exchanger")
        instance.set_attr(ttd_u=0)
        if component is NTUHeatExchanger:
            instance.set_attr(flow_arrangement="counterflow")
        self._solve(instance, 80, 20)

        assert instance.ttd_l.val == approx(0, abs=1e-6)
        assert instance.eff_max.val == approx(1)
        for key in ["UA", "lmtd", "NTU"]:
            if key in instance.parameters:
                assert np.isnan(instance.get_attr(key).val)

    @mark.parametrize("fluid", ["water", "R134a"])
    @mark.parametrize("T_in", [20, 120])
    @mark.parametrize("component", [SimpleHeatExchanger, Pipe])
    def test_outlet_at_ambient_temperature(self, component, T_in, fluid):
        nw = Network(iterinfo=False)
        nw.units.set_defaults(temperature="degC", pressure="bar")
        instance = component("heat exchanger")
        c1 = Connection(Source("source"), "out1", instance, "in1")
        c2 = Connection(instance, "out1", Sink("sink"), "in1")
        nw.add_conns(c1, c2)
        c1.set_attr(fluid={fluid: 1}, m=1, T=T_in, p=3)
        c2.set_attr(T=20)
        instance.set_attr(pr=1, Tamb=20)
        nw.solve("design")
        nw.assert_convergence()

        assert np.isnan(instance.UA.val)
