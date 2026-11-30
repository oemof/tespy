# -*- coding: utf-8

"""Module for testing components of type combustion.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_combustion.py

SPDX-License-Identifier: MIT
"""
from pytest import approx
from pytest import fixture
from pytest import mark
from pytest import raises

from tespy.components import CombustionChamber
from tespy.components import CombustionEngine
from tespy.components import Compressor
from tespy.components import DiabaticCombustionChamber
from tespy.components import Generator
from tespy.components import Motor
from tespy.components import PowerBus
from tespy.components import PowerSink
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Turbine
from tespy.connections import Connection
from tespy.connections import PowerConnection
from tespy.networks import Network
from tespy.tools import CharLine
from tespy.tools.global_vars import COMBUSTION_FLUIDS
from tespy.tools.helpers import TESPyNetworkError


@fixture
def register_fuel():
    """Register fuels for one test and restore the global registry after."""
    registered = dict(COMBUSTION_FLUIDS.fluids)
    yield COMBUSTION_FLUIDS.add_fluid
    COMBUSTION_FLUIDS.fluids = registered


class TestCombustion:

    def setup_method(self):

        self.nw = Network()
        self.nw.units.set_defaults(**{
            "pressure": "bar", "pressure_difference": "bar",
            "temperature": "degC", "volumetric_flow": "m3/s"
        })
        self.fuel = Source('fuel')
        self.air = Source('ambient air')
        self.fg = Sink('flue gas')

    def setup_CombustionChamber_network(self, instance):

        self.c1 = Connection(self.air, 'out1', instance, 'in1', label="air")
        self.c2 = Connection(self.fuel, 'out1', instance, 'in2', label="fuel")
        self.c3 = Connection(instance, 'out1', self.fg, 'in1', label="fluegas")
        self.nw.add_conns(self.c1, self.c2, self.c3)

    def setup_CombustionChamber_network_wNO(self, instance):
        self.cp = Compressor("Compressor")

        self.c1 = Connection(self.air, 'out1', instance, 'in1', label="air")
        self.c2 = Connection(self.fuel, 'out1', instance, 'in2', label="fuel")
        self.c3 = Connection(instance, 'out1', self.cp, 'in1', label="heated air")
        self.c4 = Connection(self.cp, 'out1', self.fg, 'in1', label="fluegas")
        self.nw.add_conns(self.c1, self.c2, self.c3, self.c4)

    def setup_CombustionEngine_network(self, instance):

        self.cw1_in = Source('cooling water 1 source')
        self.cw2_in = Source('cooling water 2 source')
        self.cw1_out = Sink('cooling water 1 sink')
        self.cw2_out = Sink('cooling water 2 sink')

        self.c1 = Connection(self.air, 'out1', instance, 'in3')
        self.c2 = Connection(self.fuel, 'out1', instance, 'in4')
        self.c3 = Connection(instance, 'out3', self.fg, 'in1')
        self.c4 = Connection(self.cw1_in, 'out1', instance, 'in1')
        self.c5 = Connection(self.cw2_in, 'out1', instance, 'in2')
        self.c6 = Connection(instance, 'out1', self.cw1_out, 'in1')
        self.c7 = Connection(instance, 'out2', self.cw2_out, 'in1')
        self.nw.add_conns(
            self.c1, self.c2, self.c3, self.c4, self.c5, self.c6, self.c7
        )

        motor = Motor("motor")
        grid = PowerSink("grid")
        self.e1 = PowerConnection(instance, "power", motor, "power_in")
        self.e2 = PowerConnection(motor, "power_out", grid, "power")
        self.nw.add_conns(self.e1, self.e2)

    def test_CombustionChamber(self):
        """
        Test component properties of combustion chamber.
        """
        instance = CombustionChamber('combustion chamber')
        self.setup_CombustionChamber_network(instance)

        # connection parameter specification
        air = {'N2': 0.7556, 'O2': 0.2315, 'Ar': 0.0129}
        fuel = {'CO2': 0.04, 'CH4': 0.96}
        self.c1.set_attr(fluid=air, p=1, T=30)
        self.c2.set_attr(fluid=fuel, T=30)
        self.c3.set_attr(T=1200)

        # test specified thermal input for CombustionChamber
        instance.set_attr(ti=1e6)
        self.nw.solve('design')
        self.nw.assert_convergence()
        ti = (
            self.c2.m.val_SI * self.c2.fluid.val['CH4']
            * instance.fuels['CH4']['LHV']
        )
        msg = f'Value of thermal input must be {instance.ti.val}, is {ti}.'
        assert round(ti, 1) == round(instance.ti.val, 1), msg

        # test specified lamb for CombustionChamber
        self.c3.set_attr(T=None)
        instance.set_attr(lamb=1)
        self.nw.solve('design')
        self.nw.assert_convergence()
        o2 = round(self.c3.fluid.val['O2'], 4)
        msg = f'Value of oxygen in flue gas must be 0.0, is {o2}.'
        assert 0.0 == o2, msg

        instance.set_attr(lamb=0.75)
        self.nw.solve('design')

        self.nw.assert_convergence()
        exc_CO2 = round(self.c3.fluid.val['CO2'], 4) 
        msg = f'Value of fuel in flue gas must be 0.1503, is {exc_CO2}.'
        assert exc_CO2== 0.1503, msg 

    def test_CombustionChamberCarbonMonoxide(self):
        instance = CombustionChamber('combustion chamber')
        self.setup_CombustionChamber_network(instance)

        # connection parameter specification
        air = {'N2': 0.7556, 'O2': 0.2315, 'Ar': 0.0129}
        fuel = {'CO': 1}
        self.c1.set_attr(fluid=air, p=1, T=30)
        self.c2.set_attr(fluid=fuel, T=30, m=1)
        instance.set_attr(lamb=3)

        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.nw.status == 0
        assert instance.fuels["CO"]["LHV"] == approx(10112000, 1e-3)

        molar_flow = {}
        for c in self.nw.conns["object"]:
            molar_flow[c.label] = {
                key: value["mass_fraction"]
                / value["wrapper"]._molar_mass * c.m.val_SI
                for key, value in c.fluid_data.items()
            }
        o2 = molar_flow["air"]["O2"]
        co2 = molar_flow["fluegas"]["CO2"]
        assert o2 == approx(co2 * 1.5, 1e-3)

        self.c3.set_attr(T=1500)
        instance.set_attr(lamb=None)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.c3.T.val == approx(1500)

    @mark.parametrize("registered,used", [
        ("n-Hexane", "n-Hexane"),
        ("n-Hexane", "nHexane"),
        ("nHexane", "n-Hexane"),
        ("nHexane", "nHexane"),
    ])
    def test_CombustionChamber_registered_fuel_aliases(
            self, register_fuel, registered, used
        ):
        """A registered fuel burns under any of its names."""
        register_fuel(registered, hf=-167.1)
        instance = CombustionChamber("combustion chamber")
        self.setup_CombustionChamber_network(instance)

        air = {"N2": 0.7556, "O2": 0.2315, "Ar": 0.0129}
        self.c1.set_attr(fluid=air, p=1, T=30)
        self.c2.set_attr(fluid={"CH4": 0.5, used: 0.5}, T=30, m=1)
        instance.set_attr(lamb=3)

        self.nw.solve("design")
        self.nw.assert_convergence()

        assert instance.fuel_list == {"CH4", used}
        assert self.c3.fluid.val[used] == approx(0, abs=1e-9)
        # n-hexane at 25 degC, gaseous fuel and gaseous water
        assert instance.fuels[used]["LHV"] == approx(45.1e6, rel=5e-3)

    @mark.parametrize("registered,used", [
        ("n-Hexane", "n-Hexane"),
        ("n-Hexane", "nHexane"),
        ("nHexane", "n-Hexane"),
        ("methane", "CH4"),
    ])
    def test_CombustionChamber_registered_LHV_aliases(
            self, register_fuel, registered, used
        ):
        """A registered lower heating value applies to any name of the fuel."""
        register_fuel(registered, hf=-100, LHV=40e6)
        instance = CombustionChamber("combustion chamber")
        self.setup_CombustionChamber_network(instance)

        air = {"N2": 0.7556, "O2": 0.2315, "Ar": 0.0129}
        self.c1.set_attr(fluid=air, p=1, T=30)
        self.c2.set_attr(fluid={used: 1}, T=30, m=1)
        instance.set_attr(lamb=3)

        self.nw.solve("design")
        self.nw.assert_convergence()

        assert instance.fuels[used]["LHV"] == 40e6
        assert instance.ti.val_SI == approx(40e6)

    def test_CombustionChamber_long_fluid_names(self):
        """Oxygen, nitrogen and the products may have any of their names."""
        results = []
        for o2, n2, co2, h2o, ch4 in [
                ("O2", "N2", "CO2", "H2O", "CH4"),
                ("Oxygen", "Nitrogen", "CarbonDioxide", "Water", "Methane")
            ]:
            self.setup_method()
            instance = CombustionChamber("combustion chamber")
            self.setup_CombustionChamber_network(instance)
            air = {n2: 0.7556, o2: 0.2315, "Ar": 0.0129, h2o: 0}
            self.c1.set_attr(fluid=air, p=1, T=30)
            self.c2.set_attr(fluid={co2: 0.04, ch4: 0.96}, T=30)
            self.c3.set_attr(T=1200)
            instance.set_attr(ti=1e6)

            self.nw.solve("design")
            self.nw.assert_convergence()
            assert set(self.c3.fluid.val) == {o2, n2, "Ar", co2, h2o, ch4}
            results.append((
                self.c1.m.val_SI, self.c3.fluid.val[o2],
                self.c3.fluid.val[co2], self.c3.fluid.val[h2o]
            ))

        assert results[1] == approx(results[0], rel=1e-6)

    def test_CombustionChamberNO(self):
        """
        Test component properties of combustion chamber.
        """
        instance = CombustionChamber('combustion chamber')
        self.setup_CombustionChamber_network_wNO(instance)

        # connection parameter specification
        air = {'N2': 0.7556, 'O2': 0.2315, 'Ar': 0.0129}
        fuel = {'CO2': 0.04, 'CH4': 0.96}
        self.c1.set_attr(fluid=air, p=1, T=30)
        self.c2.set_attr(fluid=fuel, T=30, m=0.2)
        instance.set_attr(lamb=1.5)
        self.cp.set_attr(eta_s=0.8, pr=10)
        self.nw.solve('design')

        self.c3.set_attr(T=1200)
        instance.set_attr(lamb=None)
        self.nw.solve('design')
        self.nw.assert_convergence()
        m_in1 = self.c1.m.val_SI
        m_in2 = self.c2.m.val_SI

        # test specification of f_nox == 0: Must be same result
        instance.set_attr(f_nox=0.0)
        self.nw.solve('design')
        assert approx(m_in1) == self.c1.m.val_SI
        assert approx(m_in2) == self.c2.m.val_SI
        assert approx(self.c3.fluid.val["NO"]) == 0

        # test specification of f_nox > 0
        f_nox = 0.01
        instance.set_attr(f_nox=f_nox)
        self.nw.solve('design')
        self.nw.assert_convergence()
        # here we need to actually check what is the expected result
        mass_NO = self.c3.fluid.val["NO"] * self.c3.m.val_SI
        mass_inlet = self.c1.m.val_SI + self.c2.m.val_SI
        assert approx(mass_NO) == mass_inlet * f_nox / 2

        M_NO = self.c3.fluid_data["NO"]["wrapper"]._molar_mass
        M_N2 = self.c1.fluid_data["N2"]["wrapper"]._molar_mass
        n_nitrogen_out = (
            self.c3.fluid.val["NO"] * self.c3.m.val_SI / M_NO
            + self.c3.fluid.val["N2"] * self.c3.m.val_SI / M_N2 * 2
        )
        n_nitrogen_in = self.c1.fluid.val["N2"] * self.c1.m.val_SI / M_N2 * 2
        assert approx(n_nitrogen_in) == n_nitrogen_out


    def test_DiabaticCombustionChamber_H2(self):
        instance = DiabaticCombustionChamber('combustion chamber')
        self.setup_CombustionChamber_network(instance)

        instance.set_attr(pr=0.95, eta=1)

        air = {'O2': 0.21, 'N2': 0.79}
        fuel = {'H2': 1}

        self.c1.set_attr(fluid=air, m=100, p=1, T=20)
        self.c2.set_attr(fluid=fuel, p=1, T=20)
        self.c3.set_attr(T=1000)

        self.nw.solve(mode='design')
        self.nw.assert_convergence()
        assert self.c3.fluid.val["O2"] > 0

    @mark.parametrize("fuel", [
        {'CH4': 1}, {'H2': 1}, {'CH4': 0.5, 'H2': 0.5},
        {'CH4': 0.6, 'CO2': 0.4}, {'H2': 0.5, 'N2': 0.5},
    ])
    @mark.parametrize("specification", ["outlet mass flow", "thermal input"])
    def test_DiabaticCombustionChamber_fuel_flow_from_generic_start(
            self, fuel, specification):
        """Air and fuel mass flow are results. The former fixed air to fuel
        ratio of the convergence check kept hydrogen rich and diverged,
        diluted fuels were not recognised as fuel at all."""
        instance = DiabaticCombustionChamber('combustion chamber')
        self.setup_CombustionChamber_network(instance)

        instance.set_attr(pr=1, eta=1)
        self.c1.set_attr(fluid={'O2': 0.21, 'N2': 0.79}, p=1, T=20)
        self.c2.set_attr(fluid=fuel, p=1, T=20)
        self.c3.set_attr(T=1200)
        if specification == "outlet mass flow":
            self.c3.set_attr(m=1)
        else:
            instance.set_attr(ti=1e6)

        self.nw.solve(mode='design')
        self.nw.assert_convergence()
        assert instance.lamb.val_SI > 1
        assert self.c2.m.val_SI > 0
        # complete combustion: no fuel left in the flue gas
        for f in instance.fuel_list:
            assert self.c3.fluid.val[f] == approx(0, abs=1e-9)
        if specification == "thermal input":
            ti = sum(
                self.c2.m.val_SI * x * instance.fuels[f]["LHV"]
                for f, x in fuel.items() if f in instance.fuels
            )
            assert ti == approx(1e6, rel=1e-6)

    @mark.parametrize("fuel, lamb, fuel_per_power", [
        ({'CH4': 1}, 2.605, 2.631),
        ({'H2': 1}, 3.072, 2.569),
    ])
    def test_gas_turbine_from_generic_starting_values(
            self, fuel, lamb, fuel_per_power):
        """Gas turbine with compressor and generator on one shaft, turbine
        power, inlet temperature and exhaust pressure given. The starting
        values are rich (lambda near 0.05), the convergence check has to
        lean them out; hydrogen diverged with the former fixed ratio."""
        cp = Compressor('compressor')
        cc = DiabaticCombustionChamber('combustion chamber')
        tu = Turbine('turbine')
        shaft = PowerBus('shaft', num_in=1, num_out=2)
        generator = Generator('generator')
        grid = PowerSink('grid')

        c1 = Connection(self.air, 'out1', cp, 'in1', label='1')
        c2 = Connection(cp, 'out1', cc, 'in1', label='2')
        c3 = Connection(cc, 'out1', tu, 'in1', label='3')
        c4 = Connection(tu, 'out1', self.fg, 'in1', label='4')
        c5 = Connection(self.fuel, 'out1', cc, 'in2', label='5')
        e1 = PowerConnection(tu, 'power', shaft, 'power_in1')
        e2 = PowerConnection(shaft, 'power_out1', cp, 'power')
        e3 = PowerConnection(shaft, 'power_out2', generator, 'power_in')
        e4 = PowerConnection(generator, 'power_out', grid, 'power')
        self.nw.add_conns(c1, c2, c3, c4, c5, e1, e2, e3, e4)

        cp.set_attr(eta_s=0.85, pr=20)
        cc.set_attr(pr=1, eta=0.95)
        tu.set_attr(eta_s=0.9, P=-1e6)
        generator.set_attr(eta=0.98)
        c1.set_attr(fluid={'O2': 0.21, 'N2': 0.79}, p=1.013, T=15)
        c3.set_attr(T=1200)
        c4.set_attr(p=1.013)
        c5.set_attr(fluid=fuel, p=20, T=25)

        self.nw.solve('design')
        self.nw.assert_convergence()
        assert cc.lamb.val_SI == approx(lamb, rel=1e-3)
        assert cc.ti.val_SI / e4.E.val_SI == approx(fuel_per_power, rel=1e-3)
        for f in fuel:
            assert c3.fluid.val[f] == approx(0, abs=1e-9)

    @mark.parametrize("fuel, pr", [
        ({"H2": 1}, 18), ({"CH4": 1}, 10), ({"CH4": 0.5, "H2": 0.5}, 10),
    ])
    def test_gas_turbine_electrical_power_high_inlet_temperature(
            self, fuel, pr):
        """Electrical power and a turbine inlet temperature above 1500 K
        given. The former outlet temperature clamp of the convergence check
        and its fixed flue gas composition windows diverged."""
        cp = Compressor("compressor")
        cc = DiabaticCombustionChamber("combustion chamber")
        tu = Turbine("turbine")
        shaft = PowerBus("shaft", num_in=1, num_out=2)
        generator = Generator("generator")
        grid = PowerSink("grid")

        c1 = Connection(self.air, "out1", cp, "in1", label="1")
        c2 = Connection(cp, "out1", cc, "in1", label="2")
        c3 = Connection(cc, "out1", tu, "in1", label="3")
        c4 = Connection(tu, "out1", self.fg, "in1", label="4")
        c5 = Connection(self.fuel, "out1", cc, "in2", label="5")
        e1 = PowerConnection(tu, "power", shaft, "power_in1")
        e2 = PowerConnection(shaft, "power_out1", cp, "power")
        e3 = PowerConnection(shaft, "power_out2", generator, "power_in")
        e4 = PowerConnection(generator, "power_out", grid, "power")
        self.nw.add_conns(c1, c2, c3, c4, c5, e1, e2, e3, e4)

        cp.set_attr(eta_s=0.88, pr=pr)
        cc.set_attr(pr=0.97, eta=0.99)
        tu.set_attr(eta_s=0.9)
        generator.set_attr(eta=0.985)
        c1.set_attr(
            fluid={"Ar": 0.0129, "N2": 0.7553, "CO2": 0.0004, "O2": 0.2314},
            p=1.013, T=15
        )
        c3.set_attr(T=1500)
        c4.set_attr(p=1.013)
        c5.set_attr(fluid=fuel, p=25, T=25)
        e4.set_attr(E=100e6)

        self.nw.solve("design")
        self.nw.assert_convergence()
        assert e4.E.val_SI == approx(100e6)
        assert cc.lamb.val_SI > 1

    def test_CombustionChamberHighTemperature(self):
        instance = CombustionChamber('combustion chamber')
        self.setup_CombustionChamber_network(instance)

        # connection parameter specification
        air = {'N2': 0.8, 'O2': 0.2}
        fuel = {'CH4': 1}
        self.c1.set_attr(fluid=air, p=1, T=30, m=1)
        self.c2.set_attr(fluid=fuel, T=30)
        self.c3.set_attr(T=1200)
        self.nw.solve('design')
        assert self.nw.status == 0
        # a good guess for outlet fluid composition is necessary
        self.c3.set_attr(T=None)
        instance.set_attr(lamb=1)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.c3.T.val_SI == approx(2110, abs=0.1)

    def test_DiabaticCombustionChamber(self):
        """
        Test component properties of diabatic combustion chamber.
        """
        instance = DiabaticCombustionChamber('combustion chamber')
        self.setup_CombustionChamber_network(instance)

        # connection parameter specification
        air = {'N2': 0.7556, 'O2': 0.2315, 'Ar': 0.0129}
        fuel = {'CO2': 0.04, 'CH4': 0.96}
        self.c1.set_attr(fluid=air, p=1.2, T=30)
        self.c2.set_attr(fluid=fuel, T=30, p=1.5)
        self.c3.set_attr(T=1200)

        pr = 0.97
        instance.set_attr(pr=pr, eta=0.95, ti=1e6)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.nw.status == 0

        valid = round(self.c1.p.val * pr, 2)
        check = round(self.c3.p.val, 2)

        # test outlet pressure value
        msg = (
            f'Value of outlet pressure must be {valid}, the actual value is '
            f'{check}.'
        )
        assert valid == check, msg

        # test invalid pressure ratio
        instance.set_attr(pr=None)
        self.c1.set_attr(p=1.2)
        self.c2.set_attr(p=1.5)
        self.c3.set_attr(p=1.3)
        self.nw.solve('design')
        self.nw.assert_convergence()

        valid = round(self.c3.p.val / self.c1.p.val, 2)
        check = round(instance.pr.val, 2)
        msg = (
            f'Value of pressure ratio must be {valid}, the actual value is '
            f'{check}.'
        )
        assert valid == check, msg

        # test invalid pressure specification -> leading to linear dependency
        instance.set_attr(pr=pr)
        self.c2.set_attr(p=None)
        self.c3.set_attr(p=1.3)
        with raises(TESPyNetworkError):
            self.nw.solve('design')

    def test_CombustionEngine(self):
        """Test component properties of combustion engine."""
        instance = CombustionEngine('combustion engine')
        self.setup_CombustionEngine_network(instance)
        eta_char = CharLine(x=[0.5, 0.75, 1.0], y=[0.9, 0.98, 1])
        self.nw.get_comp("motor").set_attr(
            eta=0.98, design=["eta"], offdesign=["eta_char"],
            eta_char=eta_char
        )

        air = {'N2': 0.7556, 'O2': 0.2315, 'Ar': 0.0129}
        fuel = {'CO2': 0.04, 'CH4': 0.96}
        water1 = {'H2O': 1}
        water2 = {'H2O': 1}

        # connection parametrisation
        instance.set_attr(
            pr1=0.99, pr2=0.99, lamb=1.0,
            design=['pr1', 'pr2'], offdesign=['zeta1_d4', 'zeta2_d4']
        )
        self.c1.set_attr(p=5, T=30, fluid=air)
        self.c2.set_attr(T=30, fluid=fuel)
        self.c4.set_attr(p=3, T=60, m=50, fluid=water1)
        self.c5.set_attr(p=3, T=80, m=50, fluid=water2)

        # test specified thermal input
        ti = 1e6
        instance.set_attr(ti=ti)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert self.nw.status == 0
        design_state = self.nw.save()
        # calculate in offdesign mode
        self.nw.solve('offdesign', design_path=design_state)
        self.nw.assert_convergence()
        msg = f'Value of thermal input must be {ti}, is {instance.ti.val}.'
        assert round(ti, 1) == round(instance.ti.val, 1), msg
        instance.set_attr(ti=None)
        assert instance.characteristics_in_use() == [
            "tiP_char", "Q1_char", "Q2_char", "Qloss_char"
        ]
        assert instance.get_char_inputs("tiP_char") == approx((1.0,))

        # test specified heat output 1
        instance.set_attr(Q1=instance.Q1.val)
        self.nw.solve('offdesign', design_path=design_state)
        self.nw.assert_convergence()
        # heat output is at design point value, thermal input must therefore
        # not have changed
        msg = f'Value of thermal input must be {ti}, is {instance.ti.val}.'
        assert round(ti, 1) == round(instance.ti.val, 1), msg

        # calculate heat output over cooling loop
        heat1 = self.c4.m.val_SI * (self.c6.h.val_SI - self.c4.h.val_SI)
        msg = f'Value of heat output 1 must be {-heat1}, is {instance.Q1.val}.'
        assert round(heat1, 1) == -round(instance.Q1.val, 1), msg
        instance.set_attr(Q1=None)

        # test specified heat output 2
        instance.set_attr(Q2=1.2 * instance.Q2.val)
        self.nw.solve('offdesign', design_path=design_state)
        self.nw.assert_convergence()

        # calculate heat output over cooling loop
        heat2 = self.c5.m.val_SI * (self.c7.h.val_SI - self.c5.h.val_SI)
        msg = f'Value of heat output 2 must be {-heat2}, is {instance.Q2.val}.'
        assert round(heat2, 1) == -round(instance.Q2.val, 1), msg

        # test specified heat loss
        instance.set_attr(Q2=None, Qloss=-1e5)
        self.nw.solve('offdesign', design_path=design_state)
        self.nw.assert_convergence()
        msg = f'Value of heat loss must be {-1e5}, is {instance.Qloss.val}.'
        assert round(-1e5, 1) == round(instance.Qloss.val, 1), msg

        # test connector specification
        instance.set_attr(Qloss=None)
        self.e2.set_attr(E=400e5)
        self.nw.solve('offdesign', design_path=design_state)
        self.nw.assert_convergence()
        msg = (
            f'Value of power must be {-self.e1.E.val}, is '
            f'{instance.P.val}.'
        )
        assert round(-self.e1.E.val, 1) == round(instance.P.val, 1), msg
