# -*- coding: utf-8

"""Module for testing components of type separator.
This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_separator.py
SPDX-License-Identifier: MIT
"""

from pytest import approx
from pytest import mark
from pytest import param
from pytest import raises

from tespy.components import Separator
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Valve
from tespy.connections import Connection
from tespy.connections import Ref
from tespy.networks import Network
from tespy.tools.helpers import TESPyComponentError


class TestSeparator:

    def setup_method(self):
        self.nwk = Network()
        self.nwk.units.set_defaults(**{
            "pressure": "bar", "pressure_difference": "bar",
            "temperature": "degC", "enthalpy": "kJ/kg"
        })
        self.nwk.iterinfo = False

        so = Source("Source")
        sep = Separator("Separator")
        si1 = Sink("Sink 1")
        si2 = Sink("Sink 2")

        c1 = Connection(so, "out1", sep, "in1", label="1")
        c2 = Connection(sep, "out1", si1, "in1", label="2")
        c3 = Connection(sep, "out2", si2, "in1", label="3")

        self.nwk.add_conns(c1, c2, c3)

    def test_coupled_enthalpies(self):
        """This tests if the energy balance equation handles linear dependent
        enthalpy at one inlet and one outlet"""
        c1, c2, c3 = self.nwk.get_conn(["1", "2", "3"])
        c1.set_attr(fluid={"N2": 0.5, "O2": 0.5}, m=5, p=10, T=50)
        c2.set_attr(fluid={"N2": 1, "O2": 0})
        c3.set_attr(fluid={"O2": 1, "N2": 0})

        self.nwk.solve("design")
        self.nwk.assert_convergence()
        assert self.nwk.status == 0
        assert c2.T.val == approx(c1.T.val)

        c1.set_attr(T=None)
        c2.set_attr(h=Ref(c1, 1, 23))
        self.nwk.solve("design", max_iter=500)
        self.nwk.assert_convergence()
        assert c2.T.val_SI == approx(c1.T.val_SI, abs=1e-3)
        assert c2.T.val == approx(102.007, abs=1e-3)

    def test_outlet_composition_omits_fluid(self):
        """An outlet composition that sums to one without naming every fluid
        of the branch must work: the presolver fixes the omitted fluid at
        zero and removes it from the fluid vector of that outlet"""
        c1, c2, c3 = self.nwk.get_conn(["1", "2", "3"])
        c1.set_attr(fluid={"N2": 0.7, "O2": 0.2, "Ar": 0.1}, m=10, p=1, T=20)
        c2.set_attr(fluid={"N2": 0.5, "O2": 0.5}, m=1)

        self.nwk.solve("design")
        self.nwk.assert_convergence()
        assert c2.fluid.val.get("Ar", 0) == 0
        assert c3.m.val_SI == approx(9)
        assert c3.fluid.val["N2"] == approx(6.5 / 9)
        assert c3.fluid.val["O2"] == approx(1.5 / 9)
        assert c3.fluid.val["Ar"] == approx(1 / 9)

    def test_balance_of_fluid_fixed_on_all_connections(self):
        """A fluid, which is not variable on any connection, still needs its
        balance: here it determines the mass flow of the first outlet"""
        c1, c2, c3 = self.nwk.get_conn(["1", "2", "3"])
        c1.set_attr(fluid={"N2": 0.7, "O2": 0.2, "Ar": 0.1}, m=10, p=1, T=20)
        c2.set_attr(fluid={"N2": 1, "O2": 0, "Ar": 0})
        c3.set_attr(fluid={"N2": 0}, fluid0={"O2": 0.5, "Ar": 0.5})

        self.nwk.solve("design")
        self.nwk.assert_convergence()
        assert c2.m.val_SI == approx(7)
        assert c3.m.val_SI == approx(3)
        assert c3.fluid.val["O2"] == approx(2 / 3)
        assert c3.fluid.val["Ar"] == approx(1 / 3)


def test_separator_with_inherited_inlet_composition():
    """The composition of the inlet is known from a connection further
    upstream and all outlet compositions are specified"""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(pressure="bar", pressure_difference="bar", temperature="degC")
    valve = Valve("valve")
    separator = Separator("separator")
    c1 = Connection(Source("source"), "out1", valve, "in1", label="1")
    c2 = Connection(valve, "out1", separator, "in1", label="2")
    c3 = Connection(separator, "out1", Sink("sink 1"), "in1", label="3")
    c4 = Connection(separator, "out2", Sink("sink 2"), "in1", label="4")
    nw.add_conns(c1, c2, c3, c4)

    c1.set_attr(fluid={"N2": 0.8, "O2": 0.2}, m=5, p=2, T=20)
    c2.set_attr(p=1)
    c3.set_attr(fluid={"N2": 1, "O2": 0})
    c4.set_attr(fluid={"N2": 0, "O2": 1})

    nw.solve("design")
    nw.assert_convergence()
    assert c3.m.val_SI == approx(4)
    assert c4.m.val_SI == approx(1)


def test_separator_with_all_compositions_specified():
    """Three fluids are separated into three pure streams: with all
    compositions known, the fluid balances determine all mass flows"""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(pressure="bar", pressure_difference="bar", temperature="degC")
    separator = Separator("separator", num_out=3)
    c1 = Connection(Source("source"), "out1", separator, "in1", label="1")
    c2 = Connection(separator, "out1", Sink("sink 1"), "in1", label="2")
    c3 = Connection(separator, "out2", Sink("sink 2"), "in1", label="3")
    c4 = Connection(separator, "out3", Sink("sink 3"), "in1", label="4")
    nw.add_conns(c1, c2, c3, c4)

    c1.set_attr(fluid={"N2": 0.7, "O2": 0.2, "Ar": 0.1}, m=10, p=1, T=20)
    c2.set_attr(fluid={"N2": 1, "O2": 0, "Ar": 0})
    c3.set_attr(fluid={"N2": 0, "O2": 1, "Ar": 0})
    c4.set_attr(fluid={"N2": 0, "O2": 0, "Ar": 1})

    nw.solve("design")
    nw.assert_convergence()
    assert c2.m.val_SI == approx(7)
    assert c3.m.val_SI == approx(2)
    assert c4.m.val_SI == approx(1)


def test_separator_with_undetermined_split(caplog):
    """Two outlets of the same composition: nothing determines how the mass
    flow splits between them, which the structural analysis reports"""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(pressure="bar", pressure_difference="bar", temperature="degC")
    separator = Separator("separator", num_out=3)
    c1 = Connection(Source("source"), "out1", separator, "in1", label="1")
    c2 = Connection(separator, "out1", Sink("sink 1"), "in1", label="2")
    c3 = Connection(separator, "out2", Sink("sink 2"), "in1", label="3")
    c4 = Connection(separator, "out3", Sink("sink 3"), "in1", label="4")
    nw.add_conns(c1, c2, c3, c4)

    c1.set_attr(fluid={"N2": 0.7, "O2": 0.2, "Ar": 0.1}, m=10, p=1, T=20)
    c2.set_attr(fluid={"N2": 1, "O2": 0, "Ar": 0})
    c3.set_attr(fluid={"N2": 1, "O2": 0, "Ar": 0})
    c4.set_attr(fluid={"N2": 0, "O2": 2 / 3, "Ar": 1 / 3})

    nw.solve("design")
    assert nw.status != 0
    assert "structurally singular" in caplog.text


REDUNDANT_SPECIFICATION_CASES = [
    param(
        [
            {"fluid": {"N2": 1, "O2": 0, "Ar": 0}},
            {"fluid": {"N2": 0, "O2": 2 / 3, "Ar": 1 / 3}}
        ], id="complete outlet compositions"
    ),
    param(
        [
            {"fluid": {"N2": 1, "O2": 0, "Ar": 0}},
            {"fluid": {"N2": 0, "O2": 2 / 3}}
        ], id="all mass fractions but one"
    ),
    param(
        [
            {"fluid": {"N2": 1, "O2": 0, "Ar": 0}},
            {"fluid": {"N2": 0, "O2": 1, "Ar": 0}},
            {"fluid": {"N2": 0, "O2": 0, "Ar": 1}, "m": 1}
        ], id="pure outlets and a mass flow"
    ),
]


@mark.parametrize("outlet_specifications", REDUNDANT_SPECIFICATION_CASES)
def test_separator_with_redundant_specification(outlet_specifications):
    """More fluid balances than unknown mass flows and mass fractions: the
    separator names itself and the number of specifications to remove"""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(pressure="bar", pressure_difference="bar", temperature="degC")
    separator = Separator("air separator", num_out=len(outlet_specifications))
    c1 = Connection(Source("source"), "out1", separator, "in1", label="1")
    nw.add_conns(c1)
    c1.set_attr(fluid={"N2": 0.7, "O2": 0.2, "Ar": 0.1}, m=10, p=1, T=20)
    for i, specification in enumerate(outlet_specifications):
        c = Connection(separator, f"out{i + 1}", Sink(f"sink {i + 1}"), "in1")
        nw.add_conns(c)
        c.set_attr(**specification)

    with raises(TESPyComponentError, match="air separator.*Remove 1 "):
        nw.solve("design")


def test_separator_with_presolved_outlet_enthalpy():
    """A temperature specified downstream of an outlet presolves the outlet
    enthalpy, the separator's equal temperature equation must handle that"""
    nw = Network()
    nw.units.set_defaults(pressure="bar", pressure_difference="bar", temperature="degC")
    separator = Separator("separator")
    valve = Valve("valve")
    c1 = Connection(Source("source"), "out1", separator, "in1", label="1")
    c2 = Connection(separator, "out1", valve, "in1", label="2")
    c3 = Connection(valve, "out1", Sink("sink 1"), "in1", label="3")
    c4 = Connection(separator, "out2", Sink("sink 2"), "in1", label="4")
    nw.add_conns(c1, c2, c3, c4)

    c1.set_attr(fluid={"O2": 0.23, "N2": 0.77}, m=5, p=1)
    c2.set_attr(fluid={"O2": 0.1, "N2": 0.9}, m=1)
    c3.set_attr(T=20, p=0.9)
    c4.set_attr(fluid0={"O2": 0.5, "N2": 0.5})

    nw.solve("design")
    nw.assert_convergence()

    assert c1.T.val_SI == approx(c4.T.val_SI)
    assert c4.fluid.val["O2"] == approx((0.23 * 5 - 0.1) / 4)
