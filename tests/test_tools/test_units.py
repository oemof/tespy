# -*- coding: utf-8

"""Module for testing helper functions.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tests/test_tools/test_units.py

SPDX-License-Identifier: MIT
"""
import json
import warnings
from types import SimpleNamespace
from typing import Callable

from pint import UnitRegistry
from pytest import approx
from pytest import fixture
from pytest import mark
from pytest import raises
from pytest import warns

from tespy.components import SimpleHeatExchanger
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Subsystem
from tespy.connections import Connection
from tespy.connections import Ref
from tespy.networks import Network
from tespy.tools.units import Units


def test_units_set_defaults_incompatible():
    units = Units()
    with raises(ValueError):
        units.set_defaults(temperature="meter")


def test_units_set_defaults_temperature_difference_incompatible():
    units = Units()
    with raises(ValueError):
        units.set_defaults(temperature_difference="degC")


@mark.parametrize("value, unit", [(5, "K"), (9, "°R"), (5, "Δ°C")])
def test_units_set_defaults_temperature_difference_symbol(value, unit):
    units = Units()
    units.set_defaults(temperature_difference=unit)
    value_SI = units.value_to_SI(value, unit, "temperature_difference")
    assert value_SI == approx(5)


def test_units_set_ureg():
    units = Units()
    ureg = units.ureg
    ureg_custom = UnitRegistry()
    units.set_ureg(ureg_custom)
    assert units.ureg is not ureg
    assert units.ureg is ureg_custom


def test_units_exponent_shorthand_with_prefix():
    units = Units()
    for ureg in [units.ureg, UnitRegistry()]:
        units.set_ureg(ureg)
        Q = units.ureg.Quantity
        assert Q(1, "cm3").to("m**3").magnitude == approx(1e-6)
        assert Q(1, "dm3").to("m**3").magnitude == approx(1e-3)
        assert Q(1, "mm2").to("m**2").magnitude == approx(1e-6)
        assert Q(1, "km2").to("m**2").magnitude == approx(1e6)
        assert Q(1, "kJ/kgK").to("J/kg/K").magnitude == approx(1e3)
        assert Q(1, "eps0").to_base_units().magnitude == approx(8.854e-12, rel=1e-3)


def _build_pipe_network() -> SimpleNamespace:
    nw: Network = Network()
    source: Source = Source("source")
    sink: Sink = Sink("sink")
    pipe: SimpleHeatExchanger = SimpleHeatExchanger("pipe")
    c1: Connection = Connection(source, "out1", pipe, "in1", label="c1")
    c2: Connection = Connection(pipe, "out1", sink, "in1", label="c2")
    nw.add_conns(c1, c2)
    return SimpleNamespace(nw=nw, c1=c1, c2=c2, pipe=pipe)


def _load_pipe_network(data: dict) -> SimpleNamespace:
    nw: Network = Network.from_dict(data)
    return SimpleNamespace(
        nw=nw,
        c1=nw.get_conn("c1"),
        c2=nw.get_conn("c2"),
        pipe=nw.get_comp("pipe"),
    )


def _assert_plain_ref_delta_in_psi(setup: SimpleNamespace):
    """5 bar minus 2 bar, the delta is reported in the default unit"""
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    assert setup.c2.p.val_SI == approx(3e5)
    assert setup.c2.p.reference.ref.delta == approx(-29.00755, rel=1e-5)


@fixture
def pipe_network() -> SimpleNamespace:
    """Source -> SimpleHeatExchanger -> Sink in SI units, not specified"""
    return _build_pipe_network()


@fixture
def pipe_network_bar_degC(pipe_network) -> SimpleNamespace:
    setup: SimpleNamespace = pipe_network
    setup.nw.units.set_defaults(
        temperature="degC", pressure="bar", pressure_difference="bar"
    )
    return setup


@fixture
def pipe_specified_SI(pipe_network) -> SimpleNamespace:
    setup: SimpleNamespace = pipe_network
    setup.c1.set_attr(fluid={"water": 1}, m=1, T=293.15, p=5e5)
    setup.pipe.set_attr(Q=0, dp=1e5)
    return setup


@fixture
def pipe_design(pipe_network_bar_degC) -> SimpleNamespace:
    setup: SimpleNamespace = pipe_network_bar_degC
    setup.c1.set_attr(fluid={"water": 1}, m=1, T=20, p=5)
    setup.pipe.set_attr(Q=0, dp=1)
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    return setup


@fixture
def build_ref_delta_design(
    pipe_network_bar_degC
) -> Callable[[float, str | None], SimpleNamespace]:
    """The outlet pressure references the inlet pressure of 5 bar with a
    delta, which is a plain number or a quantity in the given unit"""
    def _build(delta: float, unit: str | None = None) -> SimpleNamespace:
        setup: SimpleNamespace = pipe_network_bar_degC
        if unit is not None:
            delta = setup.nw.units.ureg.Quantity(delta, unit)
        setup.c1.set_attr(fluid={"water": 1}, m=1, T=20, p=5)
        setup.pipe.set_attr(Q=0)
        setup.c2.set_attr(p=Ref(setup.c1, 1, delta))
        setup.nw.solve("design")
        setup.nw.assert_convergence()
        return setup

    return _build


@fixture
def build_subsystem_network() -> Callable[[SimpleNamespace], SimpleNamespace]:
    """Wrap a pipe network into a subsystem and place it in a new network"""
    def _build(source: SimpleNamespace, **kwargs) -> SimpleNamespace:
        sub: Subsystem = Subsystem.from_network("sub", source.nw, **kwargs)
        nw: Network = Network()
        c_in: Connection = Connection(
            Source("source"), "out1", sub.inlet, "in1", label="in"
        )
        c_out: Connection = Connection(
            sub.outlet, "out1", Sink("sink"), "in1", label="out"
        )
        nw.add_conns(c_in, c_out)
        nw.add_subsystems(sub)
        return SimpleNamespace(
            nw=nw,
            c_in=c_in,
            c_out=c_out,
            sub=sub,
            c2=sub.get_conn("c2"),
            pipe=sub.get_comp("pipe"),
        )

    return _build


class TestPressureDifferenceUnit:

    def test_pressure_difference_unit_in_bar(self, pipe_network_bar_degC):
        """With pressure and pressure_difference in bar, dp=1 means 1 bar."""
        setup: SimpleNamespace = pipe_network_bar_degC
        setup.c1.set_attr(fluid={"water": 1}, m=1, T=20, p=5)
        setup.pipe.set_attr(Q=0, dp=1)

        setup.nw.solve("design")

        assert approx(setup.c1.p.val - setup.c2.p.val) == setup.pipe.dp.val
        assert approx(setup.c1.p.val_SI - setup.c2.p.val_SI) == 1e5

    def test_pressure_difference_unit_independent_from_pressure_unit(
        self, pipe_network
    ):
        """pressure_difference unit must be independent of the pressure unit.

        When pressure='bar' and pressure_difference='Pa', dp=100000 (Pa) must
        produce the same 1 bar pressure drop as in the previous test.  The .val
        of dp (100 000) will differ from the .val difference of inlet and outlet
        pressures (1.0 bar).
        """
        setup: SimpleNamespace = pipe_network
        setup.nw.units.set_defaults(
            pressure="bar", pressure_difference="Pa", temperature="degC"
        )
        setup.c1.set_attr(fluid={"water": 1}, m=1, T=20, p=5)
        setup.pipe.set_attr(Q=0, dp=1e5)

        setup.nw.solve("design")

        # dp.val is in Pa, calculated difference from pressure values in bar
        p_diff_bar = setup.c1.p.val - setup.c2.p.val
        assert p_diff_bar != approx(setup.pipe.dp.val)
        # but the underlying SI values must agree: 1 bar = 100 000 Pa
        assert approx(setup.c1.p.val_SI - setup.c2.p.val_SI) == setup.pipe.dp.val_SI


class TestDefaultChange:

    def test_set_defaults_no_warning_before_solve(self, pipe_network):
        setup: SimpleNamespace = pipe_network
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            setup.nw.units.set_defaults(temperature="degF")

    def test_set_defaults_after_solve_warns(self, pipe_design):
        setup: SimpleNamespace = pipe_design
        with warns(UserWarning, match="changing default units"):
            setup.nw.units.set_defaults(temperature="degF")

    def test_default_change_preserves_physical_values(self, pipe_design):
        setup: SimpleNamespace = pipe_design
        T_spec_SI = setup.c1.T.val_SI
        T_result_SI = setup.c2.T.val_SI

        with warns(UserWarning):
            setup.nw.units.set_defaults(temperature="degF")
        setup.nw.solve("design")

        assert setup.c1.T.unit == "degree_Fahrenheit"
        assert setup.c1.T.val == approx(68.0)
        assert setup.c1.T.val_SI == approx(T_spec_SI)
        assert setup.c2.T.unit == "degree_Fahrenheit"
        assert setup.c2.T.val_SI == approx(T_result_SI)

    def test_respecified_uses_new_defaults(self, pipe_design):
        setup: SimpleNamespace = pipe_design

        with warns(UserWarning):
            setup.nw.units.set_defaults(temperature="degF")
        setup.c1.set_attr(T=68)
        setup.nw.solve("design")

        assert setup.c1.T.unit == "degree_Fahrenheit"
        assert setup.c1.T.val_SI == approx(293.15)

    def test_specified_quantity_keeps_unit_on_default_change(self, pipe_design):
        setup: SimpleNamespace = pipe_design
        setup.c1.set_attr(T=setup.nw.units.ureg.Quantity(20, "degC"))
        setup.nw.solve("design")

        with warns(UserWarning):
            setup.nw.units.set_defaults(temperature="degF")
        setup.nw.solve("design")

        assert setup.c1.T.unit == "degree_Celsius"
        assert setup.c1.T.val == approx(20.0)
        assert setup.c1.T.val_SI == approx(293.15)
        assert setup.c2.T.unit == "degree_Fahrenheit"


class TestRefDelta:

    def test_ref_delta_preserved_on_default_change(self, build_ref_delta_design):
        setup: SimpleNamespace = build_ref_delta_design(-2)
        ref: Ref = setup.c2.p.reference.ref
        assert ref.delta_SI == approx(-2e5)
        assert setup.c2.p.val_SI == approx(3e5)

        with warns(UserWarning):
            setup.nw.units.set_defaults(pressure_difference="psi")
        setup.nw.solve("design")

        assert ref.delta_SI == approx(-2e5)
        assert ref.delta == approx(-29.00755, rel=1e-5)
        assert setup.c2.p.val_SI == approx(3e5)

    def test_respecified_ref_delta_uses_new_defaults(
        self, build_ref_delta_design
    ):
        setup: SimpleNamespace = build_ref_delta_design(-2)

        with warns(UserWarning):
            setup.nw.units.set_defaults(pressure_difference="psi")
        setup.c2.set_attr(p=Ref(setup.c1, 1, -1))
        setup.nw.solve("design")

        assert setup.c2.p.reference.ref.delta_SI == approx(-6894.757, rel=1e-5)
        assert setup.c2.p.val_SI == approx(5e5 - 6894.757, rel=1e-5)

    def test_ref_quantity_delta_pinned_on_default_change(
        self, build_ref_delta_design
    ):
        setup: SimpleNamespace = build_ref_delta_design(-2, "bar")
        ref: Ref = setup.c2.p.reference.ref
        assert ref.delta_SI == approx(-2e5)
        assert setup.c2.p.val_SI == approx(3e5)

        with warns(UserWarning):
            setup.nw.units.set_defaults(pressure_difference="psi")
        setup.nw.solve("design")

        assert ref.delta_SI == approx(-2e5)
        assert str(ref.delta.units) == "bar"
        assert setup.c2.p.val_SI == approx(3e5)

    def test_ref_quantity_delta_export_import(self, build_ref_delta_design):
        setup: SimpleNamespace = build_ref_delta_design(-2, "bar")
        loaded: SimpleNamespace = _load_pipe_network(setup.nw.export())

        ref: Ref = loaded.c2.p.reference.ref
        assert ref.delta.magnitude == approx(-2)
        assert str(ref.delta.units) == "bar"

        loaded.nw.solve("design")
        loaded.nw.assert_convergence()
        assert loaded.c2.p.val_SI == approx(3e5)

    def test_ref_quantity_delta_save_restore_specifications(
        self, build_ref_delta_design
    ):
        setup: SimpleNamespace = build_ref_delta_design(-2, "bar")
        data = setup.nw.save_specifications()

        setup.nw.clear_specifications()
        setup.nw.restore_specifications(data)

        ref: Ref = setup.c2.p.reference.ref
        assert ref.delta.magnitude == approx(-2)
        assert str(ref.delta.units) == "bar"

        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert setup.c2.p.val_SI == approx(3e5)

    def test_ref_delta_default_change_after_import(self, build_ref_delta_design):
        setup: SimpleNamespace = build_ref_delta_design(-2)
        loaded: SimpleNamespace = _load_pipe_network(setup.nw.export())
        loaded.nw.units.set_defaults(pressure_difference="psi")
        _assert_plain_ref_delta_in_psi(loaded)

    def test_ref_delta_default_change_after_import_without_unit(
        self, build_ref_delta_design
    ):
        """exports of older versions do not hold the unit of the delta"""
        setup: SimpleNamespace = build_ref_delta_design(-2)
        data = setup.nw.export()
        ref_data = data["Connection"]["Connection"]["c2"]["p_ref"]
        del ref_data["delta_unit"]
        del ref_data["delta_unit_pinned"]
        loaded: SimpleNamespace = _load_pipe_network(data)
        loaded.nw.units.set_defaults(pressure_difference="psi")
        _assert_plain_ref_delta_in_psi(loaded)

    def test_ref_delta_default_change_before_export(
        self, build_ref_delta_design
    ):
        setup: SimpleNamespace = build_ref_delta_design(-2)
        with warns(UserWarning):
            setup.nw.units.set_defaults(pressure_difference="psi")
        _assert_plain_ref_delta_in_psi(_load_pipe_network(setup.nw.export()))

    def test_ref_delta_default_change_before_restore(
        self, build_ref_delta_design
    ):
        setup: SimpleNamespace = build_ref_delta_design(-2)
        data = setup.nw.save_specifications()
        with warns(UserWarning):
            setup.nw.units.set_defaults(pressure_difference="psi")
        setup.nw.restore_specifications(data)
        _assert_plain_ref_delta_in_psi(setup)


class TestExportImport:

    def test_export_plain_values_without_unit(self, pipe_network_bar_degC):
        """Only specified values carry a unit in the export, unspecified values
        are interpreted in the default units of the network they are loaded to"""
        setup: SimpleNamespace = pipe_network_bar_degC
        setup.c1.set_attr(fluid={"water": 1}, m=1, T=20, p=5)
        setup.pipe.set_attr(Q=0, dp=1)

        data = setup.nw.export()
        c1_data = data["Connection"]["Connection"]["c1"]
        c2_data = data["Connection"]["Connection"]["c2"]
        pipe_data = data["Component"]["SimpleHeatExchanger"]["pipe"]

        assert c1_data["T"]["unit"] == "degree_Celsius"
        assert c1_data["p"]["unit"] == "bar"
        assert c2_data["T"]["unit"] is None
        assert c2_data["p"]["unit"] is None
        assert pipe_data["pr"]["unit"] is None

        # calculated values carry the unit they are reported in
        setup.nw.solve("design")
        data = setup.nw.export()
        c2_data = data["Connection"]["Connection"]["c2"]
        pipe_data = data["Component"]["SimpleHeatExchanger"]["pipe"]
        assert c2_data["T"]["unit"] == "degree_Celsius"
        assert c2_data["T"]["val"] == approx(setup.c2.T.val)
        assert pipe_data["pr"]["unit"] == "dimensionless"

    def test_import_ignores_file_units_of_unspecified_values(
        self, pipe_specified_SI
    ):
        """Files of version 0.11.2 and earlier carry SI units on unspecified
        values, they must not pin the display unit of the imported values"""
        setup: SimpleNamespace = pipe_specified_SI
        data = setup.nw.export()
        data["Connection"]["Connection"]["c2"]["T"]["unit"] = "K"
        data["Connection"]["Connection"]["c2"]["p"]["unit"] = "Pa"
        data["Component"]["SimpleHeatExchanger"]["pipe"]["Q"]["unit"] = "W"

        loaded: SimpleNamespace = _load_pipe_network(data)
        loaded.nw.units.set_defaults(
            temperature="degC", pressure="bar", pressure_difference="bar",
            heat="kW"
        )
        loaded.pipe.set_attr(Q=None)
        loaded.c2.set_attr(T=20)
        loaded.nw.solve("design")
        loaded.nw.assert_convergence()

        assert loaded.c2.p.unit == "bar"
        assert loaded.c2.p.val == approx(4)
        assert loaded.c2.T.unit == "degree_Celsius"
        assert loaded.pipe.Q.unit == "kilowatt"

    def test_incompatible_file_unit_rejected_on_import(self, pipe_specified_SI):
        setup: SimpleNamespace = pipe_specified_SI
        data = setup.nw.export()
        data["Connection"]["Connection"]["c1"]["T"]["unit"] = "bar"
        with raises(ValueError, match="not compatible with temperature"):
            Network.from_dict(data)


class TestSubsystemFromNetwork:

    def test_subsystem_from_network_uses_target_network_units(
        self, pipe_network, build_subsystem_network
    ):
        """A subsystem created from a network reports in the default units of
        the network it is added to, not in the units of the source network"""
        source: SimpleNamespace = pipe_network
        source.nw.units.set_defaults(
            temperature="degF", pressure="MPa", pressure_difference="kPa"
        )
        source.c1.set_attr(fluid={"water": 1}, m=1, T=68, p=0.5)
        source.pipe.set_attr(Q=0, dp=100)

        setup: SimpleNamespace = build_subsystem_network(source)
        setup.nw.units.set_defaults(
            temperature="degC", pressure="bar", pressure_difference="bar"
        )
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        results = setup.nw.results["Connection"]
        assert setup.c2.p.unit == "bar"
        assert setup.c2.p.val == approx(4)
        assert setup.c2.T.unit == "degree_Celsius"
        assert setup.c2.T.val == approx(20, abs=0.1)
        assert results.loc["sub_c2", "p_unit"] == "bar"
        assert results.loc["sub_c2", "T_unit"] == "degree_Celsius"

    @mark.parametrize("unit", [None, "bar"], ids=["plain", "quantity"])
    def test_subsystem_from_network_keeps_ref_delta_unit(
        self, build_ref_delta_design, build_subsystem_network, unit
    ):
        source: SimpleNamespace = build_ref_delta_design(-2, unit)

        setup: SimpleNamespace = build_subsystem_network(source)
        setup.nw.units.set_defaults(pressure_difference="psi")
        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.c2.p.val_SI == approx(3e5)

    def test_subsystem_from_network_keeps_starting_value_units(
        self, pipe_network_bar_degC, build_subsystem_network
    ):
        """Starting values taken from a solved network keep the units of that
        network, independent of the defaults of the target network"""
        source: SimpleNamespace = pipe_network_bar_degC
        source.nw.units.set_defaults(enthalpy="kJ/kg", mass_flow="t/h")
        source.c1.set_attr(fluid={"water": 1}, m=3.6, T=20, p=5)
        source.pipe.set_attr(Q=0, dp=1)
        source.nw.solve("design")
        source_state = {
            key: source.c2.get_attr(key).val_SI for key in ("m", "p", "h")
        }

        setup: SimpleNamespace = build_subsystem_network(
            source, keep="starting_values"
        )
        setup.c_in.set_attr(fluid={"water": 1}, m=1, T=293.15, p=5e5)
        setup.pipe.set_attr(Q=0, dp=1e5)

        # after preprocessing the starting values hold the state of the source
        # network in SI, the starting value units are the ones of the source
        setup.nw.solve("design", init_only=True)
        for key, value_SI in source_state.items():
            assert setup.c2.get_attr(key).val_SI == approx(value_SI), key
        # the enthalpy is the only solver variable of c2, mass flow and
        # pressure are determined by the presolving
        assert str(setup.c2.h.val0_with_unit.units) == "kilojoule / kilogram"
        assert setup.c2.h.val0_with_unit.m_as("J/kg") == approx(source_state["h"])

        setup.nw.solve("design")
        setup.nw.assert_convergence()
        assert str(setup.c2.p.val0_with_unit.units) == "bar"
        assert setup.c2.p.val0_with_unit.m_as("Pa") == approx(4e5)
        assert str(setup.c2.m.val0_with_unit.units) == "metric_ton / hour"
        assert setup.c2.p.unit == "pascal"
        assert setup.c2.h.unit == "joule / kilogram"


class TestUnitValidation:

    def test_quantity_from_foreign_registry(self, pipe_network_bar_degC):
        """Quantities from any pint registry are accepted: the conversion cache
        must not compare units of different registries"""
        setup: SimpleNamespace = pipe_network_bar_degC
        ureg = UnitRegistry()
        setup.c1.set_attr(
            fluid={"water": 1}, m=1, T=ureg.Quantity(20, "degC"), p=5
        )
        setup.c2.set_attr(p=ureg.Quantity(4, "bar"))
        setup.pipe.set_attr(Q=0)

        setup.nw.solve("design")
        setup.nw.assert_convergence()

        assert setup.c1.T.val_SI == approx(293.15)
        assert setup.c2.p.val_SI == approx(4e5)
        assert setup.pipe.dp.val == approx(1)

    def test_incompatible_units_rejected(self, pipe_network):
        """Units are checked against the quantity of the container when they
        are set, no network is required"""
        setup: SimpleNamespace = pipe_network
        with raises(ValueError, match="not compatible with temperature"):
            setup.c1.set_attr(T=UnitRegistry().Quantity(5, "bar"))
        with raises(ValueError, match="not compatible with pressure"):
            setup.c1.p.set_attr(val=5, unit="degC", is_set=True)
        with raises(
            ValueError, match="not compatible with temperature_difference"
        ):
            setup.c1.set_attr(td_dew=UnitRegistry().Quantity(5, "degC"))
        setup.c1.set_attr(td_dew=UnitRegistry().Quantity(5, "kelvin"))
        assert setup.c1.td_dew.unit == "kelvin"
