# -*- coding: utf-8

"""Module for testing the starting values of blocks in the block-wise solution.

The starting values are generated once for the complete network. The blocks
solved first move their part of the network to its solution, which can make
the generated starting values of a following block inconsistent with its
solved neighbors. The block is then started from starting values generated
on the solved values, and a failed block is retried with the respective
other set of starting values.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_networks/test_block_starting_values.py

SPDX-License-Identifier: MIT
"""
from types import SimpleNamespace
from typing import Callable

from pytest import approx
from pytest import fixture
from pytest import mark

from tespy.components import Compressor
from tespy.components import Condenser
from tespy.components import CycleCloser
from tespy.components import HeatExchanger
from tespy.components import Merge
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Splitter
from tespy.components import Valve
from tespy.connections import Connection
from tespy.networks import Network
from tespy.solver.problem import Problem
from tespy.solver.strategies import BlockDriver
from tespy.solver.strategies import NewtonStrategy


def _economizer_heat_pump() -> SimpleNamespace:
    """Two stage heat pump with internal heat exchanger and closed
    economizer. The condenser is solved in the first blocks, the remaining
    refrigerant cycle is a single block."""
    nw: Network = Network(iterinfo=False)
    nw.units.set_defaults(temperature="degC", pressure="bar")

    cc = CycleCloser("cycle closer")
    cd = Condenser("condenser")
    ihx = HeatExchanger("internal heat exchanger")
    sp = Splitter("condensate splitter")
    eco = HeatExchanger("economizer")
    va1 = Valve("intermediate valve")
    va2 = Valve("evaporation valve")
    ev = HeatExchanger("evaporator")
    cp1 = Compressor("compressor 1")
    me = Merge("economizer injection")
    cp2 = Compressor("compressor 2")

    c = {
        "a0": Connection(cd, "out1", cc, "in1", label="a0"),
        "a1": Connection(cc, "out1", ihx, "in1", label="a1"),
        "a2": Connection(ihx, "out1", sp, "in1", label="a2"),
        "a3": Connection(sp, "out1", eco, "in1", label="a3"),
        "a4": Connection(eco, "out1", va2, "in1", label="a4"),
        "a5": Connection(va2, "out1", ev, "in2", label="a5"),
        "a6": Connection(ev, "out2", ihx, "in2", label="a6"),
        "a7": Connection(ihx, "out2", cp1, "in1", label="a7"),
        "a8": Connection(cp1, "out1", me, "in1", label="a8"),
        "a9": Connection(me, "out1", cp2, "in1", label="a9"),
        "a10": Connection(cp2, "out1", cd, "in1", label="a10"),
        "a11": Connection(eco, "out2", me, "in2", label="a11"),
        "a12": Connection(sp, "out2", va1, "in1", label="a12"),
        "a13": Connection(va1, "out1", eco, "in2", label="a13"),
        "b1": Connection(Source("source in"), "out1", ev, "in1", label="b1"),
        "b2": Connection(ev, "out1", Sink("source out"), "in1", label="b2"),
        "c1": Connection(Source("water in"), "out1", cd, "in2", label="c1"),
        "c2": Connection(cd, "out2", Sink("water out"), "in1", label="c2"),
    }
    nw.add_conns(*c.values())

    c["a0"].set_attr(fluid={"R1234yf": 1})
    c["a6"].set_attr(x=1)
    c["a7"].set_attr(td_dew=5)
    c["a11"].set_attr(p=8.36, x=1)
    c["b1"].set_attr(fluid={"water": 1}, p=1.013, T=10)
    c["b2"].set_attr(T=5)
    c["c1"].set_attr(fluid={"water": 1}, p=10, T=40, m=88.5)
    c["c2"].set_attr(T=67)

    cd.set_attr(pr1=0.98, pr2=0.98, ttd_u=2)
    ihx.set_attr(pr1=0.98, pr2=0.98)
    eco.set_attr(pr1=0.98, pr2=0.98, ttd_l=2)
    ev.set_attr(pr1=0.98, pr2=0.98, ttd_l=2)
    cp1.set_attr(eta_s=0.75)
    cp2.set_attr(eta_s=0.75)
    return SimpleNamespace(nw=nw, **c)


REFRIGERANT = [f"a{i}" for i in range(14)]

# values of the variables of the refrigerant block as starting values
USER_STARTING_VALUES = [
    ("a4", "h", 250e3),
    ("a2", "h", 290e3),
]


@fixture
def economizer_heat_pump() -> SimpleNamespace:
    return _economizer_heat_pump()


@fixture
def regenerations(monkeypatch) -> list:
    """Record the values of the solved variables before and after every
    regeneration of the starting values."""
    calls = []
    regenerate: Callable = Problem.regenerate_starting_values

    def recording(problem: Problem):
        solved = [
            data["obj"] for data in problem.variables_dict.values()
            if data["variable"] != "fluid" and not data["obj"].is_var
        ]
        before = [container._val_SI for container in solved]
        regenerate(problem)
        after = [container._val_SI for container in solved]
        calls.append(SimpleNamespace(before=before, after=after))

    monkeypatch.setattr(Problem, "regenerate_starting_values", recording)
    return calls


@fixture
def attempts(monkeypatch) -> list:
    """Record the status of every solution attempt of a block of several
    equations."""
    statuses = []
    solve: Callable = NewtonStrategy.solve

    def recording(strategy, problem, block, *args, **kwargs):
        status = solve(strategy, problem, block, *args, **kwargs)
        if block.kind == "square":
            statuses.append(status)
        return status

    monkeypatch.setattr(NewtonStrategy, "solve", recording)
    return statuses


@fixture
def failing_block(monkeypatch):
    """No block of several equations converges."""
    iterate: Callable = NewtonStrategy._iterate

    def failing(strategy, problem, block, *args, **kwargs):
        if block.kind == "square":
            return 2
        return iterate(strategy, problem, block, *args, **kwargs)

    monkeypatch.setattr(NewtonStrategy, "_iterate", failing)


def _assert_physical(setup: SimpleNamespace):
    for label in REFRIGERANT:
        assert getattr(setup, label).m.val_SI > 0
    # the liquid cools in the internal heat exchanger and in the economizer
    assert setup.a2.h.val_SI < setup.a1.h.val_SI
    assert setup.a4.h.val_SI < setup.a3.h.val_SI


class TestBlockStartingValues:

    def test_contradicting_starting_values_are_regenerated(
        self, economizer_heat_pump, regenerations, attempts
    ):
        setup: SimpleNamespace = economizer_heat_pump
        setup.nw.solve("design", skip_fallbacks=True)

        assert setup.nw.status == 0
        assert not setup.nw.problem.fallback_used
        _assert_physical(setup)
        # the block starts from the regenerated values right away
        assert len(regenerations) == 1
        assert attempts == [0]

    def test_failed_block_is_solved_again(
        self, economizer_heat_pump, regenerations, attempts, monkeypatch
    ):
        # without the check of the starting values the block starts from
        # the values generated before the solution process and fails
        monkeypatch.setattr(
            Problem, "starting_values_inconsistent", lambda *args: False
        )
        setup: SimpleNamespace = economizer_heat_pump
        setup.nw.solve("design", skip_fallbacks=True)

        assert setup.nw.status == 0
        assert not setup.nw.problem.fallback_used
        _assert_physical(setup)
        assert len(regenerations) == 1
        assert attempts == [2, 0]

    def test_solved_values_stay(self, economizer_heat_pump, regenerations):
        setup: SimpleNamespace = economizer_heat_pump
        setup.nw.solve("design", skip_fallbacks=True)

        assert len(regenerations) == 1
        assert len(regenerations[0].before) > 0
        assert regenerations[0].after == regenerations[0].before

    @mark.parametrize(
        "label, prop, value", USER_STARTING_VALUES,
        ids=[f"{label}.{prop}" for label, prop, _ in USER_STARTING_VALUES]
    )
    def test_user_starting_values_stay(
        self, economizer_heat_pump, monkeypatch, label, prop, value
    ):
        setup: SimpleNamespace = economizer_heat_pump
        c: Connection = getattr(setup, label)
        c.set_attr(**{f"{prop}0": value})
        values = []
        regenerate: Callable = Problem.regenerate_starting_values

        def recording(problem: Problem):
            regenerate(problem)
            values.append(c.get_attr(prop).val_SI)

        monkeypatch.setattr(Problem, "regenerate_starting_values", recording)
        monkeypatch.setattr(
            Problem, "starting_values_inconsistent", lambda *args: True
        )
        setup.nw.solve("design", skip_fallbacks=True)

        assert values == [approx(value)]

    def test_previous_solution_is_not_regenerated(
        self, economizer_heat_pump, regenerations
    ):
        setup: SimpleNamespace = economizer_heat_pump
        setup.nw.solve("design", skip_fallbacks=True)
        setup.nw.assert_convergence()
        regenerations.clear()

        setup.c2.set_attr(T=66)
        setup.nw.solve("design", skip_fallbacks=True)

        setup.nw.assert_convergence()
        assert regenerations == []

    def test_failed_block_keeps_its_starting_values(
        self, economizer_heat_pump, attempts, failing_block
    ):
        setup: SimpleNamespace = economizer_heat_pump
        reference: SimpleNamespace = _economizer_heat_pump()
        reference.nw.solve("design", init_only=True)
        setup.nw.solve("design", skip_fallbacks=True)

        assert setup.nw.status == 2
        assert attempts == [2, 2]
        for label in ("a2", "a4", "a7", "a10"):
            assert getattr(setup, label).h.val_SI == approx(
                getattr(reference, label).h.val_SI
            )

    def test_resumed_block_starts_from_the_values_of_the_user(
        self, economizer_heat_pump, regenerations, failing_block, monkeypatch
    ):
        setup: SimpleNamespace = economizer_heat_pump
        setup.nw.solve("design", pause_on_block_failure=True)
        assert setup.nw.problem.paused
        regenerations.clear()

        values = []
        attempt: Callable = BlockDriver._attempt

        def recording(driver, block, *args):
            values.append(setup.a4.h.val_SI)
            attempt(driver, block, *args)

        setup.nw.set_variable_value("a4", "h", 250e3)
        monkeypatch.setattr(BlockDriver, "_attempt", recording)
        setup.nw.solve_continue(pause_on_block_failure=True)

        assert values == [250e3]
        assert regenerations == []
