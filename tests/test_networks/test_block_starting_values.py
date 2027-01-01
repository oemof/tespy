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

from tespy.components import Absorber
from tespy.components import Compressor
from tespy.components import Condenser
from tespy.components import CycleCloser
from tespy.components import HeatExchanger
from tespy.components import Merge
from tespy.components import SimpleHeatExchanger
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Splitter
from tespy.components import Valve
from tespy.connections import Connection
from tespy.connections import Ref
from tespy.connections import SolutionConnection
from tespy.networks import Network
from tespy.solver.problem import Problem
from tespy.solver.strategies import BlockDriver
from tespy.solver.strategies import NewtonStrategy
from tespy.tools.helpers import get_variable_value
from tespy.tools.helpers import set_variable_value


def _economizer_heat_pump(preheated: bool = False) -> SimpleNamespace:
    """Two stage heat pump with internal heat exchanger and closed
    economizer. The condenser is solved in the first blocks, the remaining
    refrigerant cycle is a single block.

    With :code:`preheated` the water passes a preheater first, and the
    water temperature at the condenser inlet refers to the refrigerant
    temperature at the economizer inlet instead of the specified
    intermediate pressure. The water inlet of the condenser is then solved
    in a block of its own, but its temperature specification refers to a
    connection of the refrigerant block."""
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
        "c2": Connection(cd, "out2", Sink("water out"), "in1", label="c2"),
    }
    if preheated:
        ph = SimpleHeatExchanger("preheater")
        c["c0"] = Connection(Source("water in"), "out1", ph, "in1", label="c0")
        c["c1"] = Connection(ph, "out1", cd, "in2", label="c1")
    else:
        c["c1"] = Connection(Source("water in"), "out1", cd, "in2", label="c1")
    nw.add_conns(*c.values())

    c["a0"].set_attr(fluid={"R1234yf": 1})
    c["a6"].set_attr(x=1)
    c["a7"].set_attr(td_dew=5)
    c["a11"].set_attr(x=1)
    c["b1"].set_attr(fluid={"water": 1}, p=1.013, T=10)
    c["b2"].set_attr(T=5)
    c["c2"].set_attr(T=67)
    if preheated:
        c["c0"].set_attr(fluid={"water": 1}, p=10, T=30, m=88.5)
        ph.set_attr(pr=1, Q=3.7e6)
        c["c1"].set_attr(T=Ref(c["a13"], 1, 6.8))
    else:
        c["a11"].set_attr(p=8.36)
        c["c1"].set_attr(fluid={"water": 1}, p=10, T=40, m=88.5)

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


def _absorber() -> SimpleNamespace:
    """Absorber with a variable composition of the rich solution, which is
    solved in the first of two blocks."""
    nw: Network = Network(iterinfo=False)
    absorber = Absorber("absorber")
    c = {
        "poor": SolutionConnection(
            Source("poor solution"), "out1", absorber, "in1", label="poor"
        ),
        "vapor": Connection(
            Source("vapor"), "out1", absorber, "in2", label="vapor"
        ),
        "rich": SolutionConnection(
            absorber, "out1", Sink("rich solution"), "in1", label="rich"
        ),
    }
    nw.add_conns(*c.values())
    c["poor"].set_attr(xi=0.62, T=320)
    c["vapor"].set_attr(fluid={"H2O": 1}, p=1e3, m=1, x=1)
    c["rich"].set_attr(T=306.15)
    return SimpleNamespace(nw=nw, **c)


@fixture
def economizer_heat_pump() -> SimpleNamespace:
    return _economizer_heat_pump()


@fixture
def preheated_heat_pump() -> SimpleNamespace:
    return _economizer_heat_pump(preheated=True)


@fixture
def absorber() -> SimpleNamespace:
    return _absorber()


@fixture
def regenerations(monkeypatch) -> list:
    """Record the values of the solved variables before and after every
    regeneration of the starting values."""
    calls = []
    regenerate: Callable = Problem.regenerate_starting_values

    def recording(problem: Problem):
        solved = [
            data for col, data in problem.variables_dict.items()
            if col in problem._frozen_columns or (
                data["variable"] != "fluid" and not data["obj"].is_var
            )
        ]
        before = [get_variable_value(data) for data in solved]
        regenerate(problem)
        after = [get_variable_value(data) for data in solved]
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

    @mark.parametrize("preheated", [False, True], ids=["plain", "preheated"])
    def test_solved_values_stay(self, regenerations, preheated):
        setup: SimpleNamespace = _economizer_heat_pump(preheated)
        setup.nw.solve("design", skip_fallbacks=True)

        assert len(regenerations) == 1
        assert len(regenerations[0].before) > 0
        assert regenerations[0].after == regenerations[0].before

    def test_solved_reference_temperature_stays(self, preheated_heat_pump):
        setup: SimpleNamespace = preheated_heat_pump
        setup.nw.solve("design", skip_fallbacks=True)

        assert setup.nw.status == 0
        _assert_physical(setup)
        assert setup.c1.T.val_SI - setup.a13.T.val_SI == approx(6.8)

    def test_solved_composition_stays(
        self, absorber, regenerations, monkeypatch
    ):
        setup: SimpleNamespace = absorber
        attempt: Callable = BlockDriver._attempt

        def regenerating(driver, block, *args):
            problem: Problem = driver.problem
            if problem._frozen_columns:
                # the solved composition is the equilibrium composition the
                # starting values guess as well: move it away from there
                solved = problem._variable_values()
                for col in problem._frozen_columns:
                    set_variable_value(problem.variables_dict[col], 0.5)
                problem.regenerate_starting_values()
                problem._restore_variables(solved)
            attempt(driver, block, *args)

        monkeypatch.setattr(BlockDriver, "_attempt", regenerating)
        setup.nw.solve("design", skip_fallbacks=True)

        assert setup.nw.status == 0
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

    @mark.parametrize("regenerated_first", [True, False])
    def test_failed_block_reports_the_attempt_from_its_starting_values(
        self, economizer_heat_pump, attempts, failing_block, monkeypatch,
        regenerated_first
    ):
        setup: SimpleNamespace = economizer_heat_pump
        monkeypatch.setattr(
            Problem, "starting_values_inconsistent",
            lambda *args: regenerated_first
        )
        setup.nw.solve("design", skip_fallbacks=True)

        assert attempts == [2, 2]
        problem = setup.nw.problem
        block = next(
            block for block in problem.decompose().blocks if block.status == 2
        )
        assert block.variable_values == [
            get_variable_value(problem.variables_dict[col])
            for col in block.variables
        ]

    def test_only_solved_values_contradict(
        self, economizer_heat_pump, monkeypatch
    ):
        setup: SimpleNamespace = economizer_heat_pump
        checks = []
        check: Callable = Problem.starting_values_inconsistent

        def recording(problem, block, solved):
            checks.append(
                (check(problem, block, solved), check(problem, block, set()))
            )
            return checks[-1][0]

        monkeypatch.setattr(Problem, "starting_values_inconsistent", recording)
        setup.nw.solve("design", skip_fallbacks=True)

        assert (True, False) in checks
        assert all(not unsolved for _, unsolved in checks)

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
