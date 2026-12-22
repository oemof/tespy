# -*- coding: utf-8

"""Module for testing the convergence acceptance at jumps of a residual.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_networks/test_residual_jump.py

SPDX-License-Identifier: MIT
"""

from types import SimpleNamespace

from pytest import approx
from pytest import fixture
from pytest import mark

from tespy.components import Sink
from tespy.components import Source
from tespy.connections import Connection
from tespy.networks import Network
from tespy.tools import UserDefinedEquation
from tespy.tools.data_containers import ConnectionParameter
from tespy.tools.helpers import _numeric_deriv

H_JUMP = 2.7e6


def jumping_residual(ude):
    """The two branches have different units, the root is below the jump."""
    h = ude.conns[0].h.val_SI
    if h > H_JUMP:
        return -0.3 - (h - H_JUMP) / 8e4
    return h - H_JUMP + 2.4e4


def kinked_residual(ude):
    """The residual is constant above the kink, the root is at the kink."""
    return min(ude.conns[0].h.val_SI - H_JUMP, 0)


def h_dependents(ude):
    return [ude.conns[0].h]


@fixture
def build_network():
    def _build(func) -> SimpleNamespace:
        nw = Network(iterinfo=False)
        c1 = Connection(Source("source"), "out1", Sink("sink"), "in1", label="c1")
        nw.add_conns(c1)
        c1.set_attr(fluid={"water": 1}, m=1, p=8e5)
        ude = UserDefinedEquation("ude", func, h_dependents, conns=[c1])
        nw.add_ude(ude)
        return SimpleNamespace(nw=nw, c1=c1, ude=ude)

    return _build


@mark.filterwarnings("ignore:A block did not converge:FutureWarning")
class TestResidualJump:

    @mark.parametrize("line_search", ["always", "stagnation", "off"])
    @mark.parametrize("offset", [1e-2, 1, 60, 200])
    def test_state_next_to_jump_is_not_a_solution(
        self, build_network, offset, line_search
    ):
        """The numerical derivative reaches across the jump, the residual
        of -0.3 must not count as converged."""
        setup: SimpleNamespace = build_network(jumping_residual)
        setup.c1.set_attr(h0=H_JUMP + offset)
        setup.nw.solve("design", line_search=line_search)
        assert (
            setup.nw.status == 2
            or setup.c1.h.val_SI == approx(H_JUMP - 2.4e4)
        )

    def test_message_names_the_jumping_equation(self, build_network):
        setup: SimpleNamespace = build_network(jumping_residual)
        setup.c1.set_attr(h0=H_JUMP + 60)
        setup.nw.solve("design", line_search="always")
        assert setup.nw.status == 2
        message = setup.nw.problem.no_progress_message()
        assert "jump" in message
        assert "ude" in message

    def test_kink_at_the_solution_converges(self, build_network):
        setup: SimpleNamespace = build_network(kinked_residual)
        setup.c1.set_attr(h0=H_JUMP - 1e4)
        setup.nw.solve("design")
        setup.nw.assert_convergence()


@mark.parametrize("value", [-7e4, 7e4])
def test_numeric_derivative_step_is_relative_to_the_magnitude(value):
    variable = ConnectionParameter(d=1e-4)
    variable.val_SI = value
    evaluated = []

    def func():
        evaluated.append(variable.val_SI)
        return variable.val_SI ** 2

    assert _numeric_deriv(variable, func) == approx(2 * value)
    assert max(evaluated) - min(evaluated) == approx(2 * 7)
