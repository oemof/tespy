# -*- coding: utf-8

"""Module for testing helpers shared by the turbomachinery tests.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/turbomachinery/helpers.py

SPDX-License-Identifier: MIT
"""

from pytest import approx

from tespy.components.component import ComponentParameter
from tespy.connections import Connection
from tespy.tools.fluid_properties import isentropic
from tespy.tools.global_vars import GRAVITY


def calc_eta_compression(c1: Connection, c2: Connection) -> float:
    h_s: float = isentropic(
        c1.p.val_SI,
        c1.h.val_SI,
        c2.p.val_SI,
        c1.fluid_data,
        c1.mixing_rule
    )
    return (h_s - c1.h.val_SI) / (c2.h.val_SI - c1.h.val_SI)


def calc_eta_expansion(c1: Connection, c2: Connection) -> float:
    h_s: float = isentropic(
        c1.p.val_SI,
        c1.h.val_SI,
        c2.p.val_SI,
        c1.fluid_data,
        c1.mixing_rule
    )
    return  (c2.h.val_SI - c1.h.val_SI) / (h_s - c1.h.val_SI)


def calc_P(c1: Connection, c2: Connection) -> float:
    return c1.m.val_SI * (c2.h.val_SI - c1.h.val_SI)


def calc_pr(c1: Connection, c2: Connection) -> float:
    return c2.p.val_SI / c1.p.val_SI


def calc_dp(c1: Connection, c2: Connection) -> float:
    return c1.p.val_SI - c2.p.val_SI


def calc_eta_pump(c1: Connection, c2: Connection) -> float:
    return c1.v.val_SI / c1.m.val_SI * (c2.p.val_SI - c1.p.val_SI) / (
        c2.h.val_SI - c1.h.val_SI
    )


def calc_head(c1: Connection, c2: Connection) -> float:
    return (c2.p.val_SI - c1.p.val_SI) * c1.v.val_SI / c1.m.val_SI / GRAVITY


def run_round_trip(setup, param, value, conn, attr, unset):
    connection: Connection = getattr(setup, conn)

    connection.set_attr(**{attr: None})
    setup.instance.set_attr(**unset, **{param: value})
    setup.nw.solve("design")
    setup.nw.assert_convergence()
    result = getattr(connection, attr).val

    setup.instance.set_attr(**{param: None})
    connection.set_attr(**{attr: result})
    setup.nw.solve("design")
    setup.nw.assert_convergence()

    assert getattr(setup.instance, param).val == approx(value)


def roundtrip_params(cls):
    parameters = cls("x").get_parameters()
    inherited = cls.__mro__[1]("x").get_parameters()
    return {
        name for name, data in parameters.items()
        if name not in inherited
        and type(data) is ComponentParameter
        and data.num_eq_sets == 1
    }


def assert_round_trip_coverage(cls, cases, exempt=()):
    covered = {param for _, param, *_ in cases}
    missing = sorted(
        name for name in roundtrip_params(cls)
        if name not in covered and name not in exempt
    )
    assert not missing, f"no round-trip test for {cls.__name__}: {missing}"
