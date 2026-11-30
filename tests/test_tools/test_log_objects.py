import logging

import pytest

from tespy.components import Compressor
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Subsystem
from tespy.connections import Connection
from tespy.connections import PowerConnection
from tespy.networks import Network
from tespy.tools.logger import describe_object
from tespy.tools.logger import log_objects


def _records_with_objects(caplog):
    return [r for r in caplog.records if getattr(r, "tespy_objects", None)]


def test_describe_component():
    compressor = Compressor("compressor")
    assert describe_object(compressor) == {
        "kind": "component", "class": "Compressor", "label": "compressor"
    }


def test_describe_connections():
    a, b = Source("a"), Sink("b")
    c = Connection(a, "out1", b, "in1", label="c1")
    assert describe_object(c) == {"kind": "connection", "class": "Connection", "label": "c1"}


def test_describe_power_connection():
    from tespy.components import Motor
    from tespy.components import PowerSource

    grid = PowerSource("grid")
    motor = Motor("motor")
    e = PowerConnection(grid, "power", motor, "power_in", label="e1")
    assert describe_object(e) == {"kind": "connection", "class": "PowerConnection", "label": "e1"}


def test_describe_subsystem_and_network():
    class Empty(Subsystem):
        def create_network(self):
            pass

    assert describe_object(Empty("sub")) == {"kind": "subsystem", "class": "Empty", "label": "sub"}
    assert describe_object(Network()) == {"kind": "network", "class": "Network", "label": None}


def test_describe_user_defined_equation():
    from tespy.tools.helpers import UserDefinedEquation

    ude = UserDefinedEquation(
        "my equation", func=lambda ude: 0, dependents=lambda ude: [], conns=[]
    )
    assert describe_object(ude) == {
        "kind": "user_defined_equation", "class": "UserDefinedEquation",
        "label": "my equation"
    }


def test_describe_other_objects_does_not_raise():
    """A log call must never fail because of the objects it names."""
    class Other:
        label = "other"

    assert describe_object(Other()) == {"kind": "other", "class": "Other", "label": "other"}
    assert describe_object("text") == {"kind": "other", "class": "str", "label": None}


def test_log_objects_is_the_extra_of_a_log_call():
    compressor = Compressor("compressor")
    assert log_objects(compressor) == {"tespy_objects": [describe_object(compressor)]}
    assert log_objects() == {"tespy_objects": []}


def test_record_of_a_component_warning_names_the_component(caplog):
    nw = Network(iterinfo=False)
    source, sink = Source("source"), Sink("sink")
    compressor = Compressor("compressor")
    a = Connection(source, "out1", compressor, "in1", label="a")
    b = Connection(compressor, "out1", sink, "in1", label="b")
    nw.add_conns(a, b)
    a.set_attr(fluid={"air": 1}, m=1, p=1e5, T=300)
    b.set_attr(p=3e5)
    # an efficiency above 1 is a violated limit, which is logged after the solve
    compressor.set_attr(P=1e3)
    with caplog.at_level(logging.WARNING, logger="TESPyLogger"):
        nw.solve("design")
    named = _records_with_objects(caplog)
    assert any(
        r.tespy_objects == [describe_object(compressor)] and "eta_s" in r.getMessage()
        for r in named
    )


def test_record_of_a_connection_error_names_the_connection(caplog):
    source, sink = Source("source"), Sink("sink")
    c = Connection(source, "out1", sink, "in1", label="c")
    with caplog.at_level(logging.ERROR, logger="TESPyLogger"), pytest.raises(KeyError):
        c.set_attr(nonexistent=1)
    named = _records_with_objects(caplog)
    assert named and named[-1].tespy_objects == [describe_object(c)]


def test_record_of_a_topology_error_names_the_component(caplog):
    from tespy.tools.helpers import TESPyNetworkError

    nw = Network(iterinfo=False)
    source, sink = Source("source"), Sink("sink")
    compressor = Compressor("compressor")
    nw.add_conns(Connection(source, "out1", compressor, "in1", label="a"))
    nw.add_conns(Connection(Source("other"), "out1", sink, "in1", label="b"))
    with caplog.at_level(logging.ERROR, logger="TESPyLogger"), pytest.raises(TESPyNetworkError):
        nw.solve("design")
    named = _records_with_objects(caplog)
    assert any(describe_object(compressor) in r.tespy_objects for r in named)
