import pytest

from tespy.components import Compressor
from tespy.components import Merge
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Splitter
from tespy.connections import Connection
from tespy.networks import Network
from tespy.tools.helpers import TESPyNetworkError


def _stages(reports):
    return [r.stage for r in reports]


def _compressor_network():
    nw = Network(iterinfo=False)
    source, sink = Source("source"), Sink("sink")
    compressor = Compressor("compressor")
    a = Connection(source, "out1", compressor, "in1", label="a")
    b = Connection(compressor, "out1", sink, "in1", label="b")
    nw.add_conns(a, b)
    return nw, compressor, a, b


def test_complete_model_passes_all_stages():
    nw, compressor, a, b = _compressor_network()
    a.set_attr(fluid={"air": 1}, m=1, p=1e5, T=300)
    b.set_attr(p=3e5)
    compressor.set_attr(eta_s=0.8)
    reports = nw._presolve_report("design")
    assert _stages(reports) == [
        "topology", "fluid", "mode", "problem", "starting_values",
        "determination"
    ]
    assert all(r.ok for r in reports)


def test_missing_fluid_is_reported_without_raising():
    nw, compressor, a, b = _compressor_network()
    a.set_attr(m=1, p=1e5, T=300)
    reports = nw._presolve_report("design")
    assert _stages(reports) == ["topology", "fluid"]
    assert reports[0].ok
    fluid = reports[1]
    assert not fluid.ok
    assert set(fluid.errors[0].objects) == {a, b}


def test_stage_collects_all_findings_of_its_kind():
    nw = Network(iterinfo=False)
    merge, splitter = Merge("merge"), Splitter("splitter")
    nw.add_conns(
        Connection(merge, "out1", Sink("sink"), "in1", label="a"),
        Connection(Source("source"), "out1", splitter, "in1", label="b"),
    )
    reports = nw._presolve_report("design")
    assert _stages(reports) == ["topology"]
    assert [f.objects for f in reports[0].errors] == [[merge], [splitter]]


def test_duplicate_ports_are_all_reported():
    nw = Network(iterinfo=False)
    source, target = Source("source"), Sink("target")
    nw.add_conns(
        Connection(source, "out1", Sink("sink1"), "in1", label="a"),
        Connection(source, "out1", Sink("sink2"), "in1", label="b"),
        Connection(Source("source1"), "out1", target, "in1", label="c"),
        Connection(Source("source2"), "out1", target, "in1", label="d"),
    )
    reports = nw._presolve_report("design")
    assert len(reports[0].errors) == 2


def test_underdetermined_model_is_reported_by_the_last_stage():
    nw, compressor, a, b = _compressor_network()
    a.set_attr(fluid={"air": 1}, m=1, p=1e5, T=300)
    b.set_attr(p=3e5)
    reports = nw._presolve_report("design")
    assert reports[-1].stage == "determination"
    assert not reports[-1].ok
    assert all(r.ok for r in reports[:-1])
    assert nw.status == 11


def test_determination_stage_is_skipped_without_check():
    nw, compressor, a, b = _compressor_network()
    a.set_attr(fluid={"air": 1}, m=1, p=1e5, T=300)
    reports = nw._presolve_report("design", check=False)
    assert reports[-1].stage == "starting_values"


def test_presolve_raises_the_first_error_of_a_report():
    nw, compressor, a, b = _compressor_network()
    a.set_attr(m=1, p=1e5, T=300)
    message = nw._presolve_report("design")[-1].errors[0].message
    with pytest.raises(TESPyNetworkError) as error:
        nw.solve("design")
    assert str(error.value) == message


def test_exception_of_a_later_stage_is_kept_with_its_type():
    nw, compressor, a, b = _compressor_network()
    a.set_attr(fluid={"air": 1}, m=1, p=1e5, T=300)
    reports = nw._presolve_report("offdesign")
    assert _stages(reports)[-1] == "mode"
    assert isinstance(reports[-1].errors[0].exception, TESPyNetworkError)
    with pytest.raises(TESPyNetworkError, match="design_path"):
        nw.solve("offdesign")


def test_conflicting_engines_in_one_branch_name_the_fluid():
    from tespy.components import Valve
    from tespy.tools.fluid_properties.wrappers import CoolPropWrapper
    from tespy.tools.fluid_properties.wrappers import FluidPropertyWrapper

    class OtherWrapper(CoolPropWrapper):
        pass

    nw = Network(iterinfo=False)
    valve = Valve("valve")
    a = Connection(Source("source"), "out1", valve, "in1", label="a")
    b = Connection(valve, "out1", Sink("sink"), "in1", label="b")
    nw.add_conns(a, b)
    a.set_attr(fluid={"water": 1}, fluid_engines={"water": CoolPropWrapper})
    b.set_attr(fluid_engines={"water": OtherWrapper})
    assert issubclass(OtherWrapper, FluidPropertyWrapper)
    fluid = nw._presolve_report("design")[1]
    assert not fluid.ok
    assert "water" in fluid.errors[0].message
    assert set(fluid.errors[0].objects) == {a, b}
