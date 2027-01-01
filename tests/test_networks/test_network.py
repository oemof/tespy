# -*- coding: utf-8

"""Module for testing Network class.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_networks/test_network.py

SPDX-License-Identifier: MIT
"""
import json
import os
import warnings
from copy import deepcopy

import numpy as np
import pytest
from pytest import approx
from pytest import mark
from pytest import raises
from pytest import warns

from tespy import __version__
from tespy.components import Compressor
from tespy.components import Merge
from tespy.components import Motor
from tespy.components import MovingBoundaryHeatExchanger
from tespy.components import Pipe
from tespy.components import PowerSource
from tespy.components import Pump
from tespy.components import SimpleHeatExchanger
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Splitter
from tespy.components import Subsystem
from tespy.components import SubsystemInterface
from tespy.components import Turbine
from tespy.components import Valve
from tespy.components import WaterElectrolyzer
from tespy.connections import Connection
from tespy.connections import PowerConnection
from tespy.connections import Ref
from tespy.networks import Network
from tespy.networks.network import FORMAT_VERSION
from tespy.tools.characteristics import CharLine
from tespy.tools.data_containers import MandatoryConstraint
from tespy.tools.fluid_properties import conductivity_mix_ph
from tespy.tools.fluid_properties.wrappers import IncompressibleFluidWrapper
from tespy.tools.helpers import TESPyNetworkError
from tespy.tools.helpers import UserDefinedEquation
from tespy.tools.helpers import UserDefinedVariable
from tespy.tools.helpers import _numeric_deriv


class TestNetworks:
    def setup_method(self):
        self.nw = Network()
        self.nw.units.set_defaults(**{
            "pressure": "bar", "pressure_difference": "bar",
            "temperature": "degC"
        })
        self.source = Source('source')
        self.sink = Sink('sink')

    def offdesign_TESPyNetworkError(self, **kwargs):
        with raises(TESPyNetworkError):
            self.nw.solve('offdesign', **kwargs)

    def test_Network_overdetermined_fluid_state(self):
        """Test network linear dependency."""
        a = Connection(
            self.source, 'out1', self.sink, 'in1', p=5, x=1, T=7, fluid={"H2": 1}
        )
        self.nw.add_conns(a)
        with raises(TESPyNetworkError):
            self.nw.solve('design')

    def test_Network_linear_dependency(self):
        pump = Pump("pump")
        a = Connection(self.source, "out1", pump, "in1")
        b = Connection(pump, "out1", self.sink, "in1")
        self.nw.add_conns(a, b)
        a.set_attr(fluid={"water": 1}, p=1, T=25)
        b.set_attr(p=2, T=27)
        pump.set_attr(eta_s=0.9)

        self.nw.solve("design")
        assert self.nw.status == 3

    def test_Network_linear_dependency_without_linalg_error(self, monkeypatch):
        # some platforms (e.g. WebAssembly) return a non-finite solution
        # for a singular matrix instead of raising a LinAlgError
        linalg_solve = np.linalg.solve

        def solve_without_error(a, b):
            try:
                return linalg_solve(a, b)
            except np.linalg.LinAlgError:
                return np.full(np.shape(b), np.nan)

        monkeypatch.setattr(np.linalg, "solve", solve_without_error)

        pump = Pump("pump")
        a = Connection(self.source, "out1", pump, "in1")
        b = Connection(pump, "out1", self.sink, "in1")
        self.nw.add_conns(a, b)
        a.set_attr(fluid={"water": 1}, p=1, T=25)
        b.set_attr(p=2, T=27)
        pump.set_attr(eta_s=0.9)

        # the block-wise solution reports the structural defect before any
        # matrix is inverted
        self.nw.solve("design", block_solve=False)
        assert self.nw.status == 3

    def test_Network_numerically_singular_jacobian(self):
        # a jacobian that is singular up to round-off does not necessarily
        # produce an exact zero pivot, the solution is then meaningless
        splitter = Splitter("splitter")
        heater1 = SimpleHeatExchanger("heater 1")
        heater2 = SimpleHeatExchanger("heater 2")
        merge = Merge("merge")
        c1 = Connection(self.source, "out1", splitter, "in1")
        c2 = Connection(splitter, "out1", heater1, "in1")
        c3 = Connection(heater1, "out1", merge, "in1")
        c4 = Connection(splitter, "out2", heater2, "in1")
        c5 = Connection(heater2, "out1", merge, "in2")
        c6 = Connection(merge, "out1", self.sink, "in1")
        self.nw.add_conns(c1, c2, c3, c4, c5, c6)
        c1.set_attr(fluid={"air": 1}, m=1, p=1, T=20)
        c2.set_attr(m=0.4)
        heater1.set_attr(pr=0.98, Q=1e4)
        heater2.set_attr(Q=2e4)
        self.nw.solve("design", block_solve=False)
        self.nw.assert_convergence()

        problem = self.nw.problem
        num_vars = problem.variable_counter
        assert num_vars >= 3
        jacobian = np.random.default_rng(0).uniform(1, 2, (num_vars, num_vars))
        jacobian[-1] = 0.3 * jacobian[0] + 0.7 * jacobian[1]
        problem.jacobian = jacobian
        problem.residual = np.ones(num_vars)
        problem._invert_jacobian()
        assert problem.lin_dep

        jacobian[-1, -1] += 1
        problem._invert_jacobian()
        assert not problem.lin_dep

    @pytest.mark.filterwarnings("ignore:A block did not converge:FutureWarning")
    def test_Network_no_progress(self):
        """Test no convergence progress."""
        pi = Pipe('pipe', pr=1, Q=-100e3)
        a = Connection(
            self.source, 'out1', pi, 'in1', m=1, p=1, T=7, fluid={'water': 1}
        )
        b = Connection(pi, 'out1', self.sink, 'in1')
        self.nw.add_conns(a, b)
        self.nw.solve('design')
        msg = (
            'Test must result in a calculation making no progress, as the '
            'pipe\'s outlet enthalpy is below fluid property range.'
        )
        assert self.nw.status == 2, msg

    def test_Network_max_iter(self):
        """Test reaching maximum iteration count."""
        pi = Pipe('pipe', pr=1, Q=100e3)
        a = Connection(
            self.source, 'out1', pi, 'in1', m=1, p=1, T=7, fluid={'water': 1}
        )
        b = Connection(pi, 'out1', self.sink, 'in1')
        self.nw.add_conns(a, b)
        # the block solver converges this problem within two iterations, the
        # maximum iteration stop is a mechanism of the simultaneous solution.
        # The line search fallback would continue on a fresh budget
        self.nw.solve('design', max_iter=2, block_solve=False, line_search="off")
        assert self.nw.status == 2
        msg = 'Test must result in the itercount being equal to max_iter.'
        assert self.nw.problem.max_iter == self.nw.problem.iter + 1, msg

    def test_Network_delete_conns(self):
        """Test deleting a network's connection."""
        a = Connection(self.source, 'out1', self.sink, 'in1')
        self.nw.add_conns(a)
        self.nw.check_topology()
        msg = ('After the network check, the .checked-property must be True.')
        assert self.nw.checked, msg

        self.nw.del_conns(a)
        msg = (
            'A connection has been deleted, the network consistency check '
            'must be repeated (.checked-property must be False).'
        )
        assert not self.nw.checked, msg

    def test_Network_delete_comps(self):
        """Test deleting components by deleting connections."""
        p = Pipe("Dummy")
        a = Connection(self.source, 'out1', self.sink, 'in1')
        self.nw.add_conns(a)
        a.set_attr(fluid={"water": 1}, m=1, p=1, T=25)
        self.nw.solve("design")
        msg = ('After the network check, the .checked-property must be True.')
        assert self.nw.checked, msg

        # if a connection is deleted, the respective components must be deleted
        # as well, if there is no other connection in the system containing
        # the respective component
        self.nw.del_conns(a)
        new_sink = Sink("A different sink")
        a = Connection(self.source, 'out1', p, 'in1')
        b = Connection(p, 'out1', new_sink, 'in1')
        self.nw.add_conns(a, b)
        a.set_attr(fluid={"water": 1}, m=1, p=1, T=25)
        b.set_attr(p=1, T=25)
        self.nw.solve("design")
        self.nw.assert_convergence()

    def test_Network_missing_connection_in_init_path(self):
        """Test debug message for missing connection in init_path."""
        IF = SubsystemInterface('IF')
        a = Connection(self.source, 'out1', self.sink, 'in1')
        a.set_attr(fluid={"Air": 1})
        self.nw.add_conns(a)
        self.nw.solve('design', init_only=True)
        design_state = self.nw.save()
        msg = ('After the network check, the .checked-property must be True.')
        assert self.nw.checked, msg

        self.nw.del_conns(a)
        a = Connection(self.source, 'out1', IF, 'in1')
        b = Connection(IF, 'out1', self.sink, 'in1')
        a.set_attr(fluid={"Air": 1})
        self.nw.add_conns(a, b)
        self.nw.solve('design', init_path=design_state, init_only=True)
        msg = ('After the network check, the .checked-property must be True.')
        assert self.nw.checked, msg

    def test_Network_from_json_checked(self, tmp_path):
        """Test state of network if loaded successfully from export."""
        tmp_path = f"{tmp_path}.json"
        a = Connection(self.source, 'out1', self.sink, 'in1')
        self.nw.add_conns(a)
        a.set_attr(fluid={"H2O": 1})
        self.nw.solve('design', init_only=True)
        self.nw.export(tmp_path)
        imported_nwk = Network.from_json(tmp_path)
        imported_nwk.solve('design', init_only=True)
        msg = (
            'If the network import was successful the network check '
            'should have been successful, too, but it is not.'
        )
        assert imported_nwk.checked, msg

    def test_Network_from_dict(self):
        """Test state of network if loaded successfully from export."""
        a = Connection(self.source, 'out1', self.sink, 'in1')
        self.nw.add_conns(a)
        a.set_attr(fluid={"H2O": 1})
        self.nw.solve('design', init_only=True)
        serialization = self.nw.export()
        imported_nwk = Network.from_dict(serialization)
        imported_nwk.solve('design', init_only=True)
        msg = (
            "If the network import was successful the network check should "
            "have been successful, too, but it is not."
        )
        assert imported_nwk.checked, msg

    def test_Network_from_dict_twice(self):
        """Test if the same data can be loaded more than once."""
        pump = Pump("pump")
        c1 = Connection(self.source, 'out1', pump, 'in1', label="c1")
        c2 = Connection(pump, 'out1', self.sink, 'in1', label="c2")
        self.nw.add_conns(c1, c2)
        c1.set_attr(fluid={"H2O": 1}, m=1, T=25, p=2)
        c2.set_attr(p=3)
        pump.set_attr(eta_s=0.7)
        self.nw.solve("design")
        self.nw.assert_convergence()
        serialization = self.nw.export()
        original = deepcopy(serialization)
        Network.from_dict(serialization)
        assert serialization == original
        imported_nwk = Network.from_dict(serialization)
        imported_nwk.solve("design")
        imported_nwk.assert_convergence()
        assert approx(pump.P.val) == imported_nwk.get_comp("pump").P.val

    def test_Network_variable_port_count_modified_later(self):
        """Port counts must be correctly (de)serialization."""
        splitter = Splitter("splitter")
        splitter.set_attr(num_out=3)
        c1 = Connection(self.source, "out1", splitter, "in1", label="c1")
        self.nw.add_conns(c1)
        for i in range(3):
            s = Sink(f"sink {i}")
            c = Connection(
                splitter, f"out{i + 1}", s, "in1", label=f"c{i + 2}"
            )
            self.nw.add_conns(c)

        self.nw.check_topology()
        assert self.nw.checked

    def test_Network_from_dict_with_variable_port_count(self):
        """Port counts must be correctly (de)serialization."""
        splitter = Splitter("splitter", num_out=3)
        c1 = Connection(self.source, "out1", splitter, "in1", label="c1")
        self.nw.add_conns(c1)
        for i in range(3):
            s = Sink(f"sink {i}")
            c = Connection(
                splitter, f"out{i + 1}", s, "in1", label=f"c{i + 2}"
            )
            self.nw.add_conns(c)

        imported_nwk = Network.from_dict(self.nw.export())
        imported_nwk.check_topology()
        assert imported_nwk.checked

    def test_Network_import_with_component_parameter_as_variable(self):
        """Test if component variables are retained after import."""
        pipe = Pipe("pipe")
        c1 = Connection(self.source, 'out1', pipe, 'in1', label="c1")
        c2 = Connection(pipe, 'out1', self.sink, 'in1', label="c2")
        self.nw.add_conns(c1, c2)
        c1.set_attr(fluid={"H2O": 1}, m=1, T=25, p=2)
        c2.set_attr(p=1.9)
        pipe.set_attr(Q=0, D="var", ks=0.00005, L=100)
        self.nw.solve("design")
        self.nw.assert_convergence()
        serialization = self.nw.export()
        imported_nwk = Network.from_dict(serialization)
        imported_nwk.solve("design")
        imported_nwk.assert_convergence()
        assert approx(pipe.D.val) == imported_nwk.get_comp("pipe").D.val

    def test_Network_import_with_active_reference(self):
        """Test if an active Ref specification is retained after import."""
        valve = Valve("valve")
        c1 = Connection(self.source, 'out1', valve, 'in1', label="c1")
        c2 = Connection(valve, 'out1', self.sink, 'in1', label="c2")
        self.nw.add_conns(c1, c2)
        c1.set_attr(fluid={"H2O": 1}, m=1, T=25, p=10)
        c2.set_attr(p=Ref(c1, 0.5, 0))
        self.nw.solve("design")
        self.nw.assert_convergence()
        serialization = self.nw.export()
        imported_nwk = Network.from_dict(serialization)
        imported_c2 = imported_nwk.get_conn("c2")
        assert imported_c2.p.reference.is_set
        assert not imported_c2.p.is_set
        imported_nwk.solve("design")
        imported_nwk.assert_convergence()
        assert approx(c2.p.val_SI) == imported_c2.p.val_SI

    def test_Network_import_with_inactive_reference(self):
        """Test if an unset but serialized Ref stays unset after import."""
        valve = Valve("valve")
        c1 = Connection(self.source, 'out1', valve, 'in1', label="c1")
        c2 = Connection(valve, 'out1', self.sink, 'in1', label="c2")
        self.nw.add_conns(c1, c2)
        c1.set_attr(fluid={"H2O": 1}, m=1, T=25, p=10)
        c2.set_attr(p=Ref(c1, 0.5, 0))
        # overwriting with a plain value deactivates the reference but keeps
        # it in serialized form
        c2.set_attr(p=6)
        self.nw.solve("design")
        self.nw.assert_convergence()
        serialization = self.nw.export()
        assert not serialization["Connection"]["Connection"]["c2"]["p_ref"]["is_set"]
        imported_nwk = Network.from_dict(serialization)
        imported_c2 = imported_nwk.get_conn("c2")
        assert not imported_c2.p.reference.is_set
        assert imported_c2.p.is_set
        imported_nwk.solve("design")
        imported_nwk.assert_convergence()
        assert approx(c2.p.val_SI) == imported_c2.p.val_SI

    def test_Network_deserialze_component_with_default_charmap(self):
        """Test if component variables are retained after import."""
        pump = Pump("pump")
        c1 = Connection(self.source, 'out1', pump, 'in1', label="c1")
        c2 = Connection(pump, 'out1', self.sink, 'in1', label="c2")
        self.nw.add_conns(c1, c2)
        c1.set_attr(fluid={"H2O": 1}, m=1, T=25, p=2)
        c2.set_attr(p=3)
        pump.set_attr(eta=0.7)
        self.nw.solve("design")
        self.nw.assert_convergence()
        serialization = self.nw.export()
        # this deserialization fails if the CharMap is not correctly loaded
        imported_nwk = Network.from_dict(serialization)
        len(imported_nwk.get_comp("pump").head_flow_map.char_func.x.flatten()) == 2
        len(imported_nwk.get_comp("pump").head_flow_map.char_func.y.flatten()) == 4
        len(imported_nwk.get_comp("pump").head_flow_map.char_func.z.flatten()) == 4


    def test_Network_reader_unknown_component_class(self, tmp_path):
        """Test notsupported component."""
        tmp_path = f"{tmp_path}.json"
        a = Connection(self.source, 'out1', self.sink, 'in1')
        self.nw.add_conns(a)
        a.set_attr(fluid={"H2O": 1})
        self.nw.solve('design', init_only=True)
        self.nw.export(tmp_path)

        with open(tmp_path, "r") as f:
            data = json.load(f)

        data["Component"]["TestComponent"] = {}

        with open(tmp_path, "w") as f:
            json.dump(data, f)

        with raises(TESPyNetworkError):
            Network.from_json(tmp_path)


    def test_Network_missing_data_in_individual_design_case_file(self):
        """Test for missing data in individual design case files."""
        pi = Pipe('pipe', Q=0, pr=0.95, design=['pr'], offdesign=['zeta_d4'])
        a = Connection(self.source, 'out1', pi, 'in1')
        a.set_attr(m=1, p=1, T=293.15, fluid={'water': 1})
        b = Connection(pi, 'out1', self.sink, 'in1')
        self.nw.add_conns(a, b)
        self.nw.solve('design')
        design_state1 = self.nw.save()
        design_state2 = deepcopy(design_state1)
        design_state2["Connection"] = {}

        b.set_attr(design_path=design_state2)
        self.offdesign_TESPyNetworkError(design_path=design_state1, init_only=True)

    def test_Network_missing_connection_in_design_path(self):
        """Test for missing connection data in design case files."""
        pi = Pipe('pipe', Q=0, pr=0.95, design=['pr'], offdesign=['zeta_d4'])
        a = Connection(
            self.source, 'out1', pi, 'in1', m=1, p=1, T=293.15,
            fluid={'water': 1}
        )
        b = Connection(pi, 'out1', self.sink, 'in1')
        self.nw.add_conns(a, b)
        self.nw.solve('design')
        data = self.nw.save()

        data["Connection"] = {}

        self.offdesign_TESPyNetworkError(design_path=data)

    def test_Network_missing_power_connection_section_in_design_path(self):
        """Test a design file missing the PowerConnection section."""
        cp = Compressor("compressor", eta_s=0.8)
        grid = PowerSource("grid")
        a = Connection(
            self.source, "out1", cp, "in1", m=1, p=1, T=25, fluid={"air": 1}
        )
        b = Connection(cp, "out1", self.sink, "in1", p=5)
        e = PowerConnection(grid, "power", cp, "power")
        self.nw.add_conns(a, b, e)
        self.nw.solve("design")
        data = self.nw.save()

        del data["Connection"]["PowerConnection"]

        self.offdesign_TESPyNetworkError(design_path=data)

    def test_Network_missing_connection_section_local_offdesign(self):
        """Test an individual design file missing the Connection section."""
        pi = Pipe("pipe", Q=0, pr=0.95, design=["pr"], offdesign=["zeta_d4"])
        a = Connection(
            self.source, "out1", pi, "in1", m=1, p=1, T=293.15,
            fluid={"water": 1}
        )
        b = Connection(pi, "out1", self.sink, "in1")
        self.nw.add_conns(a, b)
        self.nw.solve("design")
        data = self.nw.save()

        data["Connection"] = {}

        b.set_attr(local_offdesign=True, design_path=data)
        with raises(TESPyNetworkError):
            self.nw.solve("design")

    def test_Network_missing_connection_section_in_init_path(self):
        """Test an init file missing the Connection section is tolerated."""
        pi = Pipe("pipe", Q=0, pr=0.95)
        a = Connection(
            self.source, "out1", pi, "in1", m=1, p=1, T=293.15,
            fluid={"water": 1}
        )
        b = Connection(pi, "out1", self.sink, "in1")
        self.nw.add_conns(a, b)
        self.nw.solve("design")
        data = self.nw.save()

        data["Connection"] = {}

        self.nw.solve("design", init_path=data)
        self.nw.assert_convergence()

    def test_Network_get_comp_without_connections_added(self):
        """Test if components are found prior to initialization."""
        pi = Pipe('pipe')
        a = Connection(self.source, 'out1', pi, 'in1')
        Connection(pi, 'out1', self.sink, 'in1')
        self.nw.add_conns(a)
        with raises(KeyError):
            self.nw.get_comp("sink")

    def test_Network_get_comp_before_initialization(self):
        """Test if components are found prior to initialization."""
        pi = Pipe('pipe')
        a = Connection(self.source, 'out1', pi, 'in1')
        b = Connection(pi, 'out1', self.sink, 'in1')
        self.nw.add_conns(a, b)
        msg = (
            "A component with the label 'pipe' is part of the network "
            "and therefore must be found in the DataFrame."
        )
        assert self.nw.get_comp("pipe") == pi, msg

    def test_Network_access_converged_before_solve(self):
        with raises(AttributeError):
            self.nw.converged


class TestNetworkPreprocessing:

    def setup_method(self):
        self.nwk = Network()
        self.nwk.units.set_defaults(**{
            "pressure": "bar", "pressure_difference": "bar",
            "temperature": "degC", "enthalpy": "kJ/kg"
        })

    def _create_linear_branch(self):
        a = Source("source")
        b = Pipe("pipe")
        c = Sink("sink")

        c1 = Connection(a, "out1", b, "in1", label="1")
        c2 = Connection(b, "out1", c, "in1", label="2")

        self.nwk.add_conns(c1, c2)

    def _create_recirculation(self):
        self.nwk = Network()

        self.nwk = Network()
        self.nwk.units.set_defaults(**{
            "pressure": "bar", "pressure_difference": "bar",
            "temperature": "degC", "enthalpy": "kJ/kg"
        })

        source = Source('source')
        merge = Merge('merge')
        component1 = SimpleHeatExchanger('comp1', pr=1)
        splitter = Splitter('splitter')
        component2 = SimpleHeatExchanger('comp2')
        sink = Sink('sink')

        c1 = Connection(source, 'out1', merge, 'in1', label="1")
        c2 = Connection(merge, 'out1', component1, 'in1', label="2")
        c3 = Connection(component1, 'out1', splitter, 'in1', label="3")
        c4 = Connection(splitter, 'out1', component2, 'in1', label="4")
        c5 = Connection(component2, 'out1', merge, 'in2', label="5")
        c6 = Connection(splitter, 'out2', sink, 'in1', label="6")

        self.nwk.add_conns(c1, c2, c3, c4, c5, c6)

        c1.set_attr(p=1, h=200, m=10)
        c3.set_attr(h=180)
        c4.set_attr(m=1)
        c5.set_attr(h=170)

    @mark.skip("Not implemented")
    def test_fluid_linear_branch_distribution(self):
        raise NotImplementedError()

    @mark.skip("Not implemented")
    def test_fluid_connected_branches_distribution(self):
        raise NotImplementedError()

    @mark.skip("Not implemented")
    def test_fluid_independent_branches_distribution(self):
        raise NotImplementedError()

    def test_linear_branch_massflow_presolve(self):
        self._create_linear_branch()
        c1, c2 = self.nwk.get_conn(["1", "2"])
        b = self.nwk.get_comp("pipe")
        c1.set_attr(fluid={"O2": 1}, p=10, T=-20, m=5)
        c2.set_attr(T=-15)
        b.set_attr(pr=1)
        self.nwk.solve("design")
        self.nwk.assert_convergence()
        variables = [
            data["obj"].get_attr(data["variable"])
            for data in self.nwk.problem.variables_dict.values()
        ]
        # no variable at all, everything must have been presolved
        assert c1.m not in variables
        assert c2.m not in variables
        # first connection pressure and enthalpy not variable
        assert c1.p not in variables
        assert c1.h not in variables
        # second connection pressure and enthalpy not variable
        assert c2.p not in variables
        assert c2.h not in variables

    @mark.skip("Not implemented")
    def test_splitting_branch_massflow_presolve(self):
        raise NotImplementedError()

    def test_double_massflow_specification_linear_branch(self):
        self._create_linear_branch()
        c1, c2 = self.nwk.get_conn(["1", "2"])
        c1.set_attr(fluid={"O2": 1}, m=5)
        c2.set_attr(m=5)
        with raises(TESPyNetworkError):
            self.nwk.solve("design")

    def test_missing_fluid_information(self):
        self._create_linear_branch()
        with raises(TESPyNetworkError):
            self.nwk.solve("design")

    def test_referencing_massflow_specification_linear_branch(self):
        self._create_linear_branch()
        c1, c2 = self.nwk.get_conn(["1", "2"])
        c1.set_attr(fluid={"O2": 1})
        c2.set_attr(m=Ref(c1, 1, 0))
        with raises(TESPyNetworkError):
            self.nwk.solve("design")

    @mark.skip("Not implemented")
    def test_linear_branch_fluid_presolve(self):
        raise NotImplementedError()

    @mark.skip("Not implemented")
    def test_splitting_branch_fluid_presolve(self):
        raise NotImplementedError()

    @mark.skip("Not implemented")
    def test_independent_branch_fluid_presolve(self):
        raise NotImplementedError()

    def test_recirculation_structure_two_fluids_without_starting(self):
        self._create_recirculation()
        c1, c2 = self.nwk.get_conn(["1", "2"])
        c1.set_attr(fluid={"water": 0, "R134a": 1})
        self.nwk.solve("design", init_only=True)
        # the merge passes the composition of its inlets on as starting
        # value instead of the even split
        assert c2.fluid.val["R134a"] > 0.5
        assert c2.fluid.val["R134a"] + c2.fluid.val["water"] == approx(1)

    def test_recirculation_structure_two_fluids_with_starting(self):
        self._create_recirculation()
        c1, c2, c6 = self.nwk.get_conn(["1", "2", "6"])
        c1.set_attr(fluid={"water": 0, "R134a": 1})
        c2.set_attr(fluid0={"water": 0, "R134a": 1})
        self.nwk.solve("design", init_only=True)
        assert c6.fluid.val["R134a"] == 1

    def test_recirculation_structure_single_fluids(self):
        self._create_recirculation()
        c1, c2 = self.nwk.get_conn(["1", "2"])
        c1.set_attr(fluid={"R134a": 1})
        self.nwk.solve("design", init_only=True)
        assert c2.fluid.val["R134a"] == 1


def test_temperature_unit_C_raises():
    nw = Network()
    with raises(ValueError):
        nw.units.set_defaults(temperature="C")


def test_use_cuda_without_it_being_installed():
    nw = Network()

    a = Source("turbine")
    b = Sink("Compressor")

    c1 = Connection(a, "out1", b, "in1")

    nw.add_conns(c1)

    c1.set_attr(m=1, p=1e5, T=300, fluid={"INCOMP::Water": 1})
    nw.solve("design", use_cuda=True)
    nw.assert_convergence()
    assert not nw.problem.use_cuda


def test_component_not_found():
    nw = Network()

    a = Turbine("turbine")
    b = Compressor("Compressor")

    c1 = Connection(a, "out1", b, "in1")
    c2 = Connection(b, "out1", a, "in1")

    nw.add_conns(c1, c2)
    with raises(KeyError):
        nw.get_comp("Turbine")


def test_connection_not_found():
    nw = Network()

    a = Turbine("turbine")
    b = Compressor("Compressor")

    c1 = Connection(a, "out1", b, "in1")
    c2 = Connection(b, "out1", a, "in1")

    nw.add_conns(c1, c2)
    with raises(KeyError):
        nw.get_conn("1")


def _make_simple_network():
    nw = Network()
    so = Source("source")
    si = Sink("sink")
    c = Connection(so, "out1", si, "in1", label="c1")
    nw.add_conns(c)
    return nw, so, si, c


def test_get_comp_found():
    nw, so, si, c = _make_simple_network()
    assert nw.get_comp("source") is so


def test_get_conn_found():
    nw, so, si, c = _make_simple_network()
    assert nw.get_conn("c1") is c


def test_get_ude_found():
    nw, so, si, c = _make_simple_network()
    ude = UserDefinedEquation("my_ude", lambda u: 0, lambda u: [], conns=[c])
    nw.add_ude(ude)
    assert nw.get_ude("my_ude") is ude


def test_ude_returning_nan_raises_informative_error():
    """A UDE returning NaN must be caught early with a clear error message
    naming the offending equation, instead of silently propagating the NaN
    into later iterations and failing with an unrelated error."""
    nw = Network()
    nw.iterinfo = False
    nw.units.set_defaults(pressure="bar", pressure_difference="bar", temperature="degC")

    so = Source("source")
    pi = Pipe("pipe", Q=0, pr=0.95)
    si = Sink("sink")

    c1 = Connection(so, "out1", pi, "in1", label="c1")
    c2 = Connection(pi, "out1", si, "in1", label="c2")
    nw.add_conns(c1, c2)

    c1.set_attr(fluid={"water": 1}, T=30, m=1)

    def func(ude):
        return float("nan")

    def dependents(ude):
        c2, = ude.conns
        return [c2.p]

    ude = UserDefinedEquation("nan_ude", func, dependents, conns=[c2])
    nw.add_ude(ude)

    with raises(TESPyNetworkError, match="nan_ude"):
        nw.solve("design")


def test_missing_source_sink_cycle_closer():
    nw = Network()

    a = Turbine("turbine")
    b = Compressor("Compressor")

    c1 = Connection(a, "out1", b, "in1")
    c2 = Connection(b, "out1", a, "in1")

    nw.add_conns(c1, c2)
    with raises(TESPyNetworkError):
        nw.solve("design")


def test_dublicated_linear_dependent_variables():
    nw = Network()
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar", "temperature": "degC"
    })

    so = Source("source")
    heater = SimpleHeatExchanger("heater")
    compressor = Compressor("compressor")
    turbine = Turbine("turbine")
    si = Sink("sink")

    c1 = Connection(so, "out1", compressor, "in1", label="c1")
    c2 = Connection(compressor, "out1", heater, "in1", label="c2")
    c3 = Connection(heater, "out1", turbine, "in1", label="c3")
    c4 = Connection(turbine, "out1", si, "in1", label="c4")

    nw.add_conns(c1, c2, c3, c4)

    # fluid has to be specified, otherwise crash due to other issue
    c1.set_attr(fluid={"air": 1}, p=Ref(c4, 1, 0))
    c4.set_attr(p=Ref(c1, 1, 0))

    with raises(TESPyNetworkError):
        nw.solve("design", init_only=True)


def test_cyclic_linear_dependent_variables():
    nw = Network()
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar", "temperature": "degC"
    })

    so = Source("source")
    heater = SimpleHeatExchanger("heater")
    compressor = Compressor("compressor")
    turbine = Turbine("turbine")
    si = Sink("sink")

    c1 = Connection(so, "out1", compressor, "in1", label="c1")
    c2 = Connection(compressor, "out1", heater, "in1", label="c2")
    c3 = Connection(heater, "out1", turbine, "in1", label="c3")
    c4 = Connection(turbine, "out1", si, "in1", label="c4")

    nw.add_conns(c1, c2, c3, c4)

    # fluid has to be specified, otherwise crash due to other issue
    c1.set_attr(fluid={"air": 1}, p=Ref(c2, 1, 0))
    c2.set_attr(p=Ref(c4, 1, 0))
    c4.set_attr(p=Ref(c1, 1, 0))

    with raises(TESPyNetworkError):
        nw.solve("design", init_only=True)

    cycle = nw.problem.structure_graph.find_cycle()
    # checksum for the variable numbers
    assert sum(cycle) == 19


def test_cyclic_linear_dependent_with_merge_and_split():
    nw = Network()
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar", "temperature": "degC"
    })

    so = Source("source")
    splitter = Splitter("splitter")
    heater1 = SimpleHeatExchanger("heater 1")
    heater2 = SimpleHeatExchanger("heater 2")
    merge = Merge("merge")
    si = Sink("sink")

    c1 = Connection(so, "out1", splitter, "in1", label="c1")
    c2 = Connection(splitter, "out1", heater1, "in1", label="c2")
    c3 = Connection(heater1, "out1", merge, "in1", label="c3")
    c4 = Connection(splitter, "out2", heater2, "in1", label="c4")
    c5 = Connection(heater2, "out1", merge, "in2", label="c5")
    c6 = Connection(merge, "out1", si, "in1", label="c6")

    nw.add_conns(c1, c2, c3, c4, c5, c6)

    # fluid has to be specified, otherwise crash due to other issue
    c1.set_attr(fluid={"air": 1}, p=1)
    heater1.set_attr(pr=0.98)
    heater2.set_attr(pr=0.98)

    with raises(TESPyNetworkError):
        nw.solve("design", init_only=True)

    cycle = nw.problem.structure_graph.find_cycle()
    # checksum for the variable numbers
    assert sum(cycle) == 45


def test_missing_cyclecloser_but_no_missing_source():
    nw = Network()
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar", "temperature": "degC",
        "enthalpy": "kJ/kg"
    })

    # Components
    source = Source("source")
    sink = Sink("sink")
    comp = Compressor("compressor")
    cond = MovingBoundaryHeatExchanger("condenser")
    valve = Valve("valve")
    evap = SimpleHeatExchanger("evaporator")

    # Connections (closed loop but no CycleCloser)
    c1 = Connection(evap, "out1", comp, "in1")
    c2 = Connection(comp, "out1", cond, "in1")
    c3 = Connection(cond, "out1", valve, "in1")
    c4 = Connection(valve, "out1", evap, "in1")
    c5 = Connection(source, "out1", cond, "in2")
    c6 = Connection(cond, "out2", sink, "in1")

    nw.add_conns(c1, c2, c3, c4,c5,c6)

    # Set fluid and boundary conditions
    c2.set_attr(fluid={"PROPANE": 1})
    c5.set_attr(fluid={'WATER':1}, p=1, T=50)

    # Component parameters
    comp.set_attr(eta_s=0.7)
    cond.set_attr(td_pinch=3, Q=-15e3)
    evap.set_attr(pr=1, Tamb = 5)

    # This will fail with a fluid key error (instead of warning for the
    # absence of cycle closer)
    with raises(TESPyNetworkError):
        nw.solve(mode="design")


def test_two_phase_in_supercritical_starting_pressure_convergence():
    nw = Network()
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar", "temperature": "degC"
    })

    so = Source("source")
    heater = SimpleHeatExchanger("heater")
    si = Sink("sink")

    c1 = Connection(so, "out1", heater, "in1", label="c1")
    c2 = Connection(heater, "out1", si, "in1", label="c2")

    nw.add_conns(c1, c2)

    c1.set_attr(fluid={"water": 1}, m=1, p=250, T=400)
    c2.set_attr(x=1, p0=250)

    heater.set_attr(Q=0)

    nw.solve("design")
    nw.assert_convergence()
    assert approx(c2.h.val_SI) == c1.h.val_SI
    assert approx(c2.p.val) == 160.67964


@pytest.mark.filterwarnings("ignore:A block did not converge:FutureWarning")
def test_two_phase_in_supercritical_pressure_non_convergence():
    nw = Network()
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar", "temperature": "degC"
    })

    so = Source("source")
    heater = SimpleHeatExchanger("heater")
    si = Sink("sink")

    c1 = Connection(so, "out1", heater, "in1", label="c1")
    c2 = Connection(heater, "out1", si, "in1", label="c2")

    nw.add_conns(c1, c2)

    c1.set_attr(fluid={"water": 1}, m=1, p=500, T=400)
    c2.set_attr(x=1, p0=250)

    heater.set_attr(Q=0)

    nw.solve("design")
    # the two phase specification bounds the pressure below the critical
    # point, so instead of crashing on the property call (status 99) the
    # solver stalls at the bound without progress
    assert nw.status == 2


def test_postprocessing_supercritical():
    nw = Network()
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar", "temperature": "degC"
    })

    so = Source("source")
    si = Sink("sink")

    c1 = Connection(so, "out1", si, "in1", label="c1")

    nw.add_conns(c1)

    c1.set_attr(fluid={"water": 1}, m=1, p=500, T=400)
    nw.solve("design")
    assert np.isnan(c1.td_dew.val)
    assert np.isnan(c1.x.val)


def test_nonconverged_simulation_does_not_overwrite_component_specification_1():
    """This creates a result, that shows as converged but actually it did not
    because of internal convergence helpers. It tests, that the user specified
    input is not overwritten by the erroneous result
    """
    nw = Network()
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", temperature="degC"
    )

    inflow = Source("inflow")
    outflow = Sink("outflow")
    instance = SimpleHeatExchanger("heat exchanger")

    c1 = Connection(inflow, "out1", instance, "in1")
    c2 = Connection(instance, "out1", outflow, "in1")

    nw.add_conns(c1, c2)
    c1.set_attr(m=0.1, fluid={"N2": 0.7, "O2": 0.15, "Water": 0.15})
    c2.set_attr(p=1, T=20)
    instance.set_attr(Q=1e4, zeta_d4=1e6)

    nw.solve("design")
    assert nw.status == 2
    assert np.isnan(c1.T.val_SI)
    assert instance.zeta_d4.val == 1e6
    assert np.isnan(instance.zeta_d4.val_SI)


def test_nonconverged_simulation_does_not_overwrite_component_specification_2():
    """This creates a result, that shows as converged but actually it did not
    because of internal convergence helpers. It tests, that the user specified
    input is not overwritten by the erroneous result
    """
    nw = Network()
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", temperature="degC"
    )

    inflow = Source("source")
    outflow = Sink("sink")
    instance = SimpleHeatExchanger("heatexchanger")

    c1 = Connection(inflow, "out1", instance, "in1", label="c1")
    c2 = Connection(instance, "out1", outflow, "in1", label="c2")

    nw.add_conns(c1, c2)


    c1.set_attr(fluid={"H2O": 1}, T=30, p=1)
    c2.set_attr(T=19.5)
    instance.set_attr(Tamb=20, UA=500, pr=1)
    nw.solve("design")

    assert nw.problem.residual < 1e-3  # residual shows convergence
    assert nw.status == 2  # status shows non-convergence

    assert np.isnan(instance.UA.val_SI)  # calculated SI value is not equal to inputted value
    assert instance.UA.val == 500  # inputted value stays the same

    # recalculation works, because old UA input is correctly retained
    c2.set_attr(T=20.2)
    nw.solve("design")
    assert nw.status == 0


def test_offdesign_of_component_parameter_group():

    nw = Network()
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", temperature="degC"
    )

    inflow = Source("source")
    outflow = Sink("sink")
    instance = Pipe("pipe")

    c1 = Connection(inflow, "out1", instance, "in1", label="c1")
    c2 = Connection(instance, "out1", outflow, "in1", label="c2")

    nw.add_conns(c1, c2)

    c1.set_attr(fluid={"H2O": 1}, T=30, p=1, m=1)
    c2.set_attr(T=19.5, p=0.9, design=["p"])
    instance.set_attr(D=0.1, ks=0.0001, L=50, offdesign=["darcy_group"])
    nw.solve("design")
    nw.assert_convergence()
    assert not instance.darcy_group.is_set

    design_state = nw.save()
    nw.solve("offdesign", design_path=design_state)
    nw.assert_convergence()
    assert instance.darcy_group.is_set


def test_design_of_component_parameter_group():

    nw = Network()
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", temperature="degC"
    )

    inflow = Source("source")
    outflow = Sink("sink")
    instance = Pipe("pipe")

    c1 = Connection(inflow, "out1", instance, "in1", label="c1")
    c2 = Connection(instance, "out1", outflow, "in1", label="c2")

    nw.add_conns(c1, c2)

    c1.set_attr(fluid={"H2O": 1}, T=30, p=1, m=1)
    c2.set_attr(T=19.5, offdesign=["p"])
    instance.set_attr(D=0.1, ks=0.0001, L=50, design=["darcy_group"])
    nw.solve("design")
    nw.assert_convergence()
    assert instance.darcy_group.is_set

    design_state = nw.save()
    nw.solve("offdesign", design_path=design_state)
    nw.assert_convergence()
    assert not instance.darcy_group.is_set


class WaterElectrolyzer(WaterElectrolyzer):

    def get_mandatory_constraints(self):
        constraints = super().get_mandatory_constraints()
        constraints['mass_flow_constraints'] = MandatoryConstraint(**{
            'func': self.reactor_mass_flow_func,
            'deriv': self.reactor_mass_flow_deriv,
            'dependents': self.reactor_mass_flow_dependents,
            'num_eq_sets': 2
        })
        return constraints

    def reactor_mass_flow_func(self):
        r"""
        Equations for mass conservation.

        Returns
        -------
        residual : list
            Residual values of equation.

            .. math::

                O_2 = \frac{M_{O_2}}{M_{O_2} + 2 \cdot M_{H_2}}\\
                0 =\dot{m}_\mathrm{in,1}-\dot{m}_\mathrm{out,1}\\
                0=O_2\cdot\dot{m}_\mathrm{H_{2}O,in,2}-
                \dot{m}_\mathrm{O_2,out,2}\\
                0 = \left(1 - O_2\right) \cdot \dot{m}_\mathrm{H_{2}O,in,2} -
                \dot{m}_\mathrm{H_2,out,3}
        """
        # calculate the ratio of o2 in water
        M_o2 = self.outl[1].fluid.wrapper[self.o2]._molar_mass
        M_h2 = self.outl[2].fluid.wrapper[self.h2]._molar_mass

        o2 = M_o2 / (M_o2 + 2 * M_h2)
        # equations for mass flow balance electrolyzer
        residual = []
        residual += [o2 * self.inl[1].m.val_SI - self.outl[1].m.val_SI]
        residual += [(1 - o2) * self.inl[1].m.val_SI - self.outl[2].m.val_SI]
        return np.array(residual)

    def reactor_mass_flow_deriv(self, increment_filter, k, dependents=None):
        r"""
        Calculate the partial derivatives for all mass flow balance equations.

        Returns
        -------
        deriv : ndarray
            Matrix with partial derivatives for the mass flow equations.
        """
        deriv_to_m_in = _numeric_deriv(
            self.inl[1].m._reference_container, self.reactor_mass_flow_func
        )
        deriv_to_m_out1 = _numeric_deriv(
            self.outl[1].m._reference_container, self.reactor_mass_flow_func
        )
        deriv_to_m_out2 = _numeric_deriv(
            self.outl[2].m._reference_container, self.reactor_mass_flow_func
        )

        self._partial_derivative(self.inl[1].m, k, deriv_to_m_in[0])
        self._partial_derivative(self.outl[1].m, k, deriv_to_m_out1[0])

        k += 1
        self._partial_derivative(self.inl[1].m, k, deriv_to_m_in[1])
        self._partial_derivative(self.outl[2].m, k, deriv_to_m_out2[1])


def test_component_with_numpy_array_in_residual():
    nw = Network()
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar",
        "temperature": "degC", "power": "MW"
    })
    instance = WaterElectrolyzer('electrolyzer')

    fw = Source('feed water')
    cw_in = Source('cooling water')
    o2 = Sink('oxygen sink')
    h2 = Sink('hydrogen sink')
    cw_out = Sink('cooling water sink')

    instance.set_attr(pr=0.99, eta=1)

    cw_el = Connection(
        cw_in, 'out1', instance, 'in1', fluid={'H2O': 1}, T=20, p=1
    )
    el_cw = Connection(instance, 'out1', cw_out, 'in1', T=45)

    nw.add_conns(cw_el, el_cw)

    fw_el = Connection(fw, 'out1', instance, 'in2', label='h2o')
    el_o2 = Connection(instance, 'out2', o2, 'in1')
    el_h2 = Connection(instance, 'out3', h2, 'in1', label='h2')

    nw.add_conns(fw_el, el_o2, el_h2)

    fw_el.set_attr(T=25, p=1)
    el_h2.set_attr(T=25)
    instance.set_attr(P=2.5)

    nw.solve('design')
    nw.assert_convergence()


def test_generates_fluid_wrapper_branches_with_inherited_component():

    class FakeSource(Source):
        pass

    nw = Network()

    so = FakeSource('feed water')
    si = Sink('oxygen sink')

    c1 = Connection(so, 'out1', si, 'in1', fluid={'H2O': 1}, T=20 + 273.15, p=1e5)
    nw.add_conns(c1)

    nw.solve("design", init_only=True)


def test_fluid_kwargs_propagation():
    nw = Network()
    nw.units.set_defaults(
        temperature="°C", pressure="bar", pressure_difference="bar"
    )

    pipe = SimpleHeatExchanger("pipe")

    so = Source("source")
    si = Sink("sink")

    c1 = Connection(so, "out1", pipe, "in1", label="c1")
    c2 = Connection(pipe, "out1", si, "in1", label="c2")

    nw.add_conns(c1, c2)

    fluid_kwargs = {
        "temperature_data": np.array([273.15, 373.15]),
        "density_data": np.array([1000, 1100]),
        "heat_capacity_data": np.array([4000, 4100]),
        "viscosity_data": np.array([0.05, 0.00025]),
        "conductivity_data": np.array([0.1425, 0.135])
    }

    c1.set_attr(
        fluid={"f": 1},
        fluid_engines={"f": IncompressibleFluidWrapper},
        fluid_wrapper_kwargs={"f": fluid_kwargs},
        p=1, T=30
    )
    c2.set_attr(p=0.9, T=50)
    pipe.set_attr(Q=1500)

    nw.solve("design")

    # 50 °C is exactly half of range
    # heat capacity is implicitly tested, as it is required to find the
    # temperature from the enthalpy passed into the function
    assert approx(1 / c2.calc_vol()) == 1050
    assert approx(
        conductivity_mix_ph(c2.p.val_SI, c2.h.val_SI, c2.fluid_data)
    ) == 0.13875


def test_skip_postprocessing():
    nw = Network()
    nw.units.set_defaults(temperature="°C", pressure="bar", pressure_difference="bar")

    pipe = SimpleHeatExchanger("pipe")

    so = Source("source")
    si = Sink("sink")

    c1 = Connection(so, "out1", pipe, "in1", label="c1")
    c2 = Connection(pipe, "out1", si, "in1", label="c2")

    nw.add_conns(c1, c2)

    fluid_kwargs = {
        "temperature_data": np.array([273.15, 373.15]),
        "density_data": np.array([1000, 1100]),
        "heat_capacity_data": np.array([4000, 4100]),
        "viscosity_data": np.array([0.05, 0.00025]),
        "conductivity_data": np.array([0.1425, 0.135])
    }

    c1.set_attr(
        fluid={"f": 1},
        fluid_engines={"f": IncompressibleFluidWrapper},
        fluid_wrapper_kwargs={"f": fluid_kwargs},
        p=1, T=30
    )
    c2.set_attr(p=0.9, T=50)
    pipe.set_attr(Q=1500)

    nw.solve("design", skip_postprocess=True)
    nw.assert_convergence()

    assert np.isnan(pipe.pr.val)
    assert np.isnan(pipe.dp.val)
    assert np.isnan(c2.v.val)
    assert np.isnan(c1.s.val)


def test_setting_ref_on_hex_leads_to_linear_dependency():
    nw = Network()
    nw.units.set_defaults(
        temperature="°C",
        pressure="bar", pressure_difference="bar"
    )

    so1 = Source("source1")
    si1 = Sink("sink1")
    so2 = Source("source2")
    si2 = Sink("sink2")

    hex = MovingBoundaryHeatExchanger("hex")

    c1 = Connection(so1, "out1", hex, "in1", label="c1")
    c2 = Connection(hex, "out1", si1, "in1", label="c2")
    c3 = Connection(so2, "out1", hex, "in2", label="c3")
    c4 = Connection(hex, "out2", si2, "in1", label="c4")

    nw.add_conns(c1, c2, c3, c4)

    c1.set_attr(fluid={"water": 1}, td_dew=10, T=70, m=1)
    c2.set_attr(x=0.5)

    c3.set_attr(fluid={"air": 1}, T=40, p=1)
    c4.set_attr(T=Ref(c3, 1, 5))

    hex.set_attr(dp1=0, dp2=0)
    nw.solve("design")
    c3.set_attr(T=c4.T.val)
    nw.solve("design")
    assert nw.status == 0


def test_export_creates_nonexistent_directory(tmp_path):
    nw = Network()
    nw.units.set_defaults(
        temperature="°C", pressure="bar", pressure_difference="bar"
    )
    nw.iterinfo = False
    so = Source("source")
    si = Sink("sink")
    c = Connection(so, "out1", si, "in1")
    nw.add_conns(c)
    c.set_attr(fluid={"water": 1}, T=25, p=1, m=1)
    nw.solve("design")
    nw.assert_convergence()

    export_path = tmp_path / "new_subdir" / "network.json"
    nw.export(str(export_path))
    assert export_path.exists()
    design_path = tmp_path / "new_subdir" / "design.json"
    nw.save(design_path)
    assert design_path.exists()


def test_export_before_solve_keeps_network_units(tmp_path):
    """Plain numeric specifications mean the network's default units.

    Exporting a never solved network used to serialize them with the
    global default units instead (T=200 under degC defaults became
    200 K on import).
    """
    nw = Network()
    nw.units.set_defaults(
        temperature="°C", pressure="bar", pressure_difference="bar",
        heat="kW"
    )
    nw.iterinfo = False
    pipe = Pipe("pipe", pr=1, Q=0)
    c1 = Connection(Source("source"), "out1", pipe, "in1", label="c1")
    c2 = Connection(pipe, "out1", Sink("sink"), "in1", label="c2")
    nw.add_conns(c1, c2)
    c1.set_attr(fluid={"water": 1}, T=200, p=10, m=1)

    export_path = tmp_path / "network.json"
    nw.export(str(export_path))

    imported = Network.from_json(str(export_path))
    imported.iterinfo = False
    imported.solve("design")
    imported.assert_convergence()
    assert imported.get_conn("c1").T.val_SI == approx(473.15)
    assert imported.get_conn("c1").p.val_SI == approx(10e5)
    assert imported.get_comp("pipe").Q.val_SI == approx(0.0)


class TestBackwardsCompatibility:
    """Verify that export and state files written by v0.11.4 are readable."""

    _HERE = os.path.dirname(os.path.abspath(__file__))

    def test_v011_export_design_and_offdesign(self):
        """v0.11.4 export and design state: import, design, offdesign work."""
        nw = Network.from_json(os.path.join(self._HERE, "_exported_nwk_v0_11.json"))
        nw.iterinfo = False
        nw.solve("design")
        nw.assert_convergence()
        nw.get_comp('compressor').set_attr(igva='var')
        nw.solve(
            "offdesign",
            design_path=os.path.join(self._HERE, "_design_state_v0_11.json")
        )
        nw.assert_convergence()

    def test_problem_access_before_solve_raises(self):
        nw = Network()
        with raises(TESPyNetworkError):
            nw.problem
        with raises(AttributeError):
            nw.residual


class TestSaveClearRestoreSpecifications:

    def setup_method(self):
        self.nw = Network()
        self.nw.iterinfo = False
        self.nw.units.set_defaults(**{
            "pressure": "bar", "pressure_difference": "bar",
            "temperature": "degC"
        })

        self.pipe = Pipe("pipe")
        c1 = Connection(Source("source 1"), "out1", self.pipe, "in1", label="c1")
        c2 = Connection(self.pipe, "out1", Sink("sink 1"), "in1", label="c2")

        self.valve = Valve("valve")
        c3 = Connection(Source("source 2"), "out1", self.valve, "in1", label="c3")
        c4 = Connection(self.valve, "out1", Sink("sink 2"), "in1", label="c4")

        self.nw.add_conns(c1, c2, c3, c4)

        c1.set_attr(fluid={"H2O": 1}, m=1, T=25, p=2)
        c2.set_attr(p=1.9)
        self.pipe.set_attr(Q=0, D="var", ks=0.00005, L=100)

        c3.set_attr(fluid={"N2": 0.8, "O2": 0.2}, T=25, p=10, m=Ref(c1, 2, -0.5))
        self.valve.set_attr(dp_char={
            "char_func": CharLine(x=[0.5, 1, 2, 3], y=[1] * 4, y_unit="bar"),
            "is_set": True
        })

        self.udv = UserDefinedVariable("myvar", val0=1.0)

        def ude_func(ude):
            return (
                ude.params["udv"].variable.val_SI
                - 2 * ude.conns[0].m.val_SI
            )

        def ude_dependents(ude):
            return [ude.conns[0].m, ude.params["udv"].variable]

        self.ude = UserDefinedEquation(
            "myude", ude_func, ude_dependents,
            conns=[c1], params={"udv": self.udv}
        )
        self.nw.add_ude(self.ude)
        self.nw.add_udv(self.udv)

    def _solve_and_collect_results(self):
        self.nw.solve("design")
        self.nw.assert_convergence()
        return {
            c.label: (c.m.val_SI, c.p.val_SI, c.h.val_SI)
            for c in self.nw.conns["object"]
        }

    def test_save_clear_restore_round_trip(self):
        results = self._solve_and_collect_results()
        D_design = self.pipe.D.val
        specs = self.nw.save_specifications()

        assert specs["Connection"]["c3"]["m_ref"]["conn"] == "c1"
        assert specs["Component"]["pipe"]["D"]["is_var"]
        assert specs["Connection"]["c1"]["T"]["val"] == 25
        assert specs["Connection"]["c1"]["T"]["unit"] == "degree_Celsius"
        assert specs["UserDefinedEquation"]["myude"]["is_set"]
        assert specs["UserDefinedVariable"]["myvar"]["is_var"]

        self.nw.clear_specifications()
        for c in self.nw.conns["object"]:
            for container in c.property_data.values():
                assert not container.is_set
        for cp in self.nw.comps["object"]:
            for container in cp.parameters.values():
                assert not container.is_set
        assert not self.pipe.D.is_var
        assert not self.valve.dp_char.is_set
        assert not self.ude.is_set
        assert not self.udv.variable.is_var

        self.nw.restore_specifications(specs)
        restored_results = self._solve_and_collect_results()
        assert approx(D_design) == self.pipe.D.val
        assert approx(self.udv.variable.val_SI) == 2
        for label, values in results.items():
            assert approx(values) == restored_results[label]

    def test_save_restore_from_file(self, tmp_path):
        results = self._solve_and_collect_results()
        path = os.path.join(tmp_path, "specs.json")
        self.nw.save_specifications(path)

        self.nw.clear_specifications()
        self.nw.restore_specifications(path)
        restored_results = self._solve_and_collect_results()
        for label, values in results.items():
            assert approx(values) == restored_results[label]

    def test_restore_after_specification_change(self):
        results = self._solve_and_collect_results()
        specs = self.nw.save_specifications()

        c1 = self.nw.get_conn("c1")
        c1.set_attr(T=None, h=c1.h.val, m=0.7)
        self.pipe.set_attr(Q=-1e4)
        self._solve_and_collect_results()
        assert not c1.T.is_set
        assert c1.h.is_set

        self.nw.restore_specifications(specs)
        assert c1.T.is_set
        assert not c1.h.is_set
        assert self.pipe.Q.val == 0
        restored_results = self._solve_and_collect_results()
        for label, values in results.items():
            assert approx(values) == restored_results[label]

    def test_restore_after_fluid_change(self):
        results = self._solve_and_collect_results()
        specs = self.nw.save_specifications()

        c3 = self.nw.get_conn("c3")
        c3.set_attr(fluid={"N2": 0.6, "O2": 0.4})
        self._solve_and_collect_results()

        self.nw.restore_specifications(specs)
        assert approx(c3.fluid.val["N2"]) == 0.8
        assert approx(c3.fluid.val["O2"]) == 0.2
        restored_results = self._solve_and_collect_results()
        for label, values in results.items():
            assert approx(values) == restored_results[label]

    def test_restore_after_unit_change(self):
        results = self._solve_and_collect_results()
        specs = self.nw.save_specifications()

        with warns(UserWarning):
            self.nw.units.set_defaults(**{
                "pressure": "MPa", "pressure_difference": "kPa",
                "temperature": "K", "enthalpy": "kJ/kg"
            })

        self.nw.restore_specifications(specs)

        # the starting values are interpreted in stored units
        c2 = self.nw.get_conn("c2")
        m_SI, p_SI, h_SI = results["c2"]
        assert str(c2.p.val0_with_unit.units) == "bar"
        assert approx(c2.m.val0_with_unit.m_as("kg/s")) == m_SI
        assert approx(c2.p.val0_with_unit.m_as("Pa")) == p_SI
        assert approx(c2.h.val0_with_unit.m_as("J/kg")) == h_SI

    def test_restore_specifications_saved_before_solving(self):
        specs = self.nw.save_specifications()

        for conn_data in specs["Connection"].values():
            assert "good_starting_values" not in conn_data
            for entry in conn_data.values():
                assert "val0" not in entry

        c1 = self.nw.get_conn("c1")
        c1.set_attr(T=None, h=1.2e5, m=0.7)
        self.pipe.set_attr(Q=-1e4)
        self._solve_and_collect_results()

        self.nw.restore_specifications(specs)
        assert c1.T.is_set
        assert not c1.h.is_set
        # original starting values not present because not so
        assert not c1.good_starting_values
        self._solve_and_collect_results()
        assert approx(c1.T.val_SI) == 25 + 273.15
        assert approx(self.pipe.Q.val_SI) == 0


def test_restore_specifications_preserves_starting_values():
    nw = Network()
    nw.iterinfo = False
    nw.units.set_defaults(**{
        "pressure": "bar", "pressure_difference": "bar", "temperature": "degC"
    })

    hx = MovingBoundaryHeatExchanger("condenser")
    c1 = Connection(Source("hot source"), "out1", hx, "in1", label="c1")
    c2 = Connection(hx, "out1", Sink("hot sink"), "in1", label="c2")
    c3 = Connection(Source("cold source"), "out1", hx, "in2", label="c3")
    c4 = Connection(hx, "out2", Sink("cold sink"), "in1", label="c4")
    nw.add_conns(c1, c2, c3, c4)

    # condensing hot side with desuperheating and subcooling at very low pinch
    c1.set_attr(fluid={"NH3": 1}, m=1, td_dew=60, T=120)
    c2.set_attr(td_bubble=5)
    c3.set_attr(fluid={"water": 1}, p=1, T=50)
    hx.set_attr(dp1=0.0, dp2=0.0, td_pinch=0.05)

    nw.solve("design")
    nw.assert_convergence()

    # UA instead of pinch with good set of starting values converges
    hx.set_attr(td_pinch=None, UA=hx.UA.val_SI)
    nw.solve("design")
    nw.assert_convergence()

    # save and change operating point
    specs = nw.save_specifications()
    hx.set_attr(UA=None, td_pinch=5)
    nw.solve("design")
    nw.assert_convergence()

    # restore and start with saved starting values should converge
    nw.restore_specifications(specs)
    nw.solve("design")
    nw.assert_convergence()
    assert approx(hx.td_pinch.val_SI, abs=1e-3) == 0.05


class TestSaveRestoreFluidVariability:

    def setup_method(self):
        self.nw = Network()
        self.nw.iterinfo = False
        self.nw.units.set_defaults(**{
            "pressure": "bar", "pressure_difference": "bar",
            "temperature": "degC"
        })

        merge = Merge("merge", num_in=2)
        self.c1 = Connection(Source("source 1"), "out1", merge, "in1", label="c1")
        self.c2 = Connection(Source("source 2"), "out1", merge, "in2", label="c2")
        self.c3 = Connection(merge, "out1", Sink("sink"), "in1", label="c3")
        self.nw.add_conns(self.c1, self.c2, self.c3)

    def _set_state_a(self):
        # composition on c3 fixed, mass flow of c2 is a variable
        self.c1.set_attr(fluid={"N2": 1}, m=1, p=1, T=25)
        self.c2.set_attr(fluid={"O2": 1}, T=25)
        self.c3.set_attr(fluid={"N2": 0.5, "O2": 0.5})

    def _set_state_b(self):
        # mass flows fixed, composition on c3 is a variable
        self.c1.set_attr(fluid={"N2": 1}, m=1, p=1, T=25)
        self.c2.set_attr(fluid={"O2": 1}, m=1, T=25)

    def test_fluid_fixed_and_variable_round_trip(self):
        self._set_state_a()
        self.nw.solve("design")
        self.nw.assert_convergence()
        assert approx(self.c2.m.val_SI) == 1
        specs_a = self.nw.save_specifications()

        self.nw.clear_specifications()
        self._set_state_b()
        self.nw.solve("design")
        self.nw.assert_convergence()
        assert approx(self.c3.fluid.val["N2"]) == 0.5
        specs_b = self.nw.save_specifications()

        self.nw.restore_specifications(specs_a)
        assert self.c3.fluid.is_set == {"N2", "O2"}
        assert not self.c2.m.is_set
        self.nw.solve("design")
        self.nw.assert_convergence()
        assert approx(self.c2.m.val_SI) == 1

        self.nw.restore_specifications(specs_b)
        assert self.c3.fluid.is_set == set()
        assert self.c2.m.is_set
        self.nw.solve("design")
        self.nw.assert_convergence()
        assert approx(self.c3.fluid.val["N2"]) == 0.5
        assert approx(self.c3.fluid.val["O2"]) == 0.5

    def test_restore_into_structurally_identical_clone(self):
        self._set_state_a()
        self.nw.solve("design")
        self.nw.assert_convergence()

        clone = Network.from_dict(self.nw.export())
        clone.iterinfo = False

        self.c1.set_attr(m=2)
        self.nw.solve("design")
        self.nw.assert_convergence()
        specs = self.nw.save_specifications()

        clone.restore_specifications(specs)
        clone.solve("design")
        clone.assert_convergence()
        assert approx(clone.get_conn("c1").m.val_SI) == 2
        assert approx(clone.get_conn("c2").m.val_SI) == self.c2.m.val_SI


class TestSharedObjectsBetweenNetworks:

    class PipeSubsystem(Subsystem):

        def __init__(self, label):
            self.num_in = 1
            self.num_out = 1
            super().__init__(label)

        def create_network(self):
            pipe = Pipe("pipe")
            c1 = Connection(self.inlet, "out1", pipe, "in1", label="s1")
            c2 = Connection(pipe, "out1", self.outlet, "in1", label="s2")
            self.add_conns(c1, c2)

    def test_subsystem_in_second_network_raises(self):
        sub = self.PipeSubsystem("sub")

        nw1 = Network()
        nw1.add_subsystems(sub)

        nw2 = Network()
        with raises(TESPyNetworkError):
            nw2.add_subsystems(sub)

    def test_component_in_second_network_raises(self):
        pipe = Pipe("pipe")

        nw1 = Network()
        c11 = Connection(Source("source 1"), "out1", pipe, "in1", label="c11")
        c12 = Connection(pipe, "out1", Sink("sink 1"), "in1", label="c12")
        nw1.add_conns(c11, c12)

        nw2 = Network()
        c21 = Connection(Source("source 2"), "out1", pipe, "in1", label="c21")
        c22 = Connection(pipe, "out1", Sink("sink 2"), "in1", label="c22")
        with raises(TESPyNetworkError):
            nw2.add_conns(c21, c22)

    def test_moving_objects_after_deletion_works(self):
        sub = self.PipeSubsystem("sub")

        nw1 = Network()
        c11 = Connection(Source("source 1"), "out1", sub, "in1", label="c11")
        c12 = Connection(sub, "out1", Sink("sink 1"), "in1", label="c12")
        nw1.add_conns(c11, c12)
        nw1.add_subsystems(sub)

        nw1.del_conns(c11, c12)
        nw1.del_subsystems(sub)

        nw2 = Network()
        c21 = Connection(Source("source 2"), "out1", sub, "in1", label="c21")
        c22 = Connection(sub, "out1", Sink("sink 2"), "in1", label="c22")
        nw2.add_conns(c21, c22)
        nw2.add_subsystems(sub)
        nw2.check_topology()

    def test_ude_in_second_network_raises(self):
        ude = UserDefinedEquation("myude", lambda ude: 0, lambda ude: [])
        nw1 = Network()
        nw1.add_ude(ude)
        nw2 = Network()
        with raises(TESPyNetworkError):
            nw2.add_ude(ude)

        nw1.del_ude(ude)
        nw2.add_ude(ude)

    def test_udv_in_second_network_raises(self):
        udv = UserDefinedVariable("myvar", val0=1)
        nw1 = Network()
        nw1.add_udv(udv)
        nw2 = Network()
        with raises(TESPyNetworkError):
            nw2.add_udv(udv)

        nw1.del_udv(udv)
        nw2.add_udv(udv)


class TestSerializationMeta:

    def setup_method(self):
        self.nw = Network(iterinfo=False)
        so = Source("source")
        pi = Pipe("pipe", pr=0.95, Q=-1e4)
        si = Sink("sink")
        c1 = Connection(so, "out1", pi, "in1", label="c1")
        c2 = Connection(pi, "out1", si, "in1", label="c2")
        self.nw.add_conns(c1, c2)
        c1.set_attr(fluid={"water": 1}, m=1, p=5e5, T=320)
        self.nw.solve("design")
        self.data = {
            "network": self.nw.export(),
            "state": self.nw.save(),
            "specifications": self.nw.save_specifications(),
        }

    def _load(self, kind, data):
        if kind == "network":
            Network.from_dict(deepcopy(data))
        elif kind == "state":
            self.nw.solve("offdesign", design_path=deepcopy(data))
        else:
            self.nw.restore_specifications(data)

    @mark.parametrize("kind", ["network", "state", "specifications"])
    def test_meta_block_in_dict(self, kind):
        meta = self.data[kind]["meta"]
        assert meta["kind"] == kind
        assert meta["format_version"] == FORMAT_VERSION
        assert meta["tespy_version"] == __version__
        assert "tespy_commit" in meta
        assert "created" in meta

    def test_meta_block_in_json(self, tmp_path):
        self.nw.save(tmp_path / "state.json")
        self.nw.export(tmp_path / "export.json")
        self.nw.save_specifications(tmp_path / "specs.json")
        for name, kind in [
                ("state", "state"), ("export", "network"),
                ("specs", "specifications")]:
            with open(tmp_path / f"{name}.json") as f:
                assert json.load(f)["meta"]["kind"] == kind

    @mark.parametrize("kind", ["network", "state", "specifications"])
    def test_matching_kind_loads_without_warning(self, kind):
        with warnings.catch_warnings():
            warnings.simplefilter("error", FutureWarning)
            self._load(kind, self.data[kind])

    @mark.parametrize("expected, found", [
        (expected, found)
        for expected in ["network", "state", "specifications"]
        for found in ["network", "state", "specifications"]
        if expected != found
    ])
    @mark.parametrize("legacy", [False, True])
    def test_mismatched_kind_raises(self, expected, found, legacy):
        data = deepcopy(self.data[found])
        if legacy:
            del data["meta"]
        with raises(TESPyNetworkError, match="Expected"):
            self._load(expected, data)

    @mark.parametrize("kind", ["network", "state", "specifications"])
    def test_legacy_data_raises(self, kind):
        data = deepcopy(self.data[kind])
        del data["meta"]
        with raises(TESPyNetworkError, match="0.11.4"):
            self._load(kind, data)

    @mark.parametrize("kind", ["network", "state", "specifications"])
    def test_data_of_earlier_format_version_are_refused(self, kind):
        """Files of 0.11.3 and earlier hold parameters that do not exist
        anymore, e.g. kA and zeta of a heat exchanger, and old names in the
        design and offdesign lists. They have to be migrated with 0.11.4."""
        data = deepcopy(self.data[kind])
        data["meta"]["format_version"] = FORMAT_VERSION - 1
        data["meta"]["tespy_version"] = "0.11.3"
        with raises(TESPyNetworkError, match="0.11.4"):
            self._load(kind, data)

    def test_status_in_meta(self):
        assert self.data["network"]["meta"]["status"] == 0
        assert self.data["state"]["meta"]["status"] == 0
        assert "status" not in self.data["specifications"]["meta"]

    def test_import_converged_export_seeds_starting_values(self):
        imported = Network.from_dict(deepcopy(self.data["network"]))
        for c in imported.conns["object"]:
            original = self.nw.get_conn(c.label)
            assert c.good_starting_values
            for key, variable in c.get_variables().items():
                assert variable.val0 == approx(original.get_attr(key).val)
            assert c.fluid.val0 == original.fluid.val
        imported.solve("design")
        imported.assert_convergence()
        assert imported.problem.iter <= self.nw.problem.iter

    @mark.parametrize("status", [2, 3, 99, None])
    def test_import_without_converged_export_regenerates(self, status):
        data = deepcopy(self.data["network"])
        if status is None:
            del data["meta"]["status"]
        else:
            data["meta"]["status"] = status
        imported = Network.from_dict(data)
        for c in imported.conns["object"]:
            assert not c.good_starting_values
            for variable in c.get_variables().values():
                assert np.isnan(variable.val0)

    def test_unknown_data_raises(self):
        with raises(TESPyNetworkError, match="do not look like"):
            self.nw.solve("offdesign", design_path={"foo": 1})

    @mark.parametrize("kind", ["network", "state", "specifications"])
    def test_newer_format_version_raises(self, kind):
        data = deepcopy(self.data[kind])
        data["meta"]["format_version"] = FORMAT_VERSION + 1
        with raises(TESPyNetworkError, match="Please update tespy"):
            self._load(kind, data)

    def test_subsystem_kind(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error", FutureWarning)
            Subsystem.from_network("sub", self.nw)
        with raises(TESPyNetworkError, match="Expected a subsystem"):
            Subsystem.from_dict(self.nw.export(), label="sub")


def _compressor_with_motor_network():
    nw = Network(iterinfo=False)
    so = Source("source")
    si = Sink("sink")
    cp = Compressor("compressor")
    motor = Motor("motor")
    grid = PowerSource("grid")
    c1 = Connection(so, "out1", cp, "in1", label="c1")
    c2 = Connection(cp, "out1", si, "in1", label="c2")
    e1 = PowerConnection(grid, "power", motor, "power_in", label="e1")
    e2 = PowerConnection(motor, "power_out", cp, "power", label="e2")
    nw.add_conns(c1, c2, e1, e2)
    c1.set_attr(fluid={"air": 1}, m=1, p=1e5, T=293.15)
    c2.set_attr(p=3e5)
    cp.set_attr(eta_s=0.8)
    motor.set_attr(eta=0.95)
    return nw


def test_init_path_seeds_power_connection_starting_values():
    nw = _compressor_with_motor_network()
    nw.solve("design")
    nw.assert_convergence()
    state = nw.save()

    fresh = _compressor_with_motor_network()
    fresh.solve("design", init_path=state, init_only=True)
    for label in ["e1", "e2"]:
        E_saved = state["Connection"]["PowerConnection"][label]["E"]
        E_start = fresh.get_conn(label).E.val_SI
        assert E_start == approx(E_saved)

    fresh = _compressor_with_motor_network()
    fresh.solve("design", init_path=state)
    fresh.assert_convergence()
    assert fresh.get_conn("e1").E.val_SI == approx(nw.get_conn("e1").E.val_SI)


def test_results_composition_columns_match_connection_values():
    nw = Network(iterinfo=False)
    nw.units.set_defaults(pressure="bar", temperature="degC")

    air = Source("air")
    fuel = Source("fuel")
    merge = Merge("merge")
    sink = Sink("sink")

    c1 = Connection(air, "out1", merge, "in1", label="1")
    c2 = Connection(fuel, "out1", merge, "in2", label="2")
    c3 = Connection(merge, "out1", sink, "in1", label="3")
    nw.add_conns(c1, c2, c3)

    # with 5 to 7 fluids a set and its copy iterate in different orders
    c1.set_attr(
        fluid={"N2": 0.7551, "O2": 0.2314, "Ar": 0.0129, "CO2": 0.0006},
        m=10, T=25, p=1
    )
    c2.set_attr(fluid={"CH4": 0.95, "H2": 0.05}, m=1, T=25)
    nw.solve("design")
    nw.assert_convergence()

    fluids = ["Ar", "CH4", "CO2", "H2", "N2", "O2"]
    frame = nw.results["Connection"]
    columns = list(frame.columns)
    start = columns.index(fluids[0])
    assert columns[start:start + len(fluids)] == fluids

    for conn in [c1, c2, c3]:
        for fluid in fluids:
            value = frame.loc[conn.label, fluid]
            msg = f"Column {fluid} of connection {conn.label} is wrong."
            if fluid in conn.fluid.val:
                assert value == approx(conn.fluid.val[fluid]), msg
            else:
                assert np.isnan(value), msg
