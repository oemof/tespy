# -*- coding: utf-8

"""Module of class Separator.


This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/components/nodes/separator.py

SPDX-License-Identifier: MIT
"""

from tespy.components.component import component_registry
from tespy.components.nodes.base import NodeBase
from tespy.tools import logger
from tespy.tools.data_containers import ConfigParameter
from tespy.tools.data_containers import MandatoryConstraint
from tespy.tools.helpers import TESPyComponentError


@component_registry
class Separator(NodeBase):
    r"""
    A separator separates fluid components from a mass flow.

    Ports
    -----

    - Fluid inlets: in1
    - Fluid outlets: out1, out2, ... (variable, count set by :code:`num_out`)

    Mandatory Equations
    -------------------

    - mass balance constraint: :py:meth:`mass_flow_func <tespy.components.nodes.base.NodeBase.mass_flow_func>`
    - fluid mass fraction balance constraints: :py:meth:`fluid_func <tespy.components.nodes.separator.Separator.fluid_func>`
    - equal temperature at all outlets constraints: :py:meth:`energy_balance_func <tespy.components.nodes.separator.Separator.energy_balance_func>`
    - pressure equality constraints: :py:meth:`pressure_structure_matrix <tespy.components.nodes.base.NodeBase.pressure_structure_matrix>`

    Parameters
    ----------

    char_warnings : bool
        Ignore warnings on default characteristics usage for this component.

    design : list
        List containing design parameters (stated as String).

    design_path : str
        Path to the components design case.

    label : str
        The label of the component.

    local_design : bool
        Treat this component in design mode in an offdesign calculation.

    local_offdesign : bool
        Treat this component in offdesign mode in a design calculation.

    num_out : int
        Number of outlets.

    offdesign : list
        List containing offdesign parameters (stated as String).

    printout : bool
        Include this component in the network's results printout.

    Notes
    -----

    .. note::

        Fluid separation requires power and cooling, equations have not been
        implemented, yet!

    Example
    -------
    The separator is used to split up a single mass flow into a specified
    number of different parts at identical pressure and temperature but
    different fluid composition. Fluids can be separated from each other.

    >>> from tespy.components import Sink, Source, Separator
    >>> from tespy.connections import Connection
    >>> from tespy.networks import Network
    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(**{
    ...     "pressure": "bar", "pressure_difference": "bar",
    ...     "temperature": "degC"
    ... })
    >>> so = Source('source')
    >>> si1 = Sink('sink1')
    >>> si2 = Sink('sink2')
    >>> s = Separator('separator', num_out=2)
    >>> inc = Connection(so, 'out1', s, 'in1')
    >>> outg1 = Connection(s, 'out1', si1, 'in1')
    >>> outg2 = Connection(s, 'out2', si2, 'in1')
    >>> nw.add_conns(inc, outg1, outg2)

    An Air (simplified) mass flow of 5 kg/s is split up into two mass flows.
    One mass flow of 1 kg/s containing 10 % oxygen and 90 % nitrogen leaves the
    separator. It is possible to calculate the fluid composition of the second
    mass flow. Specify starting values for the second mass flow fluid
    composition for calculation stability.

    >>> inc.set_attr(fluid={'O2': 0.23, 'N2': 0.77}, p=1, T=20, m=5)
    >>> outg1.set_attr(fluid={'O2': 0.1, 'N2': 0.9}, m=1)
    >>> outg2.set_attr(fluid0={'O2': 0.5, 'N2': 0.5})
    >>> nw.solve('design')
    >>> outg2.fluid.val['O2']
    0.2625

    In the same way, it is possible to specify one of the fluid components in
    the second mass flow instead of the first mass flow. The solver will find
    the mass flows matching the desired composition. 65 % of the mass flow
    will leave the separator at the second outlet the case of 30 % oxygen
    mass fraction for this outlet.

    >>> outg1.set_attr(m=None)
    >>> outg2.set_attr(fluid={'O2': 0.3})
    >>> nw.solve('design')
    >>> outg2.fluid.val['O2']
    0.3
    >>> round(outg2.m.val_SI / inc.m.val_SI, 2)
    0.65
    """

    @staticmethod
    def get_parameters():
        return {'num_out': ConfigParameter(dtype="int", description="number of outlets")}

    @classmethod
    def port_schema(cls):
        return {
            "inlets": {"type": "fixed", "ports": ["in1"]},
            "outlets": {"type": "variable", "parameter": "num_out", "pattern": "out{n}", "min": 2},
            "powerinlets": {"type": "fixed", "ports": []},
            "poweroutlets": {"type": "fixed", "ports": []},
            "heatinlets": {"type": "fixed", "ports": []},
            "heatoutlets": {"type": "fixed", "ports": []},
        }

    def _update_num_eq(self):
        conns = self.inl + self.outl
        variable_fluids = {fluid for c in conns for fluid in c.fluid.is_var}
        self._balance_fluids = sorted(variable_fluids | {
            fluid for c in conns
            for fluid, fraction in c.fluid.val.items() if fraction != 0
        })
        # with all compositions known the fluid balances add up to the mass
        # balance, which is redundant then
        self.constraints["mass_flow_constraints"].num_eq = int(
            len(variable_fluids) > 0
        )
        self.constraints["fluid_constraints"].num_eq = len(self._balance_fluids)

        # the balances only depend on the mass flows and the mass fractions
        # of the own connections: more balances than these unknowns is
        # over-determined, whatever the rest of the network looks like
        variables = {}
        for c in conns:
            for container in [c.m, c.fluid]:
                if container._reference_container is not None:
                    container = container._reference_container
                variables[id(container)] = container
        num_unknowns = sum(
            len(v.is_var) if isinstance(v.is_var, set) else int(v.is_var)
            for v in variables.values()
        )
        num_balances = (
            self.constraints["mass_flow_constraints"].num_eq
            + self.constraints["fluid_constraints"].num_eq
        )
        if num_balances > num_unknowns:
            msg = (
                "The mass flows and mass fractions specified at the "
                f"connections of the {self.__class__.__name__} {self.label} "
                f"leave {num_unknowns} unknowns for {num_balances} balance "
                f"equations. Remove {num_balances - num_unknowns} of these "
                "specifications, starting values can be passed with m0 and "
                "fluid0 instead."
            )
            logger.error(msg)
            raise TESPyComponentError(msg)

    def get_mandatory_constraints(self):
        return {
            'mass_flow_constraints': MandatoryConstraint(**{
                'num_eq_sets': 1,
                'func': self.mass_flow_func,
                'dependents': self.mass_flow_dependents,
                'description': 'mass balance constraint'
            }),
            'fluid_constraints': MandatoryConstraint(**{
                'num_eq_sets': 1,
                'func': self.fluid_func,
                'dependents': self.fluid_dependents,
                'description': 'fluid mass fraction balance constraints'
            }),
            'energy_balance_constraints': MandatoryConstraint(**{
                'num_eq_sets': self.num_o,
                'func': self.energy_balance_func,
                'dependents': self.energy_balance_dependents,
                'description': 'equal temperature at all outlets constraints'
            }),
            'pressure_constraints': MandatoryConstraint(**{
                'num_eq_sets': self.num_o,
                'structure_matrix': self.pressure_structure_matrix,
                'description': 'pressure equality constraints'
            })
        }

    @staticmethod
    def inlets():
        return ['in1']

    def outlets(self):
        if self.num_out.is_set:
            return [f'out{i + 1}' for i in range(self.num_out.val)]
        else:
            self.set_attr(num_out=2)
            return self.outlets()

    def fluid_func(self):
        r"""
        Calculate the vector of residual values for fluid balance equations.

        Returns
        -------
        residual : list
            Vector of residual values for component's fluid balance.

            .. math::

                0 = \dot{m}_{in} \cdot x_{fl,in} - \dot {m}_{out,j}
                \cdot x_{fl,out,j}\\
                \forall fl \in \text{balanced fluids,}
                \; \forall j \in \text{outlets}

            A balance is written for every fluid, which is present on at
            least one of the connections. If all compositions are known, the
            balances replace the mass balance, because it is their sum.
        """
        i = self.inl[0]
        residual = []
        for fluid in self._balance_fluids:
            res = i.fluid.val.get(fluid, 0) * i.m.val_SI
            for o in self.outl:
                res -= o.fluid.val.get(fluid, 0) * o.m.val_SI
            residual += [res]
        return residual

    def fluid_dependents(self):
        return {
            "scalars": [
                [
                    c.m for c in self.inl + self.outl
                    if f in c.fluid.is_var or c.fluid.val.get(f, 0) != 0
                ] for f in self._balance_fluids
            ],
            "vectors": [{
                c.fluid: {f} & c.fluid.is_var for c in self.inl + self.outl
            } for f in self._balance_fluids]
        }

    def energy_balance_func(self):
        r"""
        Calculate energy balance.

        Returns
        -------
        residual : list
            Residual value of energy balance.

            .. math::

                0 = T_{in} - T_{out,j}\\
                \forall j \in \text{outlets}
        """
        residual = []
        T_in = self.inl[0].calc_T()
        for o in self.outl:
            residual += [T_in - o.calc_T()]
        return residual

    def energy_balance_dependents(self):
        i = self.inl[0]
        return {
            "scalars": [[i.p, i.h, o.p, o.h] for o in self.outl],
            "vectors": [
                {i.fluid: i.fluid.is_var, o.fluid: o.fluid.is_var}
                for o in self.outl
            ]
        }
