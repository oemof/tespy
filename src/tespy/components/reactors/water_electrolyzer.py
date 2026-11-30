# -*- coding: utf-8

"""Module of class WaterElectrolyzer.


This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tespy/components/reactors/water_electrolyzer.py

SPDX-License-Identifier: MIT
"""

from tespy.components.component import Component
from tespy.components.component import component_registry
from tespy.tools import logger
from tespy.tools.data_containers import CharacteristicEquation
from tespy.tools.data_containers import ComponentParameter
from tespy.tools.data_containers import MandatoryConstraint
from tespy.tools.fluid_properties import h_mix_pT
from tespy.tools.helpers import _numeric_deriv
from tespy.tools.helpers import fluidalias_in_list


@component_registry
class WaterElectrolyzer(Component):
    r"""
    The water electrolyzer produces hydrogen and oxygen from water and power.

    .. image:: /api/_images/components/WaterElectrolyzer.svg
       :alt: flowsheet of the waterelectrolyzer
       :align: center
       :class: only-light

    .. image:: /api/_images/components/WaterElectrolyzer_darkmode.svg
       :alt: flowsheet of the waterelectrolyzer
       :align: center
       :class: only-dark

    Ports
    -----

    - Fluid inlets: in1 (cooling water), in2 (feed water)
    - Fluid outlets: out1 (cooling water), out2 (oxygen), out3 (hydrogen)
    - Power inlets: power

    Mandatory Equations
    -------------------

    - equations for oxygen and hydrogen mass flow relation: :py:meth:`reactor_mass_flow_func <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.reactor_mass_flow_func>`
    - cooling fluid mass flow equality equation: :py:meth:`cooling_mass_flow_structure_matrix <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.cooling_mass_flow_structure_matrix>`
    - cooling fluid composition equality equation: :py:meth:`cooling_fluid_structure_matrix <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.cooling_fluid_structure_matrix>`
    - energy balance equation of the reactor: :py:meth:`energy_balance_func <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.energy_balance_func>`
    - reactor pressure equality equations: :py:meth:`reactor_pressure_structure_matrix <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.reactor_pressure_structure_matrix>`
    - equation for same temperature of product gases: :py:meth:`gas_temperature_func <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.gas_temperature_func>`

    When a power or heat connector is attached:

    - energy_connector_balance: :py:meth:`energy_connector_balance_func <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.energy_connector_balance_func>`

    Parameters
    ----------

    char_warnings : bool
        Ignore warnings on default characteristics usage for this component.

    design : list
        List containing design parameters (stated as String).

    design_path : str
        Path to the components design case.

    dp : float, dict
        Cooling inlet to outlet absolute pressure change. Quantity:
        :code:`pressure_difference`.
        Equation: :py:meth:`dp_structure_matrix <tespy.components.component.Component.dp_structure_matrix>`.

    e : float, dict, :code:`"var"`
        Equation for specified specific energy consumption of the electrolyzer.
        Quantity: :code:`specific_energy`. Can be set as a system variable by
        passing :code:`"var"` as its value.
        Equation: :py:meth:`specific_energy_func <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.specific_energy_func>`.

    eta : float, dict
        Efficiency of the electrolyzer. Quantity: :code:`efficiency`.
        Equation: :py:meth:`eta_func <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.eta_func>`.

    eta_char : tespy.tools.characteristics.CharLine, dict
        Efficiency lookup table for offdesign.
        Equation: :py:meth:`eta_char_func <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.eta_char_func>`.

    label : str
        The label of the component.

    local_design : bool
        Treat this component in design mode in an offdesign calculation.

    local_offdesign : bool
        Treat this component in offdesign mode in a design calculation.

    offdesign : list
        List containing offdesign parameters (stated as String).

    P : float, dict, :code:`"var"`
        Power consumption of the electrolyzer. Quantity: :code:`power`. Can be
        set as a system variable by passing :code:`"var"` as its value.

    pr : float, dict
        Cooling port outlet to inlet pressure ratio. Quantity: :code:`ratio`.
        Equation: :py:meth:`pr_structure_matrix <tespy.components.component.Component.pr_structure_matrix>`.

    printout : bool
        Include this component in the network's results printout.

    Q : float, dict
        Heat output of the cooling port. Quantity: :code:`heat`.
        Equation: :py:meth:`heat_func <tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.heat_func>`.

    zeta_d4 : float, dict
        Cooling port geometry-independent friction coefficient zeta/D^4 for
        pressure loss calculation.
        Equation: :py:meth:`zeta_d4_func <tespy.components.component.Component.zeta_d4_func>`.

    Notes
    -----

    .. note::

        Other than usual components, the water electrolyzer has the fluid
        composition built into its equations for the feed water inlet and the
        hydrogen and oxygen outlet. Thus, the user must not specify the fluid
        composition at these connections!

    Example
    -------
    Create a water electrolyzer and compress the hydrogen, e.g. for a hydrogen
    storage.

    >>> from tespy.components import (Sink, Source, Compressor,
    ... WaterElectrolyzer)
    >>> from tespy.connections import Connection
    >>> from tespy.networks import Network
    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(**{
    ...     "pressure": "bar", "pressure_difference": "bar",
    ...     "temperature": "degC", "volumetric_flow": "l/s"
    ... })
    >>> fw = Source('feed water')
    >>> oxy = Sink('oxygen sink')
    >>> hydro = Sink('hydrogen sink')
    >>> cw_cold = Source('cooling water source')
    >>> cw_hot = Sink('cooling water sink')
    >>> comp = Compressor('compressor', eta_s=0.9)
    >>> el = WaterElectrolyzer('electrolyzer')

    The electrolyzer should produce 100 l/s of hydrogen at an operating
    pressure of 10 bars and an outlet temperature of 50 °C. The fluid
    composition needs to be specified for the cooling liquid only. The storage
    pressure is 25 bars. The electrolysis efficiency is at 80 % and the
    compressor isentropic efficiency at 85 %. After designing the plant the
    offdesign electrolysis efficiency is predicted by the characteristic line.
    The default characteristic line can be found here:
    :ref:`tespy.data <data_label>`.

    >>> fw_el = Connection(fw, 'out1', el, 'in2')
    >>> el_o = Connection(el, 'out2', oxy, 'in1')
    >>> el_cmp = Connection(el, 'out3', comp, 'in1')
    >>> cmp_h = Connection(comp, 'out1', hydro, 'in1')
    >>> cw_el = Connection(cw_cold, 'out1', el, 'in1')
    >>> el_cw = Connection(el, 'out1', cw_hot, 'in1')
    >>> nw.add_conns(fw_el, el_o, el_cmp, cmp_h, cw_el, el_cw)
    >>> fw_el.set_attr(p=10, T=15)
    >>> cw_el.set_attr(p=5, T=15, fluid={'H2O': 1})
    >>> el_cw.set_attr(T=45)
    >>> cmp_h.set_attr(p=25)
    >>> el_cmp.set_attr(v=100, T=50)
    >>> el.set_attr(eta=0.8, pr=0.99, design=['eta', 'pr'],
    ... offdesign=['eta_char', 'zeta_d4'])
    >>> comp.set_attr(eta_s=0.85)
    >>> nw.solve('design')
    >>> design_state = nw.save()
    >>> round(el.e0 / el.P.val * el_cmp.m.val_SI, 1)
    0.8
    >>> P_design = el.P.val
    >>> round(P_design / 1e6, 1)
    13.2
    >>> nw.solve('offdesign', design_path=design_state)
    >>> round(el.eta.val, 1)
    0.8
    >>> el_cmp.set_attr(v=None)
    >>> el.set_attr(P=P_design * 0.2)
    >>> nw.solve('offdesign', design_path=design_state)
    >>> round(el.eta.val, 2)
    0.84
    """

    def _calc_Q(self):
        return -self.inl[0].m.val_SI * (self.outl[0].h.val_SI - self.inl[0].h.val_SI)

    def _calc_e(self):
        return self.P.val_SI / self.outl[2].m.val_SI

    _is_wrapper_branch_source = True

    def _calc_eta(self):
        return self.e0 / self.e.val_SI

    def _initial_affine_edges(self):
        # only the cooling loop in1 -> out1 allows a guess
        return [
            (self.inl[0].p, self.outl[0].p, 1.0, 0.0),
            (self.inl[0].h, self.outl[0].h, 1.0, 0.0),
        ]

    def initial_state(self, port):
        if port in ('in1', 'out1', 'in2'):
            return {"phase": "liquid"}
        return {"phase": "gas", "T": 323.15}

    def get_parameters(self):
        return {
            'P': ComponentParameter(
                min_val=0, quantity="power", _allows_var=True,
                description="power consumption of the electrolyzer"
            ),
            'Q': ComponentParameter(
                max_val=0, num_eq_sets=1,
                func=self.heat_func,
                dependents=self.heat_dependents,
                infer_composition=False,
                quantity="heat",
                description="heat output of the cooling port",
                calc=self._calc_Q
            ),
            'pr': ComponentParameter(
                max_val=1, num_eq_sets=1,
                structure_matrix=self.pr_structure_matrix,
                func_params={'pr': 'pr'},
                quantity="ratio",
                description="cooling port outlet to inlet pressure ratio",
                calc=self._calc_pr
            ),
            'dp': ComponentParameter(
                min_val=0,
                structure_matrix=self.dp_structure_matrix,
                num_eq_sets=1,
                func_params={"inconn": 0, "outconn": 0, "dp": "dp"},
                quantity="pressure_difference",
                description="cooling inlet to outlet absolute pressure change",
                calc=self._calc_dp
            ),
            'zeta_d4': ComponentParameter(
                min_val=0,
                num_eq_sets=1,
                dependents=self.zeta_d4_dependents,
                func=self.zeta_d4_func,
                func_params={'zeta': 'zeta_d4'},
                description="cooling port geometry-independent friction coefficient zeta/D^4 for pressure loss calculation",
                calc=self._calc_zeta_d4
            ),
            'e': ComponentParameter(
                min_val=0, num_eq_sets=1,
                func=self.specific_energy_func,
                dependents=self.specific_energy_dependents,
                quantity="specific_energy",
                _allows_var=True,
                description="equation for specified specific energy consumption of the electrolyzer",
                calc=self._calc_e
            ),
            'eta': ComponentParameter(
                min_val=0, max_val=1, num_eq_sets=1,
                func=self.eta_func,
                dependents=self.eta_dependents,
                quantity="efficiency",
                description="efficiency of the electrolyzer",
                calc=self._calc_eta, calc_deps=['e']
            ),
            'eta_char': CharacteristicEquation(
                deriv=self.eta_char_deriv,
                func=self.eta_char_func,
                dependents=self.eta_char_dependents,
                num_eq_sets=1,
                param='m_out',
                char_params={'type': 'rel', 'outconn': 2},
                description="efficiency lookup table for offdesign"
            ),
        }

    def get_mandatory_constraints(self):
        constraints = {
            'mass_flow_constraints': MandatoryConstraint(**{
                'func': self.reactor_mass_flow_func,
                'dependents': self.reactor_mass_flow_dependents,
                'num_eq_sets': 2,
                "description": "equations for oxygen and hydrogen mass flow relation"
            }),
            'cooling_mass_flow_constraints': MandatoryConstraint(**{
                'structure_matrix': self.cooling_mass_flow_structure_matrix,
                'num_eq_sets': 1,
                "description": "cooling fluid mass flow equality equation"
            }),
            'cooling_fluid_constraints': MandatoryConstraint(**{
                'structure_matrix': self.cooling_fluid_structure_matrix,
                'num_eq_sets': 1,
                "description": "cooling fluid composition equality equation"
            }),
            'energy_balance_constraints': MandatoryConstraint(**{
                'func': self.energy_balance_func,
                'deriv': self.energy_balance_deriv,
                'dependents': self.energy_balance_dependents,
                'num_eq_sets': 1,
                "description": "energy balance equation of the reactor"
            }),
            'reactor_pressure_constraints': MandatoryConstraint(**{
                'structure_matrix': self.reactor_pressure_structure_matrix,
                'num_eq_sets': 2,
                "description": "reactor pressure equality equations"
            }),
            'gas_temperature_constraints': MandatoryConstraint(**{
                'func': self.gas_temperature_func,
                'dependents': self.gas_temperature_dependents,
                'num_eq_sets': 1,
                "description": "equation for same temperature of product gases"
            })
        }
        if len(self.power_inl) > 0:
            constraints["energy_connector_balance"] = MandatoryConstraint(**{
                "func": self.energy_connector_balance_func,
                "dependents": self.energy_connector_dependents,
                "num_eq_sets": 1
            })

        return constraints

    @staticmethod
    def get_bypass_constraints():
        return {}

    @staticmethod
    def inlets():
        return ['in1', 'in2']

    @staticmethod
    def outlets():
        return ['out1', 'out2', 'out3']

    @staticmethod
    def port_descriptions():
        return {
            "in1": "cooling water",
            "in2": "feed water",
            "out1": "cooling water",
            "out2": "oxygen",
            "out3": "hydrogen",
        }

    @staticmethod
    def powerinlets():
        return ["power"]

    def _add_missing_fluids(self, connections):
        for c, fluid in [
            (self.inl[1], "H2O"),
            (self.outl[1], "O2"),
            (self.outl[2], "H2"),
        ]:
            if c in connections:
                present = {f for conn in connections for f in conn.fluid.val}
                if fluidalias_in_list(fluid, present):
                    return []
                return [fluid]
        return super()._add_missing_fluids(connections)

    def get_variables(self):
        if not self.P.is_set:
            self.set_attr(P='var')
            msg = (
                f'The power input of water electrolyzers ({self.label}) must '
                'either be a set value or part of the system variables. Since '
                'it has not been set to a fixed value it will be added to the '
                'system\'s variables.'
            )
            logger.info(msg, extra=logger.log_objects(self))
        return super().get_variables()

    def _preprocess(self, num_nw_vars):
        self.o2 = next(iter(fluidalias_in_list("O2", self.outl[1].fluid.val)))
        self.h2 = next(iter(fluidalias_in_list("H2", self.outl[2].fluid.val)))
        self.h2o = next(iter(fluidalias_in_list("H2O", self.inl[1].fluid.val)))

        self.e0 = self.calc_e0()

        T_ref = 298.15
        p_ref = 1e5

        # equations to set a reference point for each h2o, h2 and o2
        self.h_refh2o = h_mix_pT(p_ref, T_ref, self.inl[1].fluid_data, self.inl[1].mixing_rule)
        self.h_refo2 = h_mix_pT(p_ref, T_ref, self.outl[1].fluid_data, self.outl[1].mixing_rule)
        self.h_refh2 = h_mix_pT(p_ref, T_ref, self.outl[2].fluid_data, self.outl[2].mixing_rule)

        super()._preprocess(num_nw_vars)

    def calc_e0(self):
        r"""
        Calculate the minimum specific energy required for electrolysis.

        Returns
        -------
        float
            Minimum specific energy.

            .. math::
                e0 = -\frac{\sum_i {\Delta H_f^0}_i -
                \sum_j {\Delta H_f^0}_j }
                {M_{H_2}}\\
                \forall i \in \text{reation products},\\
                \forall j \in \text{reation educts},\\
                \Delta H_f^0: \text{molar formation enthalpy}
        """
        hf = {}
        hf['H2O'] = -286000
        hf['H2'] = 0
        hf['O2'] = 0
        M = self.outl[2].fluid.wrapper[self.h2]._molar_mass
        e0 = -(2 * hf['H2O'] - 2 * hf['H2'] - hf['O2']) / (2 * M)

        return e0

    def energy_connector_balance_func(self):
        r"""
        (optional) energy balance equation connecting the power connector to
        the component's power

        Returns
        -------
        residual : float
            Residual value of equation

            .. math::

                0=\dot E - P
        """
        return self.power_inl[0].E.val_SI - self.P.val_SI

    def energy_connector_dependents(self):
        return [self.power_inl[0].E, self.P]

    def gas_temperature_func(self):
        r"""
        Equation for temperature equality of product gases.

        Returns
        -------
        residual : float
            Residual value of equation.

            .. math::

                0 = T_\text{out,2} - T_\text{out,3}
        """
        return self.outl[1].calc_T() -  self.outl[2].calc_T()

    def gas_temperature_dependents(self):
        return [
            self.outl[1].p,
            self.outl[1].h,
            self.outl[2].p,
            self.outl[2].h,
        ]

    def eta_func(self):
        r"""
        Equation for electrolysis efficiency.

        Returns
        -------
        residual : float
            Residual value of equation.

            .. math::

                0 = P \cdot \eta - \dot{m}_{H_2,out,3} \cdot e_0
        """
        return self.P.val_SI * self.eta.val_SI - self.outl[2].m.val_SI * self.e0

    def eta_dependents(self):
        return [self.outl[2].m, self.P]

    def heat_func(self):
        r"""
        Equation for heat output.

        Returns
        -------
        residual : float
            Residual value of equation.

            .. math::

                0 = \dot{Q}-\dot{m}_{in,1}\cdot \left(h_{in,1}-h_{out,1}\right)
        """
        return self.Q.val_SI - self._calc_Q()

    def heat_dependents(self):
        return [self.inl[0].m, self.inl[0].h, self.outl[0].h]

    def specific_energy_func(self):
        r"""
        Equation for specific energy consumption.

        Returns
        -------
        residual : float
            Residual value of equation.

            .. math::

                0 = P - \dot{m}_{H_2,out3} \cdot e
        """
        return self.P.val_SI - self.outl[2].m.val_SI * self.e.val_SI

    def specific_energy_dependents(self):
        return [self.outl[2].m, self.P, self.e]

    def energy_balance_func(self):
        r"""
        Calculate the residual in energy balance.

        Returns
        -------
        residual : float
            Residual value of energy balance equation.

            .. math::

                \begin{split}
                0=&P + \dot{m}_\text{in,2}\cdot\left(h_\text{in,2}-
                h_\text{in,2,ref}\right)\\
                &-\dot{m}_\text{in,1}\cdot\left( h_\text{out,1} -
                h_\text{in,1} \right)\\
                & -\dot{m}_\text{out,2} \cdot \left( h_\text{out,2} -
                h_\text{out,2,ref} \right)\\
                & +\dot{m}_\text{out,3} \cdot \left( h_\text{out,3} -
                h_\text{out,3,ref} + e_0\right)\\
                \end{split}

            - Reference temperature: 298.15 K.
            - Reference pressure: 1 bar.
        """
        return self.P.val_SI - self.calc_P()

    def energy_balance_deriv(self, increment_filter, k, dependents=None):
        r"""
        Partial derivatives for reactor energy balance.

        Parameters
        ----------
        increment_filter : ndarray
            Matrix for filtering non-changing variables.

        k : int
            Position of derivatives in Jacobian matrix (k-th equation).
        """
        # derivatives cooling water inlet
        i = self.inl[0]
        if i.m.is_var:
            self.jacobian[k, i.m.J_col] = i.h.val_SI - self.outl[0].h.val_SI
        if i.h.is_var:
            self.jacobian[k, i.h.J_col] = i.m.val_SI

        # derivatives feed water inlet
        i = self.inl[1]
        if i.m.is_var:
            self.jacobian[k, i.m.J_col] = i.h.val_SI - self.h_refh2o
        if i.h.is_var:
            self.jacobian[k, i.h.J_col] = i.m.val_SI

        # derivative cooling water outlet
        o = self.outl[0]
        if o.h.is_var:
            self.jacobian[k, o.h.J_col] = -self.inl[0].m.val_SI

        # derivatives oxygen outlet
        o = self.outl[1]
        if o.m.is_var:
            self.jacobian[k, o.m.J_col] = -(o.h.val_SI - self.h_refo2)
        if o.h.is_var:
            self.jacobian[k, o.h.J_col] = -o.m.val_SI

        # derivatives hydrogen outlet
        o = self.outl[2]
        if o.m.is_var:
            self.jacobian[k, o.m.J_col] = -(o.h.val_SI - self.h_refh2 + self.e0)
        if o.h.is_var:
            self.jacobian[k, o.h.J_col] = -o.m.val_SI

        # derivatives for variable P
        if self.P.is_var:
            self.jacobian[k, self.P.J_col] = 1

    def energy_balance_dependents(self):
        return [
            [var for c in self.inl + self.outl for var in [c.m, c.h]] + [self.P]
        ]

    def eta_char_func(self):
        r"""
        Equation for given efficiency characteristic of a water electrolyzer.

        Returns
        -------
        residual : float
            Residual value of equation.

            .. math::

                0 = P - \dot{m}_{H_2,out,3} \cdot \frac{e_0}{\eta_{design}\cdot
                f\left(expr \right)}
        """
        p = self.eta_char.param
        expr = self.get_char_expr(p, **self.eta_char.char_params)
        if not expr:
            msg = (
                'Please choose a valid parameter, you want to link the '
                f'efficiency to at component {self.label}.'
            )
            logger.error(msg, extra=logger.log_objects(self))
            raise ValueError(msg)

        return (
            self.P.val_SI - self.outl[2].m.val_SI * self.e0 /
            (self.eta.design * self.eta_char.evaluate(expr))
        )

    def eta_char_deriv(self, increment_filter, k, dependents=None):
        r"""
        Partial derivatives electrolysis efficiency characteristic.

        Parameters
        ----------
        increment_filter : ndarray
            Matrix for filtering non-changing variables.

        k : int
            Position of derivatives in Jacobian matrix (k-th equation).
        """
        o = self.outl[2]
        if o.m.is_var:
            self._partial_derivative(o.m, k, self.eta_char_func, increment_filter)

        if self.P.is_var:
            self.jacobian[k, self.P.J_col] = 1

    def eta_char_dependents(self):
        return [self.outl[2].m, self.P]

    def reactor_mass_flow_func(self):
        r"""
        Equations for mass conservation.

        Returns
        -------
        residual : list
            Residual values of equation.

            .. math::

                O_2 = \frac{M_{O_2}}{M_{O_2} + 2 \cdot M_{H_2}}\\
                0 =\dot{m}_\text{in,1}-\dot{m}_\text{out,1}\\
                0=O_2\cdot\dot{m}_\text{H_{2}O,in,2}-
                \dot{m}_\text{O_2,out,2}\\
                0 = \left(1 - O_2\right) \cdot \dot{m}_\text{H_{2}O,in,2} -
                \dot{m}_\text{H_2,out,3}
        """
        # calculate the ratio of o2 in water
        M_o2 = self.outl[1].fluid.wrapper[self.o2]._molar_mass
        M_h2 = self.outl[2].fluid.wrapper[self.h2]._molar_mass

        o2 = M_o2 / (M_o2 + 2 * M_h2)
        # equations for mass flow balance electrolyzer
        residual = []
        residual += [o2 * self.inl[1].m.val_SI - self.outl[1].m.val_SI]
        residual += [(1 - o2) * self.inl[1].m.val_SI - self.outl[2].m.val_SI]
        return residual

    def reactor_mass_flow_deriv(self, increment_filter, k, dependents=None):
        r"""
        Calculate the partial derivatives for all mass flow balance equations.

        Returns
        -------
        deriv : ndarray
            Matrix with partial derivatives for the mass flow equations.
        """
        M_o2 = self.outl[1].fluid.wrapper[self.o2]._molar_mass
        M_h2 = self.outl[2].fluid.wrapper[self.h2]._molar_mass

        o2 = M_o2 / (M_o2 + 2 * M_h2)

        # oxygen output to water input
        if self.inl[1].m.is_var:
            self.jacobian[k, self.inl[1].m.J_col] = o2
        if self.outl[1].m.is_var:
            self.jacobian[k, self.outl[1].m.J_col] = -1
        k += 1

        # hydrogen output to water input
        if self.inl[1].m.is_var:
            self.jacobian[k, self.inl[1].m.J_col] = (1 - o2)
        if self.outl[2].m.is_var:
            self.jacobian[k, self.outl[2].m.J_col] = -1

    def reactor_mass_flow_dependents(self):
        return [
            [self.inl[1].m, self.outl[1].m],
            [self.inl[1].m, self.outl[2].m]
        ]

    def cooling_mass_flow_structure_matrix(self, k):
        self._structure_matrix[k, self.inl[0].m.sm_col] = 1
        self._structure_matrix[k, self.outl[0].m.sm_col] = -1

    def cooling_fluid_structure_matrix(self, k):
        self._structure_matrix[k, self.inl[0].fluid.sm_col] = 1
        self._structure_matrix[k, self.outl[0].fluid.sm_col] = -1

    def reactor_pressure_structure_matrix(self, k):
        r"""
        Structure matrix representing the equations for reactor pressure
        balance.

        .. math::

            0 = p_\text{in,2} - p_\text{out,2}\\
            0 = p_\text{in,3} - p_\text{out,2}
        """
        self._structure_matrix[k, self.inl[1].p.sm_col] = 1
        self._structure_matrix[k, self.outl[1].p.sm_col] = -1

        self._structure_matrix[k + 1, self.inl[1].p.sm_col] = 1
        self._structure_matrix[k + 1, self.outl[2].p.sm_col] = -1

    def calc_P(self):
        r"""
        Calculate water electrolyzer power input.

        Returns
        -------
        P : float
            Value of power input.

            .. math::

                \begin{split}
                P = & -\dot{m}_{in,2} \cdot \left( h_{in,2} - h_{in,2,ref}
                \right)\\
                & + \dot{m}_{in,1} \cdot \left( h_{out,1} - h_{in,1} \right)\\
                & + \dot{m}_{out,2} \cdot \left( h_{out,2} - h_{out,2,ref}
                \right)\\
                & - \dot{m}_{out,3} \cdot \left( h_{out,3} - h_{out,3,ref}
                + e_0\right)\\
                \end{split}

        Note
        ----
        The temperature for the reference state is set to 25 °C, thus
        the feed water must be liquid as proposed in the calculation of
        the minimum specific energy consumption for electrolysis:
        :py:meth:`tespy.components.reactors.water_electrolyzer.WaterElectrolyzer.calc_e0`.
        The part of the equation regarding the cooling water is implemented
        with negative sign as the energy for cooling is extracted from the
        reactor.

        - Reference temperature: 298.15 K.
        - Reference pressure: 1 bar.
        """
        val = (
            -self.inl[1].m.val_SI * (self.inl[1].h.val_SI - self.h_refh2o)
            + self.inl[0].m.val_SI * (self.outl[0].h.val_SI - self.inl[0].h.val_SI)
            + self.outl[1].m.val_SI * (self.outl[1].h.val_SI - self.h_refo2)
            + self.outl[2].m.val_SI * (self.outl[2].h.val_SI - self.h_refh2 + self.e0)
        )
        return val

    def start_fluid_wrapper_branch(self):
        branches = {}
        for outconn in self.outl[1:]:
            branch = {
                "connections": [outconn],
                "components": [self]
            }
            outconn.target.propagate_wrapper_to_target(branch)
            branches.update({outconn.label: branch})

        return branches

    def propagate_wrapper_to_target(self, branch):
        inconn = branch["connections"][-1]
        if inconn == self.inl[0]:
            conn_idx = self.inl.index(inconn)
            outconn = self.outl[conn_idx]

            branch["connections"] += [outconn]
            branch["components"] += [self]

            outconn.target.propagate_wrapper_to_target(branch)
        else:
            branch["components"] += [self]
            return

    def initialise_source(self, c, key):
        r"""
        Return a generic pressure starting value at the outlet.

        Only consulted as the last fallback tier when neither user
        values, propagation nor the temperature field anchors covered
        the pressure. Enthalpy starting values are generated by the
        automatic starting value machinery instead.

        Parameters
        ----------
        c : tespy.connections.connection.Connection
            Connection to perform initialisation on.

        key : str
            Fluid property to retrieve.

        Returns
        -------
        val : float
            Starting value for pressure in SI units, 0 for no information.
        """
        if key == 'p':
            return 5e5
        return 0

    def initialise_target(self, c, key):
        r"""
        Return a generic pressure starting value at the inlet.

        Only consulted as the last fallback tier when neither user
        values, propagation nor the temperature field anchors covered
        the pressure. Enthalpy starting values are generated by the
        automatic starting value machinery instead.

        Parameters
        ----------
        c : tespy.connections.connection.Connection
            Connection to perform initialisation on.

        key : str
            Fluid property to retrieve.

        Returns
        -------
        val : float
            Starting value for pressure in SI units, 0 for no information.
        """
        if key == 'p':
            return 5e5
        return 0
