# -*- coding: utf-8

"""Module of class WetCoolingTower.


This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tespy/components/heat_exchangers/wet_cooling_tower.py

SPDX-License-Identifier: MIT
"""

from CoolProp.CoolProp import HAPropsSI

from tespy.components.component import Component
from tespy.components.component import component_registry
from tespy.tools import logger
from tespy.tools.data_containers import ComponentParameter
from tespy.tools.data_containers import MandatoryConstraint
from tespy.tools.fluid_properties.mixtures import _get_fluid_alias
from tespy.tools.fluid_properties.mixtures import w_mix_fluid_data
from tespy.tools.fluid_properties.mixtures import w_mix_pT_humidair
from tespy.tools.helpers import TESPyNetworkError


@component_registry
class WetCoolingTower(Component):
    r"""
    Wet cooling tower with direct-contact evaporation into a humid air stream.

    Cooling water enters at :code:`in1` and leaves cooled at :code:`out1` on
    standard :class:`Connection <tespy.connections.connection.Connection>`
    objects, transferring sensible and latent heat together with evaporated
    water mass to an ambient humid air stream entering at :code:`in2` and
    leaving at :code:`out2` on
    :class:`HAConnection <tespy.connections.humidairconnection.HAConnection>`
    objects (where :code:`m` is the dry air mass flow).

    The air pressure is equal at inlet and outlet, while the cooling water
    outlet pressure is independent of the inlet pressure unless :code:`pr1` or
    :code:`dp1` is specified.

    Ports
    -----

    - Fluid inlets: in1 (cooling water inlet), in2 (humid air inlet)
    - Fluid outlets: out1 (cooling water outlet), out2 (humid air outlet)

    Mandatory Equations
    -------------------

    - dry air mass flow equality constraint: :py:meth:`air_structure_matrix <tespy.components.heat_exchangers.wet_cooling_tower.WetCoolingTower.air_structure_matrix>`
    - air pressure equality constraint: :py:meth:`air_structure_matrix <tespy.components.heat_exchangers.wet_cooling_tower.WetCoolingTower.air_structure_matrix>`
    - cooling water composition equality constraint: :py:meth:`water_fluid_structure_matrix <tespy.components.heat_exchangers.wet_cooling_tower.WetCoolingTower.water_fluid_structure_matrix>`
    - water balance constraint: :py:meth:`water_balance_func <tespy.components.heat_exchangers.wet_cooling_tower.WetCoolingTower.water_balance_func>`
    - energy balance constraint: :py:meth:`energy_balance_func <tespy.components.heat_exchangers.wet_cooling_tower.WetCoolingTower.energy_balance_func>`

    Parameters
    ----------

    char_warnings : bool
        Ignore warnings on default characteristics usage for this component.

    design : list
        List containing design parameters (stated as String).

    design_path : str
        Path to the components design case.

    dp1 : float, dict
        Cooling water side inlet to outlet absolute pressure change. Quantity:
        :code:`pressure_difference`.
        Equation: :py:meth:`dp_structure_matrix <tespy.components.component.Component.dp_structure_matrix>`.

    label : str
        The label of the component.

    local_design : bool
        Treat this component in design mode in an offdesign calculation.

    local_offdesign : bool
        Treat this component in offdesign mode in a design calculation.

    m_evap : float, dict
        Evaporated water mass flow. Quantity: :code:`mass_flow`.
        Equation: :py:meth:`evaporation_structure_matrix <tespy.components.heat_exchangers.wet_cooling_tower.WetCoolingTower.evaporation_structure_matrix>`.

    offdesign : list
        List containing offdesign parameters (stated as String).

    pr1 : float, dict
        Cooling water side outlet to inlet pressure ratio. Quantity:
        :code:`ratio`.
        Equation: :py:meth:`pr_structure_matrix <tespy.components.component.Component.pr_structure_matrix>`.

    printout : bool
        Include this component in the network's results printout.

    Q : float, dict
        Heat transferred from the cooling water to the air. Quantity:
        :code:`heat`.
        Equation: :py:meth:`energy_balance_water_func <tespy.components.heat_exchangers.wet_cooling_tower.WetCoolingTower.energy_balance_water_func>`.

    td_wb : float, dict
        Approach temperature difference between cooling water outlet and air
        inlet wet-bulb temperature. Quantity: :code:`temperature_difference`.
        Equation: :py:meth:`td_wb_func <tespy.components.heat_exchangers.wet_cooling_tower.WetCoolingTower.td_wb_func>`.

    Example
    -------
    Cool 100 kg/s of water from 35 degC down to 20 degC using ambient air at
    15 degC and 50 % relative humidity, leaving saturated at 28 degC.

    >>> from tespy.components import Sink, Source, WetCoolingTower
    >>> from tespy.connections import Connection, HAConnection
    >>> from tespy.networks import Network
    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(
    ...     pressure="bar", pressure_difference="bar", temperature="degC",
    ...     heat="MW"
    ... )
    >>> ct = WetCoolingTower("cooling tower")
    >>> cw_in = Connection(Source("water in"), "out1", ct, "in1", label="cw_in")
    >>> cw_out = Connection(ct, "out1", Sink("water out"), "in1", label="cw_out")
    >>> air_in = HAConnection(Source("air in"), "out1", ct, "in2", label="air_in")
    >>> air_out = HAConnection(ct, "out2", Sink("air out"), "in1", label="air_out")
    >>> nw.add_conns(cw_in, cw_out, air_in, air_out)
    >>> cw_in.set_attr(fluid={"water": 1}, m=100, p=2, T=35)
    >>> cw_out.set_attr(p=1.013, T=20)
    >>> air_in.set_attr(
    ...     p=1.013, T=15, r=0.5, fluid0={"air": 0.99, "water": 0.01},
    ...     fluid_balance=True
    ... )
    >>> air_out.set_attr(T=28, r=1, fluid_balance=True)
    >>> nw.solve("design")
    >>> round(ct.m_evap.val, 2)
    1.98
    >>> round(air_in.m.val, 1)
    104.8
    """

    @staticmethod
    def inlets():
        return ["in1", "in2"]

    @staticmethod
    def outlets():
        return ["out1", "out2"]

    @staticmethod
    def port_descriptions():
        return {
            "in1": "cooling water inlet",
            "in2": "humid air inlet",
            "out1": "cooling water outlet",
            "out2": "humid air outlet",
        }

    def _validate_connections(self):
        from tespy.connections.humidairconnection import HAConnection

        super()._validate_connections()
        for port, conn in (("in1", self.inl[0]), ("out1", self.outl[0])):
            if isinstance(conn, HAConnection):
                msg = (
                    f"Port '{port}' of component {self.label} is the cooling "
                    "water side and must not use an HAConnection."
                )
                logger.error(msg)
                raise TESPyNetworkError(msg)
        for port, conn in (("in2", self.inl[1]), ("out2", self.outl[1])):
            if not isinstance(conn, HAConnection):
                msg = (
                    f"Port '{port}' of component {self.label} requires an "
                    f"HAConnection, got {type(conn).__name__}."
                )
                logger.error(msg)
                raise TESPyNetworkError(msg)

    def get_parameters(self):
        return {
            "Q": ComponentParameter(
                max_val=0,
                num_eq_sets=1,
                func=self.energy_balance_water_func,
                dependents=self.energy_balance_water_dependents,
                infer_composition=False,
                quantity="heat",
                description="heat transferred from the cooling water to the air",
                calc=self._calc_Q,
            ),
            "m_evap": ComponentParameter(
                min_val=0,
                num_eq_sets=1,
                structure_matrix=self.evaporation_structure_matrix,
                quantity="mass_flow",
                description="evaporated water mass flow",
                calc=self._calc_m_evap,
            ),
            "pr1": ComponentParameter(
                min_val=1e-4,
                max_val=1,
                num_eq_sets=1,
                structure_matrix=self.pr_structure_matrix,
                func_params={"pr": "pr1", "inconn": 0, "outconn": 0},
                quantity="ratio",
                description="cooling water side outlet to inlet pressure ratio",
                calc=self._calc_pr,
            ),
            "dp1": ComponentParameter(
                min_val=0,
                max_val=1e15,
                num_eq_sets=1,
                structure_matrix=self.dp_structure_matrix,
                func_params={"dp": "dp1", "inconn": 0, "outconn": 0},
                quantity="pressure_difference",
                description="cooling water side inlet to outlet absolute pressure change",
                calc=self._calc_dp,
            ),
            "td_wb": ComponentParameter(
                min_val=0,
                num_eq_sets=1,
                func=self.td_wb_func,
                dependents=self.td_wb_dependents,
                quantity="temperature_difference",
                description=(
                    "approach temperature difference between cooling water "
                    "outlet and air inlet wet-bulb temperature"
                ),
                calc=self._calc_td_wb,
            ),
        }

    def get_mandatory_constraints(self):
        return {
            "air_mass_flow_constraints": MandatoryConstraint(
                structure_matrix=self.air_structure_matrix,
                num_eq_sets=1,
                func_params={"variable": "m"},
                description="dry air mass flow equality constraint",
            ),
            "air_pressure_constraints": MandatoryConstraint(
                structure_matrix=self.air_structure_matrix,
                num_eq_sets=1,
                func_params={"variable": "p"},
                description="air pressure equality constraint",
            ),
            "water_fluid_constraints": MandatoryConstraint(
                structure_matrix=self.water_fluid_structure_matrix,
                num_eq_sets=1,
                description="cooling water composition equality constraint",
            ),
            "water_balance_constraints": MandatoryConstraint(
                func=self.water_balance_func,
                dependents=self.water_balance_dependents,
                num_eq_sets=1,
                description="water balance constraint",
            ),
            "energy_balance_constraints": MandatoryConstraint(
                func=self.energy_balance_func,
                dependents=self.energy_balance_dependents,
                num_eq_sets=1,
                infer_composition=False,
                description="energy balance constraint",
            ),
        }

    def get_bypass_constraints(self):
        return {
            "mass_flow_constraints": MandatoryConstraint(
                structure_matrix=self.variable_equality_structure_matrix,
                num_eq_sets=self.num_i,
                func_params={"variable": "m"},
            ),
            "pressure_constraints": MandatoryConstraint(
                structure_matrix=self.variable_equality_structure_matrix,
                num_eq_sets=self.num_i,
                func_params={"variable": "p"},
            ),
            "enthalpy_constraints": MandatoryConstraint(
                structure_matrix=self.variable_equality_structure_matrix,
                num_eq_sets=self.num_i,
                func_params={"variable": "h"},
            ),
            "fluid_constraints": MandatoryConstraint(
                structure_matrix=self.variable_equality_structure_matrix,
                num_eq_sets=self.num_i,
                func_params={"variable": "fluid"},
            ),
        }

    def air_structure_matrix(self, k, variable):
        r"""
        Create linear equality between humid air inlet and outlet variables.

        .. math::

            \text{var}_\text{in,2} = \text{var}_\text{out,2}

        Parameters
        ----------
        k : int
            Equation number in system of equations.

        variable : str
            Connection variable name, e.g. :code:`"m"` or :code:`"p"`.
        """
        self._structure_matrix[k, self.inl[1].get_attr(variable).sm_col] = 1
        self._structure_matrix[k, self.outl[1].get_attr(variable).sm_col] = -1

    def water_fluid_structure_matrix(self, k):
        r"""
        Create linear equality for the cooling water fluid composition.

        .. math::

            x_{i,\text{in,1}} = x_{i,\text{out,1}}
        """
        self._structure_matrix[k, self.inl[0].fluid.sm_col] = 1
        self._structure_matrix[k, self.outl[0].fluid.sm_col] = -1

    def evaporation_structure_matrix(self, k):
        r"""
        Create linear relationship for the evaporated water mass flow.

        .. math::

            \dot{m}_\text{in,1} - \dot{m}_\text{out,1} = \dot{m}_\text{evap}
        """
        self._structure_matrix[k, self.inl[0].m.sm_col] = 1
        self._structure_matrix[k, self.outl[0].m.sm_col] = -1
        self._rhs[k] = self.m_evap.val_SI

    def water_balance_func(self):
        r"""
        Equation for the water mass balance across cooling water and humid air.

        .. math::

            0 = \dot{m}_\text{in,1} - \dot{m}_\text{out,1}
            - \dot{m}_\text{in,2} \cdot \left(w_\text{out,2} - w_\text{in,2}\right)
        """
        water_in, air_in = self.inl
        water_out, air_out = self.outl
        evaporated = air_in.m.val_SI * (
            w_mix_fluid_data(air_out.fluid_data)
            - w_mix_fluid_data(air_in.fluid_data)
        )
        return water_in.m.val_SI - water_out.m.val_SI - evaporated

    def water_balance_dependents(self):
        air_in, air_out = self.inl[1], self.outl[1]
        return {
            "scalars": [self.inl[0].m, self.outl[0].m, air_in.m],
            "vectors": [{
                c.fluid: (
                    _get_fluid_alias("water", c.fluid_data)
                    | _get_fluid_alias("air", c.fluid_data)
                ) & c.fluid.is_var
                for c in (air_in, air_out)
            }],
        }

    def energy_balance_func(self):
        r"""
        Equation for the overall adiabatic energy balance of both streams.

        .. math::

            0 = \dot{m}_\text{in,1} h_\text{in,1}
            + \dot{m}_\text{in,2} h_\text{in,2}
            - \dot{m}_\text{out,1} h_\text{out,1}
            - \dot{m}_\text{out,2} h_\text{out,2}
        """
        return (
            sum(i.m.val_SI * i.h.val_SI for i in self.inl)
            - sum(o.m.val_SI * o.h.val_SI for o in self.outl)
        )

    def energy_balance_dependents(self):
        return [var for c in self.inl + self.outl for var in (c.m, c.h)]

    def _calc_Q(self):
        return (
            self.outl[0].m.val_SI * self.outl[0].h.val_SI
            - self.inl[0].m.val_SI * self.inl[0].h.val_SI
        )

    def energy_balance_water_func(self):
        r"""
        Equation for the cooling water side enthalpy flow change.

        .. math::

            0 = \dot{m}_\text{out,1} h_\text{out,1}
            - \dot{m}_\text{in,1} h_\text{in,1} - \dot{Q}
        """
        return self._calc_Q() - self.Q.val_SI

    def energy_balance_water_dependents(self):
        return [
            self.inl[0].m,
            self.inl[0].h,
            self.outl[0].m,
            self.outl[0].h,
        ]

    def _calc_m_evap(self):
        return self.inl[0].m.val_SI - self.outl[0].m.val_SI

    def _calc_td_wb(self):
        air_in = self.inl[1]
        T_wb = HAPropsSI(
            "B", "P", air_in.p.val_SI, "T", air_in.T.val_SI, "W", air_in.w.val_SI
        )
        return self.outl[0].T.val_SI - T_wb

    def td_wb_func(self):
        r"""
        Equation for the cooling tower approach to the air inlet wet-bulb
        temperature.

        .. math::

            0 = \Delta T_\text{wb} - \left(T_\text{out,1} - T_\text{wb,in,2}\right)
        """
        water_out = self.outl[0]
        air_in = self.inl[1]
        T_air_in = air_in._T_for_evaluation()
        w_air_in = w_mix_pT_humidair(air_in.p.val_SI, T_air_in, air_in.fluid_data)
        T_wb = HAPropsSI("B", "P", air_in.p.val_SI, "T", T_air_in, "W", w_air_in)
        return self.td_wb.val_SI - (water_out.calc_T() - T_wb)

    def td_wb_dependents(self):
        water_out = self.outl[0]
        air_in = self.inl[1]
        vectors = {
            air_in.fluid: (
                _get_fluid_alias("water", air_in.fluid_data)
                | _get_fluid_alias("air", air_in.fluid_data)
            ) & air_in.fluid.is_var
        }
        if water_out.fluid.is_var:
            vectors[water_out.fluid] = water_out.fluid.is_var
        return {
            "scalars": [water_out.p, water_out.h, air_in.p, air_in.h],
            "vectors": [vectors],
        }

    def _initial_composition(self, outlet):
        if outlet is self.outl[1]:
            return dict(self.inl[1].fluid.val)
        return None

    def _initial_affine_edges(self):
        return [
            (self.inl[0].p, self.outl[0].p, 1.0, 0.0),
            (self.inl[1].p, self.outl[1].p, 1.0, 0.0),
            (self.inl[0].h, self.outl[0].h, 1.0, 0.0),
            (self.inl[1].h, self.outl[1].h, 1.0, 0.0),
        ]

    def _initial_temperature_edges(self):
        return [
            (self.inl[0], self.outl[0], 0.0, 0.1),
            (self.inl[1], self.outl[1], 0.0, 0.1),
        ]
