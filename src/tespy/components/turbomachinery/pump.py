# -*- coding: utf-8

"""Module of class Pump.


This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/components/turbomachinery/pump.py

SPDX-License-Identifier: MIT
"""

import numpy as np

from tespy.components.component import component_registry
from tespy.components.turbomachinery.base import Turbomachine
from tespy.tools import logger
from tespy.tools.characteristics import CharMap
from tespy.tools.data_containers import CharacteristicData
from tespy.tools.data_containers import CharacteristicEquation
from tespy.tools.data_containers import ComponentParameter
from tespy.tools.data_containers import MandatoryConstraint
from tespy.tools.data_containers import ParameterGroup
from tespy.tools.fluid_properties import h_mix_pQ
from tespy.tools.fluid_properties import isentropic
from tespy.tools.fluid_properties import single_fluid
from tespy.tools.fluid_properties import v_mix_ph
from tespy.tools.global_vars import GRAVITY
from tespy.tools.helpers import _get_dependents


@component_registry
class Pump(Turbomachine):
    r"""
    Class for axial or radial pumps.

    .. image:: /api/_images/components/Pump.svg
       :alt: flowsheet of the pump
       :align: center
       :class: only-light

    .. image:: /api/_images/components/Pump_darkmode.svg
       :alt: flowsheet of the pump
       :align: center
       :class: only-dark

    Ports
    -----

    - Fluid inlets: in1
    - Fluid outlets: out1
    - Power inlets: power

    Mandatory Equations
    -------------------

    - mass flow equality constraint(s): :py:meth:`variable_equality_structure_matrix <tespy.components.component.Component.variable_equality_structure_matrix>`
    - fluid composition equality constraint(s): :py:meth:`variable_equality_structure_matrix <tespy.components.component.Component.variable_equality_structure_matrix>`

    When a power or heat connector is attached:

    - energy_connector_balance: :py:meth:`energy_connector_balance_func <tespy.components.turbomachinery.pump.Pump.energy_connector_balance_func>`

    Parameters
    ----------

    char_warnings : bool
        Ignore warnings on default characteristics usage for this component.

    design : list
        List containing design parameters (stated as String).

    design_path : str
        Path to the components design case.

    dp : float, dict
        Inlet to outlet absolute pressure change. Quantity:
        :code:`pressure_difference`.
        Equation: :py:meth:`dp_structure_matrix <tespy.components.component.Component.dp_structure_matrix>`.

    eta : float, dict
        Efficiency defined as specific incompressible flow work over increase of
        enthalpy. Quantity: :code:`efficiency`.
        Equation: :py:meth:`eta_func <tespy.components.turbomachinery.pump.Pump.eta_func>`.

    eta_flow_group : ParameterGroup
        Map function for efficiency over volumetric flow and frequency.
        Elements: :code:`eta_flow_map`, :code:`frequency`.
        Equation: :py:meth:`eta_flow_frequency_group_func <tespy.components.turbomachinery.pump.Pump.eta_flow_frequency_group_func>`.

    eta_flow_map : tespy.tools.characteristics.CharMap, dict
        2D lookup table for pump efficiency over volumetric flow and frequency.

    eta_s : float, dict
        Isentropic efficiency. Quantity: :code:`efficiency`.
        Equation: :py:meth:`eta_s_func <tespy.components.turbomachinery.pump.Pump.eta_s_func>`.

    eta_s_char : tespy.tools.characteristics.CharLine, dict
        Isentropic efficiency lookup table for offdesign.
        Equation: :py:meth:`eta_s_char_func <tespy.components.turbomachinery.pump.Pump.eta_s_char_func>`.

    flow_char : tespy.tools.characteristics.CharLine, dict
        Pressure rise over volumetric flow lookup table.
        Equation: :py:meth:`flow_char_func <tespy.components.turbomachinery.pump.Pump.flow_char_func>`.

    frequency : float, dict, :code:`"var"`
        Frequency of the pump. Quantity: :code:`frequency`. Can be set as a
        system variable by passing :code:`"var"` as its value.

    head : float, dict
        Hydraulic head of the pump. Quantity: :code:`length`.
        Equation: :py:meth:`hydraulic_head_func <tespy.components.turbomachinery.pump.Pump.hydraulic_head_func>`.

    head_flow_map : tespy.tools.characteristics.CharMap, dict
        2D lookup table for hydraulic head over volumetric flow and frequency.

    head_flow_map_group : ParameterGroup
        Map function for efficiency over volumetric flow and frequency.
        Elements: :code:`head_flow_map`, :code:`frequency`.
        Equation: :py:meth:`head_flow_frequency_group_func <tespy.components.turbomachinery.pump.Pump.head_flow_frequency_group_func>`.

    label : str
        The label of the component.

    local_design : bool
        Treat this component in design mode in an offdesign calculation.

    local_offdesign : bool
        Treat this component in offdesign mode in a design calculation.

    offdesign : list
        List containing offdesign parameters (stated as String).

    P : float, dict
        Power input/output of the component. Quantity: :code:`power`.
        Equation: :py:meth:`energy_balance_func <tespy.components.turbomachinery.base.Turbomachine.energy_balance_func>`.

    pr : float, dict
        Outlet to inlet pressure ratio. Quantity: :code:`ratio`.
        Equation: :py:meth:`pr_structure_matrix <tespy.components.component.Component.pr_structure_matrix>`.

    printout : bool
        Include this component in the network's results printout.

    Example
    -------
    Below you will find two separate examples. First, a simple pump using a
    pressure difference to volumetric flow characteristic in both design and
    offdesign mode. Second, a pump implementing a pump characteristic map for
    hydraulic head over flow at variable frequencies and a characteristic map
    for the efficiency over flow at variable frequencies.

    A pump with a known pump curve (difference pressure as function of
    volumetric flow) pumps 1,5 l/s of water in design conditions. E.g. for a
    given isentropic efficiency it is possible to calculate power consumption
    and pressure at the pump.

    >>> from tespy.components import Sink, Source, Pump
    >>> from tespy.connections import Connection
    >>> from tespy.networks import Network
    >>> from tespy.tools.characteristics import CharLine
    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(**{
    ...     "pressure": "bar", "pressure_difference": "bar",
    ...     "temperature": "degC", "volumetric_flow": "l/s", "enthalpy": "kJ/kg"
    ... })
    >>> si = Sink('sink')
    >>> so = Source('source')
    >>> pu = Pump('pump')
    >>> inc = Connection(so, 'out1', pu, 'in1')
    >>> outg = Connection(pu, 'out1', si, 'in1')
    >>> nw.add_conns(inc, outg)

    After that we calculate offdesign performance using the pump curve and a
    characteristic function for the pump efficiency. We can calculate the
    offdesign efficiency and the volumetric flow, if the difference pressure
    changed. The default characteristc lines are to be found in the
    :ref:`tespy.data <data_label>` module. Of course you are able to specify
    your own characteristcs, like done for the :code:`flow_char`. The data of
    the characteristic are in the units of the network, here l/s for the
    volumetric flow and bar for the pressure rise. More information on how to
    specify characteristic functions are given in the corresponding part of the
    online documentation.

    >>> v = np.array([0, 0.4, 0.8, 1.2, 1.6, 2])  # l/s
    >>> dp = np.array([15, 14, 12, 9, 5, 0])  # bar
    >>> char = CharLine(x=v, y=dp)
    >>> pu.set_attr(eta_s=0.8, flow_char={'char_func': char, 'is_set': True},
    ... design=['eta_s'], offdesign=['eta_s_char'])
    >>> inc.set_attr(fluid={'water': 1}, p=1, T=20, v=1.5, design=['v'])
    >>> nw.solve('design')
    >>> design_state = nw.save()
    >>> round(pu.pr.val, 0)
    7.0
    >>> round(outg.p.val - inc.p.val, 0)
    6.0
    >>> round(pu.P.val, 0)
    1125.0
    >>> outg.set_attr(p=12)
    >>> nw.solve('offdesign', design_path=design_state)
    >>> round(pu.eta_s.val, 2)
    0.71
    >>> round(inc.v.val, 1)
    0.9

    In the second example we model a pump with characteristic maps. These can
    be retrieved from manufacturers, for example, grundfos :cite:`grundfos`
    provides datatsheets for their pumps. To keep the example simple, the pump
    maps used below are kept very. To make use of the maps we need the
    following information:

    - A numpy array of frequency values
    - Per frequency value a numpy array for volumetric flow
    - Per frequency value a corresponding numpy array for hydraulic head and
      for efficiency

    We can use the following data in the example:

    >>> import numpy as np
    >>> from tespy.tools import CharMap
    >>> frequencies = np.array([1500, 1750, 2000, 2250]) / 60  # SI units!
    >>> flows = np.array([
    ...     [0.   , 0.715, 1.431],  # corresponds to 1500
    ...     [0.   , 1.141, 2.284],  # corresponds to 1750...
    ...     [0.   , 1.568, 3.137],
    ...     [0.   , 1.995, 3.772]
    ... ])

    .. attention::

        The map data are in SI units here, i.e. the frequency in 1/s, the
        volumetric flow in m³/s and the head in m. The network below uses 1/min
        for the frequency, so the units of the map data are declared when
        creating the maps. Without the declaration the data would be read in
        the units of the network.

    Then we need to have the respective hydraulic head and efficiency for each
    of those values.

    >>> head = np.array([
    ...     [ 3.229,  3.023,  1.786],
    ...     [ 8.239,  7.712,  4.559],
    ...     [15.554, 14.558,  8.602],
    ...     [20.   , 20.   , 12.431]
    ... ])

    >>> efficiency = np.array([
    ...     [0. , 0.45, 0.4 ],
    ...     [0. , 0.5 , 0.45],
    ...     [0. , 0.52, 0.5 ],
    ...     [0. , 0.5 , 0.45]
    ... ])

    We can create the maps next:

    >>> pump_H_map = CharMap(
    ...     x=frequencies,
    ...     y=flows,
    ...     z=head,
    ...     x_unit="1/s",
    ...     y_unit="m3/s",
    ...     z_unit="m"
    ... )
    >>> pump_eta_map = CharMap(
    ...     x=frequencies,
    ...     y=flows,
    ...     z=efficiency,
    ...     x_unit="1/s",
    ...     y_unit="m3/s"
    ... )

    Now we create the model and impose the maps

    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(**{
    ...     "pressure": "bar",
    ...     "pressure_difference": "bar",
    ...     "temperature": "degC",
    ...     "volumetric_flow": "m3/s",
    ...     "enthalpy": "kJ/kg",
    ...     "frequency": "1/min"
    ... })
    >>> si = Sink('sink')
    >>> so = Source('source')
    >>> pu = Pump('pump')
    >>> inc = Connection(so, 'out1', pu, 'in1')
    >>> outg = Connection(pu, 'out1', si, 'in1')
    >>> nw.add_conns(inc, outg)
    >>> pu.set_attr(
    ...     head_flow_map={'char_func': pump_H_map, 'is_set': True},
    ...     eta_flow_map={'char_func': pump_eta_map, 'is_set': True},
    ...     frequency=2000
    ... )

    We can impose the inlet volumetric flow, for example, an actual set point
    on the map.

    >>> inc.set_attr(fluid={'water': 1}, p=1, T=20, v=1.568)
    >>> nw.solve('design')
    >>> round(pu.head.val, 3)
    14.558

    The process can of course be inverted, e.g., find the volumetric flow
    corresponding to a specific pressure at the outlet.

    >>> inc.set_attr(v=None)
    >>> outg.set_attr(p=2.2)
    >>> nw.solve("design")
    >>> round(inc.v.val, 3)
    2.174

    .. attention::

        Be aware that if the pump runs outside of the characteristic map it can
        easily happen that derivatives become zero because the interpolation
        returns the same values independent of the variables. A good initial
        guess can (but does not necessarily) help. Instead, we can also
        re-create the characteristic maps, and this time provide the
        :code:`extrapolate` keyword. It will extrapolate beyond the component
        map and thus produce non-zero derivatives.
        TODO: Update this docs part, Jacobian is not a problem anymore but
        non-extrapolation leads to non-convergence.

    >>> outg.set_attr(p=1.2)
    >>> nw.solve("design", skip_fallbacks=True)
    >>> nw.status  # check status variable of the network, 2: non-convergence
    2

    >>> pump_H_map = CharMap(
    ...     x=frequencies,
    ...     y=flows,
    ...     z=head,
    ...     extrapolate=True,
    ...     x_unit="1/s",
    ...     y_unit="m3/s",
    ...     z_unit="m"
    ... )
    >>> pump_eta_map = CharMap(
    ...     x=frequencies,
    ...     y=flows,
    ...     z=efficiency,
    ...     extrapolate=True,
    ...     x_unit="1/s",
    ...     y_unit="m3/s"
    ... )
    >>> pu.set_attr(
    ...     head_flow_map={'char_func': pump_H_map, 'is_set': True},
    ...     eta_flow_map={'char_func': pump_eta_map, 'is_set': True},
    ...     frequency=2000
    ... )
    >>> nw.solve("design")

    The pump runs outside of the range of both maps now. This is logged as a
    warning after the calculation. As the maps extrapolate, the status of the
    calculation is not affected, a map without :code:`extrapolate` would set
    it to 1 instead.

    >>> nw.status == 0  # check if status is successful simulation
    True

    Finally, it is possible to make the frequency variable to match a certain
    volumetric flow and pressure increase:

    >>> inc.set_attr(v=1.5)
    >>> outg.set_attr(p=2)
    >>> pu.set_attr(frequency="var")
    >>> nw.solve("design")
    >>> nw.status == 0  # check if converged
    True
    >>> round(pu.frequency.val)
    1862
    """

    _initial_pr_guess = 10.0
    _initial_dh_fallback = 1e3

    def initial_state(self, port):
        if port in ('in1', 'out1'):
            return {"phase": "liquid"}
        return None

    def _initial_dh_guess(self):
        """Pump work from the volume flow: dh = v * dp / eta."""
        i, o = self.inl[0], self.outl[0]
        try:
            h_in = i.h.val_SI
            if np.isnan(h_in):
                state = self.initial_state('in1')
                result = i._h_for_state(state) if state is not None else None
                if result is None:
                    return self._initial_dh_fallback
                h_in = result[0]
            p_out = o.p.val_SI
            if np.isnan(p_out) or p_out <= 0:
                p_out = i.p.val_SI * self._initial_pr_guess
            v = v_mix_ph(i.p.val_SI, h_in, i.fluid_data, i.mixing_rule)
        except (ValueError, KeyError, IndexError, NotImplementedError):
            return self._initial_dh_fallback
        return v * (p_out - i.p.val_SI) / self._initial_eta_guess

    @staticmethod
    def powerinlets():
        return ["power"]

    def get_mandatory_constraints(self):
        constraints = super().get_mandatory_constraints()
        if len(self.power_inl) > 0:
            constraints["energy_connector_balance"] = MandatoryConstraint(**{
                "func": self.energy_connector_balance_func,
                "dependents": self.energy_connector_dependents,
                "infer_composition": False,
                "num_eq_sets": 1
            })

        return constraints

    def _preprocess(self, row_idx):
        if self.frequency.is_var and self.head_flow_map.is_set:
            # this is to prevent to evaluate the map in the first iteration
            # outside its bound
            if np.isnan(self.frequency.val):
                min_frequency, max_frequency = self.head_flow_map.input_bounds(0)
                self.frequency.val_SI = (max_frequency + min_frequency) / 2
                self.frequency.set_val_from_SI(self.head_flow_map._units)

        return super()._preprocess(row_idx)

    def get_parameters(self):
        parameters = super().get_parameters()
        parameters["P"].min_val = 0
        parameters["pr"].min_val = 1
        parameters["dp"].max_val = 0
        parameters.update({
            'eta': ComponentParameter(
                # if eta_s == 1, eta can be slighter higher than 1, so
                # max_val is relaxed a little bit
                min_val=0, max_val=1.01, num_eq_sets=1,
                func=self.eta_func,
                dependents=self.eta_dependents,
                quantity="efficiency",
                description=(
                    "efficiency defined as specific incompressible flow work "
                    "over increase of enthalpy"
                ),
                calc=self._calc_eta
            ),
            'eta_s': ComponentParameter(
                min_val=0, max_val=1, num_eq_sets=1,
                func=self.eta_s_func,
                dependents=self.eta_s_dependents,
                deriv=self.eta_s_deriv,
                quantity="efficiency",
                description="isentropic efficiency",
                calc=self._calc_eta_s
            ),
            'eta_s_char': CharacteristicEquation(
                param='v', num_eq_sets=1,
                func=self.eta_s_char_func,
                dependents=self.eta_s_char_dependents,
                description="isentropic efficiency lookup table for offdesign"
            ),
            'flow_char': CharacteristicEquation(
                param='v', num_eq_sets=1,
                quantities={"x": "volumetric_flow", "y": "pressure_difference"},
                func=self.flow_char_func,
                dependents=self.flow_char_dependents,
                char_params={'type': 'abs', 'inconn': 0, 'outconn': 0},
                description="pressure rise over volumetric flow lookup table"
            ),
            "frequency": ComponentParameter(
                min_val=0, max_val=10000,
                _allows_var=True,
                quantity="frequency",
                description="frequency of the pump"
            ),
            "eta_flow_map": CharacteristicData(
                char_type=CharMap,
                quantities={"x": "frequency", "y": "volumetric_flow"},
                description=(
                    "2D lookup table for pump efficiency over volumetric "
                    "flow and frequency"
                )
            ),
            "eta_flow_group": ParameterGroup(
                elements=["eta_flow_map", "frequency"],
                num_eq_sets=1,
                func=self.eta_flow_frequency_group_func,
                dependents=self.eta_flow_frequency_group_dependents,
                description=(
                    "map function for efficiency over volumetric flow and "
                    "frequency"
                )
            ),
            "head_flow_map": CharacteristicData(
                char_type=CharMap,
                quantities={
                    "x": "frequency", "y": "volumetric_flow", "z": "length"
                },
                description=(
                    "2D lookup table for hydraulic head over volumetric "
                    "flow and frequency"
                )
            ),
            "head_flow_map_group": ParameterGroup(
                elements=["head_flow_map", "frequency"],
                num_eq_sets=1,
                func=self.head_flow_frequency_group_func,
                dependents=self.head_flow_frequency_group_dependents,
                description=(
                    "map function for efficiency over volumetric flow and "
                    "frequency"
                )
            ),
            "head": ComponentParameter(
                min_val=0, max_val=10000, num_eq_sets=1,
                func=self.hydraulic_head_func,
                dependents=self.hydraulic_head_dependents,
                quantity="length",
                description="hydraulic head of the pump",
                calc=self.calc_hydraulic_head
            )
        })
        return parameters

    def energy_connector_balance_func(self):
        r"""
        (optional) energy balance equation connecting the power connector to
        the component's power

        Returns
        -------
        float
            Residual value of equation

            .. math::

                0=\dot E - \dot{m}_{in}\cdot\left(h_{out}-h_{in}\right)
        """
        return self.power_inl[0].E.val_SI - self.inl[0].m.val_SI * (
            self.outl[0].h.val_SI - self.inl[0].h.val_SI
        )

    def energy_connector_dependents(self):
        return [self.power_inl[0].E, self.inl[0].m, self.outl[0].h, self.inl[0].h]

    def eta_s_func(self):
        r"""
        Equation for given isentropic efficiency.

        Returns
        -------
        float
            Residual value of equation.

            .. math::

                0 = -\left( h_{out} - h_{in} \right) \cdot \eta_{s} +
                \left( h_{out,s} - h_{in} \right)
        """
        i = self.inl[0]
        o = self.outl[0]
        return (
            (o.h.val_SI - i.h.val_SI) * self.eta_s.val_SI - (
                isentropic(
                    i.p.val_SI,
                    i.h.val_SI,
                    o.p.val_SI,
                    i.fluid_data,
                    i.mixing_rule,
                    T0=i.T.val_SI,
                    T0_out=o.T.val_SI
                ) - self.inl[0].h.val_SI
            )
        )

    def eta_s_deriv(self, increment_filter, k, dependents=None):
        r"""
        Partial derivatives for isentropic efficiency.

        Parameters
        ----------
        increment_filter : ndarray
            Matrix for filtering non-changing variables.

        k : int
            Position of derivatives in Jacobian matrix (k-th equation).
        """
        dependents = dependents["scalars"][0]
        i = self.inl[0]
        o = self.outl[0]
        f = self.eta_s_func

        if o.h.is_var and not i.h.is_var:
            self._partial_derivative(o.h, k, self.eta_s.val_SI, increment_filter)
            # remove o.h from the dependents
            dependents = dependents.difference(_get_dependents([o.h])[0])

        for dependent in dependents:
            self._partial_derivative(dependent, k, f, increment_filter)

    def eta_s_dependents(self):
        return [
            self.inl[0].p,
            self.inl[0].h,
            self.outl[0].p,
            self.outl[0].h,
        ]

    def eta_s_char_func(self):
        r"""
        Equation for given isentropic efficiency characteristic.

        Returns
        -------
        float
            Residual value of equation.

            .. math::

                0 = \left(h_{out}-h_{in}\right) \cdot \eta_{s,design}
                \cdot f\left( expr \right) -\left( h_{out,s} - h_{in} \right)
        """
        p = self.eta_s_char.param
        expr = self.get_char_expr(p, **self.eta_s_char.char_params)
        if not expr:
            msg = (
                "Please choose a valid parameter, you want to link the "
                f"isentropic efficiency to at component {self.label}."
            )
            logger.error(msg)
            raise ValueError(msg)

        i = self.inl[0]
        o = self.outl[0]
        return (
            (o.h.val_SI - i.h.val_SI)
            * self.eta_s.design * self.eta_s_char.evaluate(expr)
            - (
                isentropic(
                    i.p.val_SI,
                    i.h.val_SI,
                    o.p.val_SI,
                    i.fluid_data,
                    i.mixing_rule,
                    T0=i.T.val_SI,
                    T0_out=o.T.val_SI
                ) - i.h.val_SI
            )
        )

    def eta_s_char_dependents(self):
        return [
            self.inl[0].m,
            self.inl[0].p,
            self.inl[0].h,
            self.outl[0].p,
            self.outl[0].h,
        ]

    def flow_char_func(self):
        r"""
        Equation for given flow characteristic of a pump.

        Returns
        -------
        float
            Residual value of equation.

            .. math::

                0 = p_{out} - p_{in} - f\left( expr \right)
        """
        p = self.flow_char.param
        expr = self.get_char_expr(p, **self.flow_char.char_params)
        return (
            self.outl[0].p.val_SI - self.inl[0].p.val_SI
            - self.flow_char.evaluate(expr)
        )

    def flow_char_dependents(self):
        return [
            self.inl[0].m,
            self.inl[0].p,
            self.inl[0].h,
            self.outl[0].p,
        ]

    def eta_flow_frequency_group_func(self):
        r"""
        Equation for efficiency :math:`\eta` over flow and frequency
        :math:`\omega` map

        Returns
        -------
        float
            Residual value of equation.

            .. math::

                0 = \eta \left(\omega,\dot{V}_\text{in}\cdot v_\text{in} \right)
                \cdot \left(h_\text{out} - h_\text{in}\right)
                - v_\text{in}\cdot\left(p_\text{out} - p_\text{in}\right)
        """
        i = self.inl[0]
        o = self.outl[0]
        vol = i.calc_vol()
        eta = self.eta_flow_map.evaluate(*self._flow_map_inputs())
        return (
            eta * (o.h.val_SI - i.h.val_SI) - vol * (o.p.val_SI - i.p.val_SI)
        )

    def eta_flow_frequency_group_dependents(self):
        i = self.inl[0]
        o = self.outl[0]
        return [i.m, i.p, i.h, o.p, o.h, self.frequency]

    def eta_func(self):
        r"""
        Equation for efficiency :math:`\eta` defined from incompressible
        pressure change (instead of isentropic efficiency)

        Returns
        -------
        float
            Residual value of equation.

            .. math::

                0 = \eta \cdot \left(h_\text{out} - h_\text{in}\right)
                - v_\text{in}\cdot\left(p_\text{out} - p_\text{in}\right)
        """
        i = self.inl[0]
        o = self.outl[0]
        return (
            self.eta.val_SI * (o.h.val_SI - i.h.val_SI)
            - i.calc_vol() * (o.p.val_SI - i.p.val_SI)
        )

    def eta_dependents(self):
        i = self.inl[0]
        o = self.outl[0]
        return [i.p, i.h, o.p, o.h]

    def head_flow_frequency_group_func(self):
        r"""
        Equation for hydraulic head :math:`H` over flow and frequency
        :math:`\omega` map

        Returns
        -------
        float
            Residual value of equation.

            .. math::

                0 = H\left(\omega,\dot{V}_\text{in}\right)
                - \frac{\left( p_\text{out} - p_\text{in} \right) \cdot v}{g}
        """
        head = self.head_flow_map.evaluate(*self._flow_map_inputs())
        return self.calc_hydraulic_head() - head

    def _flow_map_inputs(self):
        """Frequency and inlet volumetric flow, the inputs of the maps."""
        i = self.inl[0]
        return self.frequency.val_SI, i.m.val_SI * i.calc_vol()

    def get_char_inputs(self, key):
        if key in ("eta_flow_map", "head_flow_map"):
            return self._flow_map_inputs()
        return super().get_char_inputs(key)

    def head_flow_frequency_group_dependents(self):
        i = self.inl[0]
        o = self.outl[0]
        return [i.m, i.p, i.h, o.p, self.frequency]

    def hydraulic_head_func(self):
        r"""
        Equation for given hydraulic head :math:`H`

        Returns
        -------
        float
            Residual value of equation.

            .. math::

                0 = \frac{\left(p_\text{out}-p_\text{in}\right)\cdot v}{g}-H
        """
        return self.calc_hydraulic_head() - self.head.val_SI

    def hydraulic_head_dependents(self):
        i = self.inl[0]
        o = self.outl[0]
        return [i.p, i.h, o.p]

    def calc_hydraulic_head(self):
        r"""
        Calculate the hydraulic head :math:`H`

        Returns
        -------
        float
            Residual value of equation.

            .. math::

                H = \frac{\left( p_\text{out} - p_\text{in} \right) \cdot v}{g}
        """
        i = self.inl[0]
        o = self.outl[0]
        return (o.p.val_SI - i.p.val_SI) * i.calc_vol() / GRAVITY

    def _isentropic_equation_is_set(self):
        return self.eta_s.is_set or self.eta_s_char.is_set

    def convergence_check(self):
        r"""
        Perform a convergence check.

        Note
        ----
        Manipulate enthalpies/pressure at inlet and outlet if not specified by
        user to match physically feasible constraints.
        """
        i = self.inl[0]
        o = self.outl[0]

        if o.h.is_var:
            fluid = single_fluid(i.fluid_data)
            if fluid is not None:
                wrapper = i.fluid_data[fluid]["wrapper"]
                # fluids without critical point have no saturation states
                if (
                        wrapper._T_crit is not None
                        and i.p.val_SI < wrapper._p_crit
                ):
                    h_max = h_mix_pQ(i.p.val_SI, 0, i.fluid_data)

                    if o.h.val_SI > h_max:
                        o.h.set_reference_val_SI(h_max - 20e3)

        if i.h.is_var and o.h.val_SI < i.h.val_SI:
            i.h.set_reference_val_SI(o.h.val_SI - 10e3)

        if o.p.is_var and o.p.val_SI < i.p.val_SI:
            o.p.set_reference_val_SI(i.p.val_SI * 1.5)

        if o.h.is_var and o.h.val_SI < i.h.val_SI:
            o.h.set_reference_val_SI(i.h.val_SI + 10e3)

        if i.p.is_var and o.p.val_SI < i.p.val_SI:
            i.p.set_reference_val_SI(o.p.val_SI * 2 / 3)
            i.p.val_SI = o.p.val_SI * 0.9

        if i.m.is_var and self.flow_char.is_set:
            vol = i.calc_vol(T0=i.T.val_SI)
            expr = i.m.val_SI * vol
            lower, upper = self.flow_char.input_bounds(0)
            if expr > upper:
                i.m.set_reference_val_SI(upper / vol)
            elif expr < lower:
                i.m.set_reference_val_SI(lower / vol)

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
            fluid = single_fluid(c.fluid_data)
            if fluid is not None and c.fluid.wrapper[fluid]._T_crit is not None:
                return c.fluid.wrapper[fluid]._p_crit / 2
            else:
                return 10e5
        return 0

    @staticmethod
    def initialise_target(c, key):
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
        fluid = single_fluid(c.fluid_data)
        if key == 'p':
            fluid = single_fluid(c.fluid_data)
            if fluid is not None and c.fluid.wrapper[fluid]._T_crit is not None:
                return c.fluid.wrapper[fluid]._p_crit / 2
            else:
                return 1e5
        return 0

    def _calc_eta(self):
        i, o = self.inl[0], self.outl[0]
        if o.h.val_SI == i.h.val_SI:
            # without work the efficiency is undefined, without pressure rise
            # any specified value fulfills its equation
            if self.eta.is_set and o.p.val_SI == i.p.val_SI:
                return self.eta.val_SI
            return np.nan
        return (
            i.vol.val_SI * (o.p.val_SI - i.p.val_SI) / (o.h.val_SI - i.h.val_SI)
        )

    def _calc_eta_s(self):
        i, o = self.inl[0], self.outl[0]
        if o.h.val_SI == i.h.val_SI:
            # without work the efficiency is undefined, without pressure rise
            # any specified value fulfills its equation
            if self.eta_s.is_set and o.p.val_SI == i.p.val_SI:
                return self.eta_s.val_SI
            return np.nan
        return (
            isentropic(
                i.p.val_SI, i.h.val_SI, o.p.val_SI,
                i.fluid_data, i.mixing_rule,
                T0=i.T.val_SI, T0_out=o.T.val_SI
            ) - i.h.val_SI
        ) / (o.h.val_SI - i.h.val_SI)
