# -*- coding: utf-8

"""Module for helper functions used by several other modules.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/tools/helpers.py

SPDX-License-Identifier: MIT
"""

import os
from collections import deque
from collections.abc import Iterable
from collections.abc import Mapping
from copy import deepcopy

import numpy as np
import pandas as pd

from tespy import __datapath__
from tespy.tools import logger
from tespy.tools.data_containers import ComponentParameter as dc_cp
from tespy.tools.data_containers import ScalarVariable as dc_scavar
from tespy.tools.data_containers import VectorVariable as dc_vecvar
from tespy.tools.global_vars import ERR
from tespy.tools.global_vars import FLUID_ALIASES


def fluidalias_in_list(fluid, fluid_list):
    aliases = FLUID_ALIASES.get_fluid(fluid)
    return set(fluid_list) & aliases


def merge_dicts(dict1, dict2):
    """Return a new dictionary by merging two dictionaries recursively."""

    result = deepcopy(dict1)

    for key, value in dict2.items():
        if isinstance(value, Mapping):
            result[key] = merge_dicts(result.get(key, {}), value)
        else:
            result[key] = deepcopy(dict2[key])

    return result


class TESPyNetworkError(Exception):
    """Custom message for network related errors."""

    pass


class TESPyConnectionError(Exception):
    """Custom message for connection related errors."""

    pass


class TESPyComponentError(Exception):
    """Custom message for component related errors."""

    pass


class UserDefinedEquation:

    def __init__(self, label: str, func: callable, dependents:callable, deriv: callable=None, conns: list=None, comps:list=None, params:dict=None, infer_composition: bool=True):
        r"""
        A UserDefinedEquation allows use of generic user specified equations.

        Parameters
        ----------
        label : str
            Label of the user defined function

        func : function
            Method returning residual value of equation to evaluate

        dependents : function
            Function, that returns the variables the equation depends on

        deriv : function, optional
            Method calculating partial derivatives of the equation, be default
            None

        conns : list
            List of connections used

        comps : list
            List of components used

        params : dict
            Dictionary containing keyword arguments required by the function
            and/or derivative.

        infer_composition : bool
            Infer the dependence on the variable mass fractions of every
            connection whose pressure or enthalpy is part of the dependents,
            default: :code:`True`. Set it to :code:`False` in case the
            equation evaluates no fluid property, or in case its dependents
            list the mass fractions it depends on themselves.

        Note
        ----
        The derivative function specification is optional.

        - In case you provide the dependents and no derivative, the equation
          will numerically derived to all of the specified dependents.
        - In case you provide the dependents and the derivative, the derivative
          method will be used to calculate the partial derivatives.

        Example
        -------
        Consider a pipeline transporting hot water with measurement data on
        temperature reduction in the pipeline as function of volumetric flow.
        First, we set up the TESPy model. Additionally, we will import the
        :py:class:`tespy.tools.helpers.UserDefinedEquation` class as well as
        some fluid property functions. We specify fluid property information
        for the inflow and assume that no pressure losses occur in the
        pipeline.

        >>> from tespy.components import Source, Sink, Pipe
        >>> from tespy.networks import Network
        >>> from tespy.connections import Connection
        >>> from tespy.tools import UserDefinedEquation
        >>> from tespy.tools import CharLine
        >>> from tespy.tools.fluid_properties import T_mix_ph, v_mix_ph
        >>> nw = Network()
        >>> nw.iterinfo = False
        >>> nw.units.set_defaults(**{
        ...     "pressure": "bar", "pressure_difference": "bar",
        ...     "temperature": "degC"
        ... })
        >>> so = Source('source')
        >>> si = Sink('sink')
        >>> pipeline = Pipe('pipeline')
        >>> inflow = Connection(so, 'out1', pipeline, 'in1')
        >>> outflow = Connection(pipeline, 'out1', si, 'in1')
        >>> nw.add_conns(inflow, outflow)
        >>> inflow.set_attr(T=120, p=10, v=1, fluid={'water': 1})
        >>> pipeline.set_attr(pr=1)

        Let's assume, the temperature reduction is measured from inflow and
        outflow temperature. The mathematical description of the relation
        we want the model to follow therefore is:

        .. math::

            0 = T_{in} - T_{out} + f \left( \dot{m}_{in} \cdot v_{in} \right)

        We can define a function, describing exactly that relation using a
        :py:class:`tespy.tools.characteristics.CharLine` object with volumetric
        flow as input values and temperature drop as output values. The
        function should look like this:

        >>> def myfunc(ude):
        ...    char = ude.params['char']
        ...    return (
        ...        ude.conns[0].calc_T() - ude.conns[1].calc_T()
        ...        - char.evaluate(
        ...            ude.conns[0].m.val_SI *
        ...            ude.conns[0].calc_vol()
        ...        )
        ...    )

        The function does only take one parameter, we name it :code:`ude` in
        this case. This parameter will hold all relevant information you pass
        to your UserDefinedEquation later, i.e. a list of the connections
        (:code:`.conns`) required by the UserDefinedEquation as well as
        a dictionary of arbitrary parameters required for your function
        (:code:`.params`). The index of the :code:`.conns` indicates the
        position of the connection in the list of connections required for the
        UserDefinedEquation (see below).

        On top of the equation the solver requires its derivatives with respect
        to all relevant primary variables of the network, which are mass flow
        pressure, enthalpy and fluid composition, potentially also component
        variables. In this case, the derivatives to the mass flow, pressure and
        enthalpy of the inflow as well as the derivatives to the pressure and
        enthalpy of the outflow will be required.

        We can now apply two different approaches:

        - Either we specify the dependents and let the solver automatically
          derive the method, or
        - we specify the derivative function directly ourselves.

        In the first example, we will only specify the dependents. With that,
        we only need to specify the characteristic line we want our temperature
        drop to follow as well as create the UserDefinedEquation instance and
        add it to the network. We apply extrapolation for the characteristic
        line as it helps with convergence.

        >>> def mydependents(ude):
        ...    c0, c1 = ude.conns
        ...    return [c0.m, c0.p, c0.h, c1.p, c1.h]
        >>> char = CharLine(
        ...    x=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 2.0, 3.0],
        ...    y=[17, 12, 9, 6.5, 4.5, 3, 2, 1.5, 1.25, 1.125, 1.1, 1.05],
        ...    extrapolate=True)
        >>> my_ude = UserDefinedEquation(
        ...    'myudelabel', myfunc,
        ...    conns=[inflow, outflow],
        ...    dependents=mydependents,
        ...    params={'char': char}
        ... )
        >>> nw.add_ude(my_ude)
        >>> nw.solve('design')

        Clearly the result is obvious here as the volumetric flow is exactly
        at one of the supporting points.

        >>> round(inflow.T.val - outflow.T.val, 3)
        1.125

        So now, let's say, we want to calculate the volumetric flow necessary
        to at least maintain a specific temperature at the outflow.

        >>> inflow.set_attr(v=None)
        >>> outflow.set_attr(T=110)
        >>> nw.solve('design')
        >>> round(inflow.v.val, 3)
        0.267

        Or calculate volumetric flow and/or temperature drop corresponding to a
        specified heat loss.

        >>> outflow.set_attr(T=None)
        >>> pipeline.set_attr(Q=-5e6)
        >>> nw.solve('design')
        >>> round(inflow.v.val, 3)
        0.067

        To make the example complete, we will quickly have a look at, how you
        can specify the derivative method. In this case, you have to define a
        function placing the derivatives in the correct locations of the
        Jacobian matrix. The highlevel method :code:`partial_derivative` of the
        class can handle this for your. You have to pass the variable to this
        method, for which you want to calculate the partial derivative. In case
        the value can be determined analytically, you can additionally pass the
        value as second argument to the function. If you do not pass a second
        argument to the function as in the example below, a numerical
        derivative will be calculated.

        >>> def myjacobian(increment_filter, k, dependents=None, ude=None):
        ...     c0 = ude.conns[0]
        ...     c1 = ude.conns[1]
        ...     ude.partial_derivative(c0.m)
        ...     ude.partial_derivative(c0.p)
        ...     ude.partial_derivative(c0.h)
        ...     ude.partial_derivative(c1.p)
        ...     ude.partial_derivative(c1.h)

        >>> my_ude.deriv = myjacobian
        >>> nw.solve('design')

        """
        if isinstance(label, str):
            self.label = label
        else:
            msg = 'Label of UserDefinedEquation object must be of type String.'
            logger.exception(msg)
            raise TypeError(msg)

        self.func = func
        self.deriv = deriv
        self.dependents = dependents
        self.conns = [] if conns is None else conns
        self.comps = [] if comps is None else comps
        self.params = {} if params is None else params
        self.infer_composition = infer_composition
        self._is_set = True

    def _get_is_set(self):
        return self._is_set

    def _set_is_set(self, value):
        if not isinstance(value, bool):
            msg = "is_set must be of type bool."
            logger.error(msg)
            raise TypeError(msg)
        self._is_set = value

    is_set = property(_get_is_set, _set_is_set)

    def _preprocess(self, row_idx):
        self.num_eq = 0

        self._structure_matrix = {}
        self._rhs = {}
        self._equation_set_lookup = {}

        if not self.is_set:
            return

        self._equation_set_lookup[row_idx] = "equation"

        self.num_eq += 1

    def _prepare_for_solver(self, system_dependencies, eq_counter):
        self.num_eq = 0
        self.equations = {}
        self._equation_lookup = {}
        self._equation_scalar_dependents_lookup = {}
        self._equation_vector_dependents_lookup = {}

        for eq_num, value in self._equation_set_lookup.items():
            if eq_num in system_dependencies:
                continue

            if value not in self.equations:
                self.equations[value] = dc_cp(
                    func_params={"ude": self},
                    dependents=self.dependents,
                    num_eq_sets=1,
                    func=self.func,
                    deriv=self.deriv,
                    infer_composition=self.infer_composition
                )
                self._assign_dependents_and_eq_mapping(
                    value, self.equations[value], self.equations, eq_counter
                )
                self.num_eq += 1
                eq_counter += 1

        self.residual = {}
        self.jacobian = {}

        return eq_counter

    def _assign_dependents_and_eq_mapping(self, value, data, eq_dict, eq_counter):
        if data.dependents is None:
            scalar_dependents = [[] for _ in range(data.num_eq)]
            vector_dependents = [{} for _ in range(data.num_eq)]
        else:
            dependents = data.dependents(**data.func_params)
            _validate_dependents(
                dependents, f"the UserDefinedEquation {self.label}"
            )
            if type(dependents) == list:
                scalar_dependents = _get_dependents(dependents)
                vector_dependents = [{} for _ in range(data.num_eq)]
            else:
                scalar_dependents = _get_dependents(dependents["scalars"])
                vector_dependents = _get_vector_dependents(dependents["vectors"])

                # this is a temporary fix
                if len(vector_dependents) < data.num_eq:
                    vector_dependents = [{} for _ in range(data.num_eq)]

        eq_dict[value]._scalar_dependents = scalar_dependents
        eq_dict[value]._sorted_scalar_dependents = None
        eq_dict[value]._vector_dependents = vector_dependents
        eq_dict[value]._first_eq_index = eq_counter

        for i in range(data.num_eq):
            self._equation_lookup[eq_counter + i] = (value, i)
            self._equation_scalar_dependents_lookup[eq_counter + i] = scalar_dependents[i]
            self._equation_vector_dependents_lookup[eq_counter + i] = vector_dependents[i]

    def get_structure_matrix(self):
        return

    def partial_derivative(self, var, value=None):
        eq_num = self.equations["equation"]._first_eq_index
        if value is None:
            value = self.func
        self._partial_derivative(var, eq_num, value, **{"ude": self})

    def _partial_derivative(self, var, eq_num, value, increment_filter=None, **kwargs):
        result = _partial_derivative(var, value, increment_filter, **kwargs)
        if result is not None:
            self.jacobian[eq_num, var.J_col] = result

    def _partial_derivative_fluid(self, var, eq_num, value, dx, increment_filter=None, **kwargs):
        result = _partial_derivative_vecvar(var, value, dx, increment_filter, **kwargs)
        if result is not None:
            self.jacobian[eq_num, var.J_col[dx]] = result


class UserDefinedVariable:
    r"""
    A UserDefinedVariable adds a standalone variable to the solver.

    The variable is not attached to any connection or component. It is
    referenced from the function and dependents of a
    :py:class:`UserDefinedEquation`, which closes the degree of freedom the
    variable adds - a typical use case is solving for an unknown parameter
    of a user specified relation instead of specifying it.

    Parameters
    ----------
    label : str
        Label of the variable, must be unique within a network.

    val0 : float
        Starting value in SI units.

    min_val : float, optional
        Lower limit for the value during solving.

    max_val : float, optional
        Upper limit for the value during solving.

    d : float, optional
        Step size for the numeric derivatives, by default 1e-4.

    Note
    ----
    The value is accessed in SI units through :code:`val_SI`, e.g. from
    within the function of a :code:`UserDefinedEquation`. The dependents of
    the equation reference the underlying container through the
    :code:`variable` attribute. With :code:`set_attr(is_var=False)` the
    variable turns into a plain constant read by the equation, removing it
    from the variable space of the solver.
    """

    def __init__(self, label: str, val0: float, min_val: float=None, max_val: float=None, d: float=1e-4):
        if not isinstance(label, str):
            msg = "UserDefinedVariable label must be of type str."
            logger.error(msg)
            raise TypeError(msg)
        self.label = label
        kwargs = {
            "is_set": True, "_is_var": True, "_potential_var": True,
            "_val_SI": val0, "d": d
        }
        if min_val is not None:
            kwargs["min_val"] = min_val
        if max_val is not None:
            kwargs["max_val"] = max_val
        self.variable = dc_cp(**kwargs)

    def get_variables(self):
        if self.variable.is_var:
            return {"variable": self.variable}
        return {}

    def get_attr(self, key):
        """Get the value of an attribute.

        Parameters
        ----------
        key : str
            Name of the attribute.
        """
        if key in self.__dict__:
            return self.__dict__[key]
        msg = f"UserDefinedVariable has no attribute {key}."
        logger.error(msg)
        raise KeyError(msg)

    def set_attr(self, val=None, is_var=None, min_val=None, max_val=None):
        """Change the value, the variable state or the limits.

        Parameters
        ----------
        val : float, optional
            Value in SI units, the starting value if it is a variable.

        is_var : bool, optional
            :code:`False` turns the variable into a constant.

        min_val : float, optional
            Lower limit for the value during solving.

        max_val : float, optional
            Upper limit for the value during solving.
        """
        if val is not None:
            self.variable.val_SI = val
        if is_var is not None:
            self.variable.is_var = is_var
            self.variable._potential_var = is_var
        if min_val is not None:
            self.variable.min_val = min_val
        if max_val is not None:
            self.variable.max_val = max_val

    @property
    def val_SI(self):
        return self.variable.val_SI

    # forwarded so the object itself can be listed as dependent of an
    # equation, consistent with how connection containers are used
    @property
    def is_var(self):
        return self.variable.is_var

    @property
    def _reference_container(self):
        return self.variable._reference_container


def _topological_sort(calc_items):
    """Return keys of calc_items in topological order based on calc_deps.

    Raises ValueError if a dependency cycle is detected.
    """
    successors = {k: [] for k in calc_items}
    in_degree = {k: 0 for k in calc_items}
    for k, dc in calc_items.items():
        for dep in dc.calc_deps:
            if dep in calc_items:
                successors[dep].append(k)
                in_degree[k] += 1

    queue = deque(k for k in calc_items if in_degree[k] == 0)
    ordered = []
    while queue:
        k = queue.popleft()
        ordered.append(k)
        for succ in successors[k]:
            in_degree[succ] -= 1
            if in_degree[succ] == 0:
                queue.append(succ)

    if len(ordered) != len(calc_items):
        cycle = set(calc_items) - set(ordered)
        raise ValueError(f"Cycle detected in calc_deps: {cycle}")
    return ordered




def solve(obj, increment_filter, composition_derivatives=False):
    """
    Solve equations and calculate partial derivatives of a component.

    Parameters
    ----------
    increment_filter : ndarray
        Matrix for filtering non-changing variables.

    composition_derivatives : bool
        Calculate the derivatives to the mass fractions the dependence was
        inferred for in addition to the declared ones.
    """
    for label, data in obj.equations.items():
        eq_num = data._first_eq_index
        _solve_residual(obj, data, eq_num)
        _solve_jacobian(obj, data, increment_filter, eq_num)
        inferred = data._inferred_vector_dependents
        if composition_derivatives and inferred is not None:
            _solve_vector_jacobian(obj, data, inferred, increment_filter, eq_num)


def get_variable_value(data):
    """Current value of a variable entry of :code:`Problem.variables_dict`."""
    if data["variable"] == "fluid":
        return data["obj"].val[data["fluid"]]
    return data["obj"]._val_SI


def set_variable_value(data, value):
    """Set the value of a variable entry of :code:`Problem.variables_dict`."""
    if data["variable"] == "fluid":
        data["obj"].val[data["fluid"]] = value
    else:
        data["obj"]._val_SI = value


def solve_residuals(obj):
    """Calculate residuals of a component without recomputing derivatives."""
    for data in obj.equations.values():
        _solve_residual(obj, data, data._first_eq_index)


def _solve_residual(obj, data, eq_num):
    result = data.func(**data.func_params)
    if isinstance(result, Iterable):
        result = {eq_num + k: value for k, value in enumerate(result)}
    else:
        result = {eq_num: result}

    obj.residual.update(result)


def _solve_jacobian(obj, data, increment_filter, eq_num):
    if data.constant_deriv:
        return
    elif data.deriv is not None:
        data.deriv(
            increment_filter,
            eq_num,
            dependents={
                "scalars": data._scalar_dependents,
                "vectors": data._vector_dependents
            },
            **data.func_params
        )
    else:
        # deterministic evaluation order: the set iterates in the per
        # process id order, which must not leak into the numerics. The
        # dependents do not change within a solve, the order is kept
        all_scalar_deps = data._sorted_scalar_dependents
        if all_scalar_deps is None:
            all_scalar_deps = data._sorted_scalar_dependents = sorted(
                set().union(*data._scalar_dependents),
                key=lambda dep: dep.J_col if dep.is_var else -1
            )
        for dependent in all_scalar_deps:
            result = _partial_derivative(dependent, data.func, increment_filter, **data.func_params)
            if result is None:
                continue
            for eq_idx, dep_set in enumerate(data._scalar_dependents):
                if dependent in dep_set:
                    obj.jacobian[eq_num + eq_idx, dependent.J_col] = (
                        result[eq_idx] if isinstance(result, np.ndarray) else result
                    )

        _solve_vector_jacobian(
            obj, data, data._vector_dependents, increment_filter, eq_num
        )


def _solve_vector_jacobian(obj, data, vector_dependents, increment_filter, eq_num):
    all_vector_deps = {}
    for eq_vec_deps in vector_dependents:
        for var, dxs in eq_vec_deps.items():
            all_vector_deps.setdefault(var, set()).update(dxs)
    for var, dxs in all_vector_deps.items():
        for dx in sorted(dxs):
            result = _partial_derivative_vecvar(var, data.func, dx, increment_filter, **data.func_params)
            if result is None:
                continue
            for eq_idx, eq_vec_deps in enumerate(vector_dependents):
                if var in eq_vec_deps and dx in eq_vec_deps[var]:
                    obj.jacobian[eq_num + eq_idx, var.J_col[dx]] = (
                        result[eq_idx] if isinstance(result, np.ndarray) else result
                    )


def _is_variable(var, increment_filter=None):
    if var.is_var:
        if increment_filter is None or not increment_filter[var.J_col]:
            return True
    return False


def _is_variable_vecvar(var, dx, increment_filter=None):
    if dx in var.is_var:
        if increment_filter is None or not increment_filter[var.J_col[dx]]:
            return True
    return False


def _partial_derivative(var, value, increment_filter, **kwargs):
    if _is_variable(var, increment_filter):
        if callable(value):
            if type(var) != dc_scavar:
                var = var._reference_container
            return _numeric_deriv(var, value, **kwargs)
        else:
            return value
    else:
        return None


def _partial_derivative_vecvar(var, value, dx, increment_filter, **kwargs):
    if _is_variable_vecvar(var, dx, increment_filter):
        if callable(value):
            if type(var) != dc_vecvar:
                var = var._reference_container
            return _numeric_deriv_vecvar(var, value, dx, **kwargs)
        else:
            return value
    else:
        return None


def _numeric_deriv(variable, func, **kwargs):
    r"""
    Calculate partial derivative of the function func to dx.

    Parameters
    ----------
    variable : object
        Variable container.

    func : function
        Function :math:`f` to calculate the partial derivative for.

    Returns
    -------
    deriv : float/ndarray
        Partial derivative(s) of the function :math:`f` to variable(s)
        :math:`x`.

        .. math::

            \frac{\partial f}{\partial x} = \frac{f(x + d) - f(x - d)}{2 d}
    """
    d = variable.d
    original = variable.val_SI
    tol = max(abs(original) * d, d)
    # restore the original value bit-exact: the arithmetic roundtrip
    # x + tol - 2 tol + tol leaves one-ulp residues, which make the
    # jacobian depend on the evaluation order of the dependents
    variable.val_SI = original + tol
    upper = np.asarray(func(**kwargs))

    variable.val_SI = original - tol
    lower = np.asarray(func(**kwargs))

    variable.val_SI = original
    result = (upper - lower) / (2 * tol)
    return result.item() if result.ndim == 0 else result


def _numeric_deriv_vecvar(variable, func, dx, **kwargs):
    r"""
    Calculate partial derivative of the function func to dx.

    Parameters
    ----------
    obj : object
        Instance, which provides the equation to calculate the derivative for.

    func : function
        Function :math:`f` to calculate the partial derivative for.

    dx : str
        Partial derivative.

    conn : tespy.connections.connection.Connection
        Connection to calculate the numeric derivative for.

    Returns
    -------
    deriv : float/list
        Partial derivative(s) of the function :math:`f` to variable(s)
        :math:`x`.

        .. math::

            \frac{\partial f}{\partial x} = \frac{f(x + d) - f(x - d)}{2 d}
    """
    original_vector = variable.val.copy()
    # this is specific to fluids right now (upper limit of 1, lower limit of 0)
    d1 = min(variable.d, 1 - variable.val[dx])
    variable.val[dx] += d1
    upper = np.asarray(func(**kwargs))
    d2 = min(variable.d * 2, variable.val[dx])
    variable.val[dx] -= d2
    lower = np.asarray(func(**kwargs))

    variable.val = original_vector
    # d2 is the complete delta of the central difference no matter how big
    # d1 is actually
    result = (upper - lower) / d2
    return result.item() if result.ndim == 0 else result



def newton_with_kwargs(
        derivative, target_value, val0=300, valmin=70, valmax=3000, max_iter=10,
        tol_rel=ERR, tol_abs=ERR ** 0.5, tol_mode="rel", **function_kwargs
    ):
    """Find the value of a parameter at which a function meets a target.

    Parameters
    ----------
    derivative : callable
        Derivative of the function to the parameter, called with
        :code:`function_kwargs`.

    target_value : float
        Value the function should return.

    val0 : float
        Starting value of the parameter.

    valmin, valmax : float
        Lower and upper limit of the parameter.

    max_iter : int
        Maximum number of iterations.

    tol_rel, tol_abs : float
        Relative and absolute tolerance of the residual.

    tol_mode : str
        Tolerance to apply, :code:`"rel"` or :code:`"abs"`.

    **function_kwargs :
        :code:`function` (callable), :code:`parameter` (name of the keyword
        to vary) and all other keywords passed to the function.

    Returns
    -------
    float
        Value of the parameter.
    """
    iteration = 0
    expr = True
    x = val0
    parameter = function_kwargs["parameter"]
    function = function_kwargs["function"]
    relax = 1

    if tol_mode == "rel" and abs(target_value) <= 2 * tol_rel:
        tol_mode = "abs"

    while expr:
        function_kwargs[parameter] = x
        residual = target_value - function(**function_kwargs)

        if residual == 0:
            break

        if tol_mode == 'abs':
            expr = abs(residual) >= tol_abs
        elif tol_mode == 'rel':
            expr = abs(residual / target_value) >= tol_rel

        x += residual / derivative(**function_kwargs) * relax

        if not expr:
            break

        # check for value ranges
        if x < valmin:
            x = valmin
        if x > valmax:
            x = valmax

        iteration += 1
        # relaxation to help convergence in case of jumping
        if iteration == 5:
            relax = 0.75
            max_iter = max(max_iter, 12)

        if iteration > max_iter:
            msg = (
                'The Newton algorithm was not able to find a feasible value '
                f'for function {function}. Current value with x={x} is '
                f'{function(**function_kwargs)}, target value is '
                f'{target_value}, residual is {residual} after {iteration} '
                'iterations.'
            )
            logger.debug(msg)
            break

    return x


def central_difference(function=None, parameter=None, delta=None, **kwargs):
    """Calculate the derivative of a function by central differences.

    Parameters
    ----------
    function : callable
        Function to derive.

    parameter : str
        Name of the keyword to derive to.

    delta : float
        Relative increment of the parameter, absolute if larger.

    **kwargs :
        Keywords passed to the function, including the parameter.

    Returns
    -------
    float
        Derivative of the function to the parameter.
    """
    delta = abs(max(kwargs[parameter] * delta, delta))
    upper = kwargs.copy()
    upper[parameter] += delta
    lower = kwargs
    lower[parameter] -= delta
    return (function(**upper) - function(**lower)) / (2 * delta)


def seeded_random_generator(seed_value: str | bytes | int) -> np.random.Generator:
    """Generate a reproducible random number generator based on a seed value."""
    if isinstance(seed_value, str):
        seed_value = seed_value.encode("utf-8")
    if isinstance(seed_value, bytes):
        seed_value = int.from_bytes(seed_value, "little", signed=False) % (2**32)
    if not isinstance(seed_value, int):
        raise ValueError("Seed value must be of type str, bytes or int.")
    return np.random.default_rng(seed=seed_value)


def seeded_random(seed_value: str | bytes | int) -> float:
    """Generate a reproducible random number between 0 and 1 based on a seed value."""
    rng = seeded_random_generator(seed_value)
    return rng.random()


def get_basic_path():
    """
    Return the basic tespy path and creates it if necessary.

    The basic path is the '.tespy' folder in the $HOME directory.
    """
    basicpath = os.path.join(os.path.expanduser('~'), '.tespy')
    if not os.path.isdir(basicpath):
        os.mkdir(basicpath)
    return basicpath


def extend_basic_path(subfolder):
    """
    Return a path based on the basic tespy path and creates it if necessary.

    The subfolder is the name of the path extension.
    """
    extended_path = os.path.join(get_basic_path(), subfolder)
    if not os.path.isdir(extended_path):
        os.mkdir(extended_path)
    return extended_path


def _get_vector_dependents(variable_list):
    if len(variable_list) == 0:
        return []
    if isinstance(variable_list, list):
        variable_list_new = []
        for _eq_set in variable_list:
            variable_list_new.append({})
            for key, value in _eq_set.items():
                if not value:
                    continue
                k = key._reference_container
                if k not in variable_list_new[-1]:
                    variable_list_new[-1][k] = set()
                variable_list_new[-1][k] |= value
        return variable_list_new
    else:
        return [
            set(var for var in variable_list)
        ]


def _validate_dependents(dependents, context):
    """Raise on dependents that cannot enter the incidence.

    Every variable container of a network object receives a reference container
    during the affine elimination. A dependent without one is either a variable
    of an object outside of the network or a property that can never be a
    variable of the solver. Both silently disappear from the incidence
    otherwise, leaving the equation with incomplete dependency information.
    """
    candidates = (
        dependents["scalars"] if isinstance(dependents, dict)
        else dependents
    )
    flat = []
    for item in candidates:
        if isinstance(item, list):
            flat.extend(item)
        else:
            flat.append(item)
    for dependent in flat:
        if getattr(dependent, "_reference_container", None) is not None:
            continue
        if dependent.is_var:
            msg = (
                f"The dependents of {context} reference a variable that is "
                "not part of the network's variable space, e.g. a "
                "UserDefinedVariable that has not been added to the network "
                "or has been removed from it."
            )
            logger.error(msg)
            raise TESPyNetworkError(msg)
        elif (
                getattr(dependent, "func", None) is not None
                and not isinstance(dependent, dc_cp)
            ):
            # component parameters are exempt: listing one that is not switched
            # to a variable is the established pattern for conditional
            # dependents, e.g. the specific energy of the reactor components
            msg = (
                f"The dependents of {context} reference a property that is "
                "never a variable of the solver, e.g. a temperature "
                "container. List the variables the property is calculated "
                "from instead, e.g. pressure and enthalpy in case of the "
                "temperature."
            )
            logger.error(msg)
            raise TESPyNetworkError(msg)


def _get_dependents(variable_list):
    if isinstance(variable_list[0], list):
        return [set(
            var._reference_container
            for var in sublist if var.is_var
        ) for sublist in variable_list
    ]
    else:
        return [set(
            var._reference_container
            for var in variable_list if var.is_var
        )]


def _nested_dict_of_dataframes_to_dict(dictionary):
    """Transpose a nested dict with dataframes or series in a json style dict

    Parameters
    ----------
    dictionary : dict
        Dictionary of dataframes

    Returns
    -------
    dict
        json style dictionary containing all data from the dataframes
    """
    for key, value in dictionary.items():
        if isinstance(value, dict):
            dictionary[key] = _nested_dict_of_dataframes_to_dict(value)
        else:
            # Otherwise this is assumed a series, then orient is not available
            kwargs = {}
            if isinstance(value, pd.DataFrame):
                kwargs = {"orient": "index"}
            dictionary[key] = value.to_dict(**kwargs)

    return dictionary


def _nested_dict_of_dataframes_to_filetree(dictionary, basepath):
    """Dump a nested dict with dataframes into a folder structure

    The upper level keys with subdictionaries are folder names, the lower
    level keys (where a dataframe is the value) will be the names of the
    csv files.

    Parameters
    ----------
    dictionary : dict
        Nested dictionary to write to filesystem.
    basepath : str
        path to dump data to
    """
    os.makedirs(basepath, exist_ok=True)
    for key, value in dictionary.items():
        if isinstance(value, dict):
            _nested_dict_of_dataframes_to_filetree(value, os.path.join(basepath, key))
        else:
            value.to_csv(os.path.join(basepath, f"{key}.csv"))
