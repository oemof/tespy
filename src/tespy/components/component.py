# -*- coding: utf-8

"""Module class component.

All tespy components inherit from this class.


This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/components/components.py

SPDX-License-Identifier: MIT
"""

import math
import warnings

import numpy as np
import pandas as pd
from tabulate import tabulate

from tespy.tools import logger
from tespy.tools.characteristics import CharLine
from tespy.tools.characteristics import CharMap
from tespy.tools.characteristics import load_default_char as ldc
from tespy.tools.data_containers import ArrayParameter
from tespy.tools.data_containers import CharacteristicData
from tespy.tools.data_containers import CharacteristicEquation
from tespy.tools.data_containers import ComponentParameter
from tespy.tools.data_containers import MandatoryConstraint
from tespy.tools.data_containers import OptionalEquation
from tespy.tools.data_containers import ParameterGroup
from tespy.tools.data_containers import ScalarParameter
from tespy.tools.data_containers import _display_repr
from tespy.tools.data_containers import _format_value
from tespy.tools.fluid_properties import h_mix_pT
from tespy.tools.global_vars import LIMIT_RTOL
from tespy.tools.helpers import TESPyNetworkError
from tespy.tools.helpers import _get_dependents
from tespy.tools.helpers import _get_vector_dependents
from tespy.tools.helpers import _partial_derivative
from tespy.tools.helpers import _partial_derivative_vecvar
from tespy.tools.helpers import _topological_sort
from tespy.tools.helpers import _validate_dependents


def component_registry(type):
    component_registry.items[type.__name__] = type
    return type


component_registry.items = {}


@component_registry
class Component:
    r"""
    Class Component is the base class of all TESPy components.

    Parameters
    ----------
    label : str
        The label of the component.

    design : list
        List containing design parameters (stated as String).

    offdesign : list
        List containing offdesign parameters (stated as String).

    design_path : str
        Path to the components design case.

    local_offdesign : boolean
        Treat this component in offdesign mode in a design calculation.

    local_design : boolean
        Treat this component in design mode in an offdesign calculation.

    char_warnings : boolean
        Ignore warnings on default characteristics usage for this component.

    printout : boolean
        Include this component in the network's results printout.

    **kwargs :
        See the class documentation of desired component for available
        keywords.

    Note
    ----
    The initialisation method (__init__), setter method (set_attr) and getter
    method (get_attr) are used for instances of class component and its
    children.

    Allowed keywords in kwargs are 'design_path', 'design' and 'offdesign'.
    Additional keywords depend on the type of component you want to create.

    Example
    -------
    Basic example for a setting up a
    :py:class:`tespy.components.component.Component` object. This example does
    not run a tespy calculation.

    >>> from tespy.components.component import Component
    >>> comp = Component('myComponent')
    >>> type(comp)
    <class 'tespy.components.component.Component'>
    """

    # deprecated parameter names: old name -> (new name, removal version)
    _parameter_aliases = {}
    _is_wrapper_branch_source = False

    @classmethod
    def _get_parameter_aliases(cls):
        aliases = {}
        for klass in reversed(cls.__mro__):
            aliases.update(klass.__dict__.get("_parameter_aliases", {}))
        return aliases

    def __init__(self, label, **kwargs):

        if not isinstance(label, str):
            msg = 'Component label must be of type str!'
            logger.error(msg)
            raise ValueError(msg)

        else:
            self.label = label

        # defaults
        self.new_design = True
        self.design_path = None
        self.design = []
        self.offdesign = []
        self.local_design = False
        self.local_offdesign = False
        self.char_warnings = True
        self.printout = True
        self.bypass = False
        self.fkt_group = self.label
        self._local_connection_design_state = {}
        # the network assigns the connections at the ports, the empty ports
        # let the constraints be built before that
        self.inl, self.outl = [], []
        self.power_inl, self.power_outl = [], []
        self.heat_inl, self.heat_outl = [], []

        # add container for components attributes
        self.parameters = self.get_parameters().copy()
        self.__dict__.update(self.parameters)
        self._mark_consumed_parameters()
        self.set_attr(**kwargs)

    def _mark_consumed_parameters(self):
        """Parameters read by a group, an optional equation or a mandatory
        constraint accept specifications although they carry no equation of
        their own."""
        consumers = list(self.parameters.values())
        consumers += list(self.get_mandatory_constraints().values())
        for consumer in consumers:
            elements = getattr(consumer, "elements", [])
            optional = getattr(consumer, "optional_elements", [])
            for element in elements + optional:
                self.parameters[element]._consumed = True

    def set_attr(self, **kwargs):
        r"""
        Set, reset or unset attributes of a component for provided arguments.

        Parameters
        ----------
        design : list
            List containing design parameters (stated as String).

        offdesign : list
            List containing offdesign parameters (stated as String).

        design_path : str
            Path to the components design case.

        local_design : boolean
            Treat this component in design mode in an offdesign calculation.

        local_offdesign : boolean
            Treat this component in offdesign mode in a design calculation.

        printout : boolean
            Include this component in the network's results printout.

        char_warnings : boolean
            Ignore warnings on default characteristics usage for this
            component.

        bypass : boolean
            Bypass the component, i.e. pass the inlet states to the outlets.

        **kwargs :
            See the class documentation of desired component for available
            keywords.

        Note
        ----
        Allowed keywords in kwargs are obtained from class documentation as all
        components share the
        :py:meth:`tespy.components.component.Component.set_attr` method.
        """
        for old, (new, version) in self._get_parameter_aliases().items():
            if old in kwargs and new in self.parameters:
                warnings.warn(
                    f"The parameter '{old}' of component {self.label!r} is "
                    f"deprecated and will be removed in version {version}. "
                    f"Use '{new}' instead.",
                    FutureWarning, stacklevel=2
                )
                kwargs[new] = kwargs.pop(old)
        for key, value in kwargs.items():
            if key in self.parameters:
                self._set_parameter(key, value)
            elif key in ('design', 'offdesign'):
                self._set_design_list(key, value)
            elif key in ('local_design', 'local_offdesign',
                         'printout', 'char_warnings', 'bypass'):
                self._set_bool_attr(key, value)
            elif key in ('design_path', 'fkt_group'):
                self._set_path_attr(key, value)
            else:
                msg = f"Component {self.label} has no attribute {key}."
                logger.error(msg)
                raise KeyError(msg)

    def _set_parameter(self, key, value):
        try:
            self.parameters[key].accept(value)
        except (TypeError, ValueError) as e:
            msg = (
                f"Bad value for keyword argument '{key}' on "
                f"component {self.label}: {e}"
            )
            logger.error(msg)
            raise type(e)(msg) from e

    def _set_design_list(self, key, value):
        if not isinstance(value, list):
            msg = (
                f"Please provide the {key} parameters as list for "
                f"component {self.label}."
            )
            logger.error(msg)
            raise TypeError(msg)
        for old, (new, version) in self._get_parameter_aliases().items():
            if old in value and new in self.parameters:
                warnings.warn(
                    f"The parameter '{old}' of component {self.label!r} is "
                    f"deprecated and will be removed in version {version}. "
                    f"Use '{new}' instead.",
                    FutureWarning, stacklevel=3
                )
                value = [new if v == old else v for v in value]
        if not set(value).issubset(self.parameters.keys()):
            keys = ", ".join(self.parameters.keys())
            msg = (
                "Available parameters for (off-)design specification "
                f"of component {self.label} are: {keys}."
            )
            logger.error(msg)
            raise ValueError(msg)
        self.__dict__[key] = value

    def _set_bool_attr(self, key, value):
        if not isinstance(value, bool):
            msg = (
                f"Please provide the {key} parameter as bool for "
                f"component {self.label}."
            )
            logger.error(msg)
            raise TypeError(msg)
        self.__dict__[key] = value
        if key == 'local_offdesign' and not value:
            self._local_connection_design_state = {}

    def _set_path_attr(self, key, value):
        self.__dict__[key] = value
        self.new_design = True
        if key == 'design_path' and value is None:
            self._local_connection_design_state = {}

    def __repr__(self):
        return _display_repr(self)

    __str__ = __repr__

    def _repr_compact(self):
        return f"{type(self).__name__}({self.label!r})"

    def _repr_extensive(self):
        title = f"{type(self).__name__}: {self.label}"
        rows = []
        for key, data in self.parameters.items():
            if isinstance(data, ComponentParameter):
                if not data.is_set and np.isnan(data.val):
                    continue
                spec = "var" if data.is_var else ("set" if data.is_set else "")
                rows.append([
                    key,
                    _format_value(data.val),
                    data._display_unit(),
                    f"{data.val_SI:.4e}",
                    spec
                ])
            elif isinstance(data, ArrayParameter):
                val = data.val if data.val is not None else data.val_SI
                if val is not None:
                    rows.append([key, "[...]", data._display_unit(), "", ""])
            elif isinstance(data, CharacteristicData):
                if data.is_set:
                    rows.append([key, "characteristic", "", "", "set"])
            elif isinstance(data, ParameterGroup):
                if data.is_set:
                    rows.append([key, "parameter group", "", "", "set"])
            elif isinstance(data, OptionalEquation):
                if data.is_set:
                    rows.append([key, "equation", "", "", "set"])
        if not rows:
            return f"{title}\nno specifications or results"
        table = tabulate(
            rows, headers=["parameter", "value", "unit", "SI value", "spec"],
            tablefmt="simple", disable_numparse=True,
            colalign=("left", "right", "left", "right", "left")
        )
        return "\n".join([title, "", table])

    def get_attr(self, key):
        r"""
        Get the value of a component's attribute.

        Parameters
        ----------
        key : str
            The attribute you want to retrieve.

        Returns
        -------
        out :
            Value of specified attribute.
        """
        if key in self.__dict__:
            return self.__dict__[key]
        else:
            msg = f"Component {self.label} has no attribute {key}."
            logger.error(msg)
            raise KeyError(msg)

    def _serialize(self, units=None):
        export = {}
        for k in self._serializable():
            export.update({k: self.get_attr(k)})
        for k in self.parameters:
            data = self.get_attr(k)
            export.update({k: data._serialize(units)})

        return {self.label: export}

    @staticmethod
    def _serializable():
        return [
            "design", "offdesign", "local_design", "local_offdesign",
            "design_path", "printout", "fkt_group", "char_warnings", "bypass"
        ]

    def _save_specifications(self, units):
        specs = {}
        for key, container in self.parameters.items():
            if not container.is_set:
                continue
            if isinstance(container, ComponentParameter):
                specs[key] = {
                    "val": container.val,
                    "unit": container._unit_for_export(units),
                    "is_set": True,
                    "is_var": container.is_var
                }
            else:
                specs[key] = container._serialize(units)
        return specs

    def _clear_specifications(self):
        for container in self.parameters.values():
            container.is_set = False
            if isinstance(container, ComponentParameter):
                container.is_var = False

    def _restore_specifications(self, data):
        for key, param_data in data.items():
            self._deserialize_parameter(key, param_data)

    def _deserialize_parameter(self, key, data):
        """Write the data of one parameter from a file or a specification
        snapshot into its container. Components translate the data of
        parameters whose container changed in earlier versions here."""
        self.get_attr(key).set_attr(**data)

    def _get_result_attributes(self):
        return [
            key for key, p in self.parameters.items()
            if isinstance(p, ComponentParameter)
        ]

    def collect_results(self):
        result = {}
        for key in self._get_result_attributes():
            p = self.get_attr(key)
            if (p.func is not None or (p.func is None and p.is_set) or
                    p.calc is not None or p.structure_matrix is not None):
                result[key] = p.val
            else:
                result[key] = np.nan

            result[f"{key}_unit"] = p.unit
        return pd.Series(result)

    def propagate_wrapper_to_target(self, branch):
        inconn = branch["connections"][-1]
        conn_idx = self.inl.index(inconn)
        outconn = self.outl[conn_idx]

        branch["connections"] += [outconn]
        branch["components"] += [self]

        outconn.target.propagate_wrapper_to_target(branch)

    def get_variables(self):
        variables = {}
        for key, data in self.parameters.items():
            if isinstance(data, ComponentParameter):
                if data.is_var:
                    variables.update({key: data})

        return variables

    def _preprocess(self, row_idx):
        r"""
        Perform component initialization in network preprocessing.

        Parameters
        ----------
        nw : tespy.networks.network.Network
            Network this component is integrated in.
        """
        self.num_vars = 0

        if self.bypass:
            self.constraints = self.get_bypass_constraints().copy()
        else:
            self.constraints = self.get_mandatory_constraints().copy()

        self.parameters

        self.prop_specifications = {}
        self.var_specifications = {}
        self.group_specifications = {}
        self.char_specifications = {}
        # ???
        self.__dict__.update(self.constraints)

        self._structure_matrix = {}
        self._rhs = {}
        self._equation_set_lookup = {}

        sum_eq = 0

        for name, constraint in self.constraints.items():
            for i in range(sum_eq, sum_eq + constraint.num_eq_sets):
                self._rhs[i + row_idx] = 0
                self._equation_set_lookup[i + row_idx] = name

            if constraint.structure_matrix is not None:
                constraint.structure_matrix(row_idx + sum_eq, **constraint.func_params)

            sum_eq += constraint.num_eq_sets

        if not self.bypass:
            sum_eq = self._setup_user_imposed_constraints(row_idx, sum_eq)

        self.num_eq = sum_eq

    def _setup_user_imposed_constraints(self, row_idx, sum_eq):
        for key, data in self.parameters.items():
            if isinstance(data, ComponentParameter):
                if data.is_var:
                    self.num_vars += 1
                    data._potential_var = True
                else:
                    data._potential_var = False
                self.prop_specifications[key] = data.is_set
                self.var_specifications[key] = data.is_var

            elif isinstance(data, CharacteristicData):
                if data.func is not None:
                    self.char_specifications[key] = data.is_set
                char_type = data._char_types()[0]
                if data.char_func is None and char_type in (CharLine, CharMap):
                    for cls in type(self).__mro__:
                        try:
                            data.set_default(
                                ldc(cls.__name__, key, 'DEFAULT', char_type)
                            )
                            break
                        except KeyError:
                            continue
                    else:
                        data.set_default(char_type())

            elif isinstance(data, ParameterGroup):
                is_set = True
                for e in data.elements:
                    if not self.get_attr(e).is_set:
                        is_set = False

                if is_set:
                    if self._mode == "design" and key not in self.offdesign:
                        data.set_attr(is_set=True)
                    elif self._mode == "offdesign" and key not in self.design:
                        data.set_attr(is_set=True)

                elif data.is_set:
                    msg = (
                        f"Not all parameters of the component group {key} "
                        f"of component {self.label} have to been specified, "
                        "the group equation will not be applied. This "
                        "component group uses the following "
                        f"parameters: {', '.join(data.elements)}."
                    )
                    logger.debug(msg)
                    data.set_attr(is_set=False)
                else:
                    data.set_attr(is_set=False)
                self.group_specifications[key] = data.is_set

            elif isinstance(data, OptionalEquation):
                self.group_specifications[key] = data.is_set

            if not hasattr(data, "num_eq_sets"):
                continue
            structure_matrix = data.structure_matrix is not None
            func = data.func is not None
            if data.is_set and (structure_matrix or func):
                for i in range(sum_eq, sum_eq + data.num_eq_sets):
                    self._rhs[i + row_idx] = 0
                    self._equation_set_lookup[i + row_idx] = key

                if structure_matrix:
                    data.structure_matrix(row_idx + sum_eq, **data.func_params)

                sum_eq += data.num_eq_sets

        return sum_eq

    def _update_num_eq(self):
        pass

    def _assign_dependents_and_eq_mapping(self, value, data, eq_dict, eq_counter):
        if data.dependents is None:
            scalar_dependents = [[] for _ in range(data.num_eq)]
            vector_dependents = [{} for _ in range(data.num_eq)]
        else:
            dependents = data.dependents(**data.func_params)
            _validate_dependents(
                dependents, f"equation {value} of component {self.label}"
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

    def _prepare_for_solver(self, system_dependencies, eq_counter):
        r"""
        Perform component initialization in network preprocessing.

        Parameters
        ----------
        nw : tespy.networks.network.Network
            Network this component is integrated in.
        """
        self.num_eq = 0
        self.equations = {}
        self._equation_lookup = {}
        self._equation_scalar_dependents_lookup = {}
        self._equation_vector_dependents_lookup = {}

        self._update_num_eq()

        for eq_num, value in self._equation_set_lookup.items():
            if eq_num in system_dependencies:
                continue

            eq_dict = self.equations
            if value in self.constraints:
                data = self.constraints[value]
            elif value in self.parameters:
                data = self.parameters[value]

            if data.num_eq == 0:
                continue

            if value not in eq_dict:
                eq_dict.update({value: data})
                self._assign_dependents_and_eq_mapping(
                    value, data, eq_dict, eq_counter
                )
                self.num_eq += data.num_eq
                eq_counter += data.num_eq

        self.jacobian = {}
        self.residual = {}

        # this could in principle apply for all equations!
        for constraint in self.equations.values():
            eq_num = constraint._first_eq_index
            if constraint.constant_deriv:
                constraint.deriv(None, eq_num)

        return eq_counter

    def get_parameters(self):
        return {}

    def get_mandatory_constraints(self):
        return {
            'mass_flow_constraints': MandatoryConstraint(**{
                'structure_matrix': self.variable_equality_structure_matrix,
                'num_eq_sets': self.num_i,
                'func_params': {'variable': 'm'},
                'description': "mass flow equality constraint(s)"
            }),
            'fluid_constraints': MandatoryConstraint(**{
                'structure_matrix': self.variable_equality_structure_matrix,
                'num_eq_sets': self.num_i,
                'func_params': {'variable': 'fluid'},
                'description': "fluid composition equality constraint(s)"
            })
        }

    def get_bypass_constraints(self):
        msg = (
            f"The component {self.label} of type {self.__class__.__name__} "
            "does not have bypassing functionality yet."
        )
        logger.exception(msg)
        raise NotImplementedError(msg)

    @classmethod
    def port_schema(cls):
        """
        Return a description of the component's port topology for UI tooling.

        The default implementation derives fixed-port descriptions from the
        ``@staticmethod`` ``inlets``/``outlets``/``powerinlets``/
        ``poweroutlets`` methods.  Subclasses with variable or conditional
        port counts must override this method.

        Returns
        -------
        dict
            Keys are ``"inlets"``, ``"outlets"``, ``"powerinlets"``,
            ``"poweroutlets"``, ``"heatinlets"``, ``"heatoutlets"``.
            Each value is a dict with at least a ``"type"`` key:

            ``{"type": "fixed", "ports": [...], "descriptions": {...}}``
                The port list is static, ``descriptions`` holds the role of
                a port by its name where :py:meth:`port_descriptions`
                declares one.

            ``{"type": "variable", "parameter": str, "pattern": str, "min": int}``
                Port count is controlled by *parameter*.  *pattern* is a
                Python format string where ``{n}`` is replaced by the
                1-based port index (e.g. ``"in{n}"``).
        """
        import inspect
        result = {}
        for port_type in (
            "inlets", "outlets",
            "powerinlets", "poweroutlets",
            "heatinlets", "heatoutlets",
        ):
            attr = inspect.getattr_static(cls, port_type, None)
            if isinstance(attr, staticmethod):
                ports = getattr(cls, port_type)()
                descriptions = cls.port_descriptions()
                result[port_type] = {
                    "type": "fixed",
                    "ports": ports,
                    "descriptions": {
                        port: descriptions[port] for port in ports
                        if port in descriptions
                    },
                }
            else:
                # Instance method — subclass should override port_schema()
                # but provide a safe fallback so schema generation never crashes.
                result[port_type] = {"type": "unknown"}
        return result

    @staticmethod
    def port_descriptions():
        """Role of the ports by name, e.g. :code:`{"in1": "hot side"}`."""
        return {}

    @staticmethod
    def inlets():
        return []

    @staticmethod
    def outlets():
        return []

    @staticmethod
    def powerinlets():
        return []

    @staticmethod
    def poweroutlets():
        return []

    @staticmethod
    def heatinlets():
        return []

    @staticmethod
    def heatoutlets():
        return []

    @property
    def num_i(self):
        return len(self.inlets())

    @property
    def num_o(self):
        return len(self.outlets())

    @property
    def num_power_i(self):
        return len(self.powerinlets())

    @property
    def num_power_o(self):
        return len(self.poweroutlets())

    @property
    def num_heat_i(self):
        return len(self.heatinlets())

    @property
    def num_heat_o(self):
        return len(self.heatoutlets())

    @property
    def all_connections(self):
        return self.all_inlets + self.all_outlets

    @property
    def all_inlets(self):
        return self.inl + self.power_inl + self.heat_inl

    @property
    def all_outlets(self):
        return self.outl + self.power_outl + self.heat_outl

    def _validate_connections(self):
        if len(self.outl) != self.num_o:
            msg = (
                f"The component {self.label} is missing "
                f"{self.num_o - len(self.outl)} outgoing connections. "
                "Make sure all outlets are connected and all connections "
                "have been added to the network."
            )
            logger.error(msg)
            raise TESPyNetworkError(msg)
        if len(self.inl) != self.num_i:
            msg = (
                f"The component {self.label} is missing "
                f"{self.num_i - len(self.inl)} incoming connections. "
                "Make sure all inlets are connected and all connections "
                "have been added to the network."
            )
            logger.error(msg)
            raise TESPyNetworkError(msg)

    def _partial_derivative(self, var, eq_num, value, increment_filter=None, **kwargs):
        result = _partial_derivative(var, value, increment_filter, **kwargs)
        if result is not None:
            self.jacobian[eq_num, var.J_col] = result

    def _partial_derivative_fluid(self, var, eq_num, value, dx, increment_filter=None, **kwargs):
        result = _partial_derivative_vecvar(var, value, dx, increment_filter, **kwargs)
        if result is not None:
            self.jacobian[eq_num, var.J_col[dx]] = result

    def _add_missing_fluids(self, connections):
        return []

    def get_char_expr(self, param, type='rel', inconn=0, outconn=0):
        r"""
        Generic method to access characteristic function parameters.

        Parameters
        ----------
        param : str
            Parameter for characteristic function evaluation.

        type : str
            Type of expression:

            - :code:`rel`: relative to design value
            - :code:`abs`: absolute value

        inconn : int
            Index of inlet connection.

        outconn : int
            Index of outlet connection.

        Returns
        -------
        expr : float
            Value of expression
        """
        if type == 'rel':
            if param == 'm':
                return self.inl[inconn].m.val_SI / self._conn_design(self.inl[inconn], 'm')
            elif param == 'm_out':
                return self.outl[outconn].m.val_SI / self._conn_design(self.outl[outconn], 'm')
            elif param == 'v':
                v = self.inl[inconn].m.val_SI * self.inl[inconn].calc_vol()
                return v / self._conn_design(self.inl[inconn], 'v')
            elif param == 'pr':
                return (
                    (self.outl[outconn].p.val_SI * self._conn_design(self.inl[inconn], 'p'))
                    / (self.inl[inconn].p.val_SI * self._conn_design(self.outl[outconn], 'p'))
                )
            else:
                msg = (
                    f"The parameter {param} is not available for "
                    "characteristic function evaluation."
                )
                logger.error(msg)
                raise ValueError(msg)
        else:
            if param == 'm':
                return self.inl[inconn].m.val_SI
            elif param == 'm_out':
                return self.outl[outconn].m.val_SI
            elif param == 'v':
                return self.inl[inconn].m.val_SI * self.inl[inconn].calc_vol()
            elif param == 'pr':
                return self.outl[outconn].p.val_SI / self.inl[inconn].p.val_SI
            else:
                return False

    def _conn_design(self, conn, param):
        r"""
        Return the design point value of a connection parameter.

        When a component has an individual :code:`design_path` (either because
        it has :code:`local_offdesign=True` in a design-mode solve, or because
        it carries its own :code:`design_path` in an offdesign solve), the
        adjacent connection design values are stored in
        :code:`_local_connection_design_state` during preprocessing.  This
        method returns those local values when available and falls back to the
        connection's own :code:`.design` attribute otherwise.

        Parameters
        ----------
        conn : tespy.connections.connection.Connection
            Adjacent connection object.

        param : str
            Connection parameter name, e.g. :code:`'m'`, :code:`'p'`, :code:`'h'`,
            :code:`'T'`, :code:`'v'`, :code:`'vol'`.

        Returns
        -------
        float
            Design point value in SI units.
        """
        if self._local_connection_design_state:
            local_state = self._local_connection_design_state.get(conn.label)
            if local_state is not None and param in local_state:
                return local_state[param]
        return getattr(conn, param).design

    def initial_state(self, port):
        r"""
        Expected state at the given port for starting value selection.

        Returns :code:`None` for no expectation or a dict with a
        :code:`"phase"` key (:code:`"liquid"`, :code:`"gas"` or
        :code:`"two-phase"`) and an optional temperature hint :code:`"T"`
        in Kelvin. The phase refers to the side of the two phase dome
        below the critical pressure and to the side of the critical
        isotherm above it.
        """
        return None

    def _initial_port_enthalpy(self, connection, port):
        r"""
        Enthalpy at a port for the initial state based guesses

        Returns in order:

        Either the connection's enthalpy when it already holds a value, the
        enthalpy at the connection's temperature hint, the enthalpy of the
        declared port state or the ambient temperature as fallback.
        """
        h = connection.h.val_SI
        # 0 is the placeholder of unset enthalpies during the starting value
        # assignment
        if not np.isnan(h) and h != 0:
            return h
        T_hint = connection._temperature_hint()
        if T_hint is not None:
            try:
                return h_mix_pT(
                    connection.p.val_SI, T_hint, connection.fluid_data,
                    connection.mixing_rule
                )
            except ValueError:
                pass
        state = self.initial_state(port)
        if state is not None:
            result = connection._h_for_state(state)
            if result is not None:
                return result[0]

        # mixtures and undeclared ports: ambient temperature as
        # representative state
        return h_mix_pT(
            connection.p.val_SI, 293.15, connection.fluid_data,
            connection.mixing_rule
        )

    def _initial_temperature_edges(self):
        r"""
        Approximate temperature relations between the ports.

        The relations reconcile a temperature per connection before the
        starting enthalpies are selected. Every relation is a tuple
        :code:`(connection_in, connection_out, offset, weight)` meaning
        :code:`T_outlet = T_inlet + offset` as a rough guess. The default
        assumes unchanged temperature for components with a single inlet
        and a single outlet.
        """
        if len(self.inl) == 1 and len(self.outl) == 1:
            return [(self.inl[0], self.outl[0], 0.0, 1.0)]
        return []

    def _temperature_conditions(self):
        r"""
        Temperature conditions every physical solution satisfies.

        Starting values taken from a previous solution or an init file are
        checked against these conditions, because a changed specification
        can make them impossible. Every condition is a tuple
        :code:`(colder, hotter)`. Each side is a tuple
        :code:`(connection, temperature, move, description)` of the
        connection, the callable evaluating its temperature, the callable of
        the connection moving a starting value to a given temperature and
        the name of the temperature in a message. The default has no
        conditions.
        """
        return []

    def _initial_affine_edges(self):
        r"""
        Approximate affine relations between inlet and outlet properties.

        The relations seed the starting value propagation: known values
        travel along them through the network before the local component
        anchors of :code:`initialise_source` and :code:`initialise_target`
        fill whatever remains unreached. Every relation is a tuple
        :code:`(container_in, container_out, factor, offset)` meaning
        :code:`outlet = factor * inlet + offset` as a rough guess, with an
        optional fifth element weighting the relation in the least squares
        propagation (default 1). The
        default assumes a small pressure drop and unchanged enthalpy for
        components with a single inlet and a single outlet: the offset from
        pressure equality keeps friction equations away from their zero
        pressure difference boundary.
        """
        if len(self.inl) == 1 and len(self.outl) == 1:
            return [
                (self.inl[0].p, self.outl[0].p, 0.99, 0.0),
                (self.inl[0].h, self.outl[0].h, 1.0, 0.0),
            ]
        return []

    def _initial_flow_relations(self):
        r"""
        Approximate linear relations between the flow variables.
        """
        return []

    def _initial_composition(self, outlet):
        r"""
        Approximate composition of a variable fluid composition at an outlet.

        Returns
        -------
        dict
            Mass fractions as generic starting values, :code:`None` if the
            component has no information on the composition.
        """
        return None

    def _heat_transfer_reversed(self):
        r"""
        Check whether the enthalpy changes contradict the heat transfer.

        Returns
        -------
        bool
            Whether heat would be transferred against the direction the
            component declares, the default has no direction.
        """
        return False

    def _flow_presolve_ignored_rows(self):
        r"""
        Equations to leave out of the flow presolve of the starting values.

        Called after the starting values of pressure and enthalpy are
        complete. A component returns the solver equation numbers of those
        of its equations that would carry misleading information on the mass
        and energy flows when evaluated on the guessed property field.

        Returns
        -------
        list
            Solver equation numbers.
        """
        return []

    def _equation_rows(self, constraint):
        r"""Solver equation numbers of one of the component's constraints."""
        return [
            eq_num for eq_num, (name, _) in self._equation_lookup.items()
            if name == constraint
        ]

    def _separate_flat_enthalpy_starts(self, seeded):
        r"""
        Impose a minimum enthalpy difference on the starting values.

        Called after the starting value generation is complete. Components
        whose energy balance couples an unknown mass flow to an enthalpy
        difference override this: a difference of exactly zero removes the
        mass flow from the balance's derivatives and renders the Jacobian
        singular at the starting point. Returns the number of modified
        values.
        """
        return 0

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

            .. math::

                val = \begin{cases}
                0 & \text{key = 'p'}\\
                0 & \text{key = 'h'}
                \end{cases}
        """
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

            .. math::

                val = \begin{cases}
                0 & \text{key = 'p'}\\
                0 & \text{key = 'h'}
                \end{cases}
        """
        return 0

    def _set_design_parameters(self, mode, data, units):
        r"""
        Set or unset design values of component parameters.

        Parameters
        ----------
        mode : str
            Setting component design values for :code:`mode='offdesign'`
            and unsetting them for :code:`mode='design'`.

        df : pandas.core.series.Series
            Series containing the component parameters.
        """
        self._mode = mode
        if mode == 'design' or self.local_design:
            self.new_design = True

        for key, dc in self.parameters.items():
            if isinstance(dc, ComponentParameter):
                if (
                        ((mode == 'offdesign' and not self.local_design) or
                        (mode == 'design' and self.local_offdesign)) and
                        (data.get(key) is not None)
                    ):
                    if f"{key}_unit" in data:
                        value = units.value_to_SI(
                            data[key], data[f"{key}_unit"], dc.quantity
                        )
                    else:
                        value = data[key]
                    self.get_attr(key).design = float(value)

                else:
                    self.get_attr(key).design = np.nan

    def _calc_pr(self, inconn=0, outconn=0):
        return self.outl[outconn].p.val_SI / self.inl[inconn].p.val_SI

    def _calc_dp(self, inconn=0, outconn=0):
        return self.inl[inconn].p.val_SI - self.outl[outconn].p.val_SI

    def calc_parameters(self):
        r"""Postprocessing parameter calculation.

        Each :py:class:`~tespy.tools.data_containers.ComponentParameter` and
        :py:class:`~tespy.tools.data_containers.ArrayParameter` whose
        :code:`calc` attribute is set is called here in topological
        order (respecting :code:`calc_deps` dependencies).

        .. note::

            Two patterns exist for :code:`calc` methods, and it is important
            to keep them distinct:

            **Pattern A - solver variables only** (p, h, m, fluid composition,
            connection energies E): methods like :py:meth:`_calc_P` read only
            quantities that are unknowns of the solver, therefore these methods
            can also be used in the residual calculations during iterations.

            **Pattern B - derived properties** (T, v, x, ...): methods like
            :code:`_calc_ttd_u` or :code:`_calc_lmtd` call helpers such as
            :code:`calc_T()` which rely on values that are computed during
            connection postprocessing (e.g. :code:`connection.T.val_SI`). These
            methods must **only** be called in postprocessing, never during
            iteration, because the derived values are not yet available.

            When adding a new :code:`calc` method, choose Pattern A if the
            result depends solely on solver variables; choose Pattern B
            otherwise, and make sure no caller invokes it during iteration.
        """
        calc_items = {
            k: dc for k, dc in self.parameters.items()
            if isinstance(dc, (ComponentParameter, ArrayParameter))
            and dc.calc is not None
        }
        for k in _topological_sort(calc_items):
            dc = calc_items[k]
            dc.val_SI = dc.calc(**dc.calc_params)

    def calc_results(self, units):
        r"""Postprocess this component's parameters.

        Calculates the parameter results, checks the value limits and - for
        fixed input parameters - compares the calculated result against the
        originally specified value.

        Returns
        -------
        tuple
            Two booleans: no parameter limits violated, all fixed input
            parameters match their calculated results.
        """
        self.calc_parameters()
        _converged = self.check_parameter_bounds()
        _specifications_matched = True
        for key, value in self.parameters.items():
            if isinstance(value, ArrayParameter):
                value.set_val_from_SI(units)
            elif isinstance(value, ScalarParameter):
                if value.is_set and not value.is_var:
                    if self.bypass:
                        continue
                    result = value.value_from_SI(units)
                    if not np.isclose(result, value.val, 1e-3, 1e-3):
                        _specifications_matched = False
                        msg = (
                            "The simulation converged but the calculated "
                            f"result {result} {value.unit} for the fixed "
                            "input parameter "
                            f"{key} is not equal to the originally specified "
                            f"value: {value.val}. Usually, this can happen, "
                            "when a method internally manipulates the "
                            "associated equation during iteration in order to "
                            "allow progress in situations, when the equation "
                            "is otherwise not well defined for the current"
                            "values of the variables, e.g. in case a negative "
                            "root would need to be evaluated.  Often, this "
                            "can happen during the first iterations and then "
                            "will resolve itself as convergence progresses. "
                            "In this case it did not, meaning convergence was "
                            "not actually achieved."
                        )
                        logger.warning(msg)
                else:
                    value.set_val_from_SI(units)
        return _converged, _specifications_matched

    def check_parameter_bounds(self):
        r"""Check parameter value limits and the range of the characteristics.

        The check of a scalar parameter is relative to the magnitude of the
        parameter itself or - where a value is small by construction, e.g. a
        heat loss compared to the thermal input - to the magnitude of the
        parameter named in :code:`limit_scale`. A value beyond a bound by less
        than :code:`LIMIT_RTOL` times that scale is numerical noise of the
        converged solution: it is snapped onto the bound instead of being
        reported as a violation.

        Every characteristic in use is checked at the inputs of its equation,
        see :py:meth:`get_char_inputs`. An operating point outside the range
        of the data is a violation, unless the characteristic extrapolates: it
        then only logs a warning, the physical limits of the resulting
        parameters are checked separately.
        """
        _no_limit_violated = True
        for p in self.parameters.keys():
            data = self.get_attr(p)
            if isinstance(data, ComponentParameter):
                scale = max(abs(data.val_SI), 1.0)
                if data.limit_scale is not None:
                    reference = self.get_attr(data.limit_scale).val_SI
                    if reference is not None and not np.isnan(reference):
                        scale = max(scale, abs(reference))
                tolerance = LIMIT_RTOL * scale
                if data.val_SI > data.max_val + tolerance:
                    msg = (
                        f"Invalid value for {p}: {p} = {data.val_SI} above "
                        f"maximum value ({data.max_val}) at component "
                        f"{self.label}."
                    )
                    logger.warning(msg)
                    _no_limit_violated = False

                elif data.val_SI < data.min_val - tolerance:
                    msg = (
                        f"Invalid value for {p}: {p} = {data.val_SI} below "
                        f"minimum value ({data.min_val}) at component "
                        f"{self.label}."
                    )
                    logger.warning(msg)
                    _no_limit_violated = False

                elif data.val_SI > data.max_val:
                    data.val_SI = data.max_val

                elif data.val_SI < data.min_val:
                    data.val_SI = data.min_val

        for key in self.characteristics_in_use():
            data = self.get_attr(key)
            inputs = self.get_char_inputs(key)
            if inputs is None:
                continue
            for violation in data.domain_violations(*inputs):
                index = data.axes.index(violation.axis) if data.axes else 0
                msg = violation.message(key, self.label, data.input_unit(index))
                if data.extrapolate:
                    msg += " The characteristic is extrapolated."
                else:
                    msg += " The characteristic is evaluated at that bound."
                    _no_limit_violated = False
                logger.warning(msg)

        return _no_limit_violated

    def characteristics_in_use(self):
        r"""Names of the characteristic parameters an active equation reads.

        A :py:class:`~tespy.tools.data_containers.CharacteristicEquation` is
        in use when it is set, a
        :py:class:`~tespy.tools.data_containers.CharacteristicData` when it is
        an element of an active optional equation or of a mandatory
        constraint.

        Returns
        -------
        list
            Parameter names in the order of the parameters.
        """
        keys = {}
        equations = dict(self.parameters)
        equations.update(getattr(self, "constraints", {}))
        for key, data in equations.items():
            if isinstance(data, CharacteristicEquation):
                if data.is_set:
                    keys[key] = None
            elif isinstance(data, (OptionalEquation, MandatoryConstraint)):
                if isinstance(data, OptionalEquation) and not data.is_set:
                    continue
                for element in data.elements:
                    if isinstance(self.get_attr(element), CharacteristicData):
                        keys[element] = None
        return list(keys)

    def get_char_inputs(self, key):
        r"""Inputs of a characteristic at the current state of the component.

        The equation of the characteristic evaluates it at these inputs, the
        range check after convergence tests them against the data. The base
        implementation covers characteristics with a :code:`param`, see
        :py:meth:`get_char_expr`. Components override this method for
        characteristics with other inputs.

        Parameters
        ----------
        key : str
            Name of the characteristic parameter.

        Returns
        -------
        tuple
            SI inputs, one per input axis, :code:`None` if the inputs of the
            characteristic are not known to the component.
        """
        data = self.get_attr(key)
        if data.param is None:
            return None
        return (self.get_char_expr(data.param, **data.char_params),)

    def convergence_check(self):
        return

    def _isentropic_equation_is_set(self):
        return False

    def _adjust_to_property_limits(self):
        return

    def entropy_balance(self):
        r"""Entropy balance calculation method."""
        return

    def get_plotting_data(self):
        return

    def pr_structure_matrix(self, k, pr=None, inconn=0, outconn=0):
        r"""
        Create linear relationship between inflow and outflow pressure

        .. math::

            p_{in} \cdot pr = p_{out}

        Parameters
        ----------
        k : int
            equation number in systems of equations

        pr : str
            Component parameter, e.g. :code:`pr1`.

        inconn : int
            Connection index of inlet.

        outconn : int
            Connection index of outlet.
        """
        pr = self.get_attr(pr)
        i = self.inl[inconn]
        o = self.outl[outconn]

        self._structure_matrix[k, i.p.sm_col] = pr.val_SI
        self._structure_matrix[k, o.p.sm_col] = -1

    def variable_equality_structure_matrix(self, k, **kwargs):
        r"""
        Create pairwise linear relationship between two variables :code:`var`
        for all inlets and the respective outlets. This usually is applied to
        mass flow, pressure, enthalpy and fluid composition.

        .. math::

            var_\text{in,i} = var_\text{out,i}

        Parameters
        ----------
        k : int
            equation number in systems of equations

        **kwargs :
            :code:`variable` (str) is the connection variable name, e.g.
            :code:`h`.
        """
        variable = kwargs.get("variable")
        for count, (i, o) in enumerate(zip(self.inl, self.outl)):
            self._structure_matrix[k + count, i.get_attr(variable).sm_col] = 1
            self._structure_matrix[k + count, o.get_attr(variable).sm_col] = -1

    def _calc_zeta_d4(self, inconn=0, outconn=0):
        i, o = self.inl[inconn], self.outl[outconn]

        if abs(i.m.val_SI) <= 1e-4:
            return 0
        else:
            return (
                (i.p.val_SI - o.p.val_SI) * math.pi ** 2
                / (4 * i.m.val_SI ** 2 * (i.vol.val_SI + o.vol.val_SI))
            )

    def zeta_d4_func(self, zeta=None, inconn=0, outconn=0):
        r"""
        Calculate residual value of the :math:`\zeta/D^4` pressure loss equation.

        Parameters
        ----------
        zeta : str
            Component parameter to evaluate the zeta_d4_func on, e.g.
            :code:`zeta1_d4`.

        inconn : int
            Connection index of inlet.

        outconn : int
            Connection index of outlet.

        Returns
        -------
        residual : float
            Residual value of function.

            .. math::

                0 = p_{in} - p_{out} - \frac{\zeta}{D^4} \cdot
                \frac{8 \cdot \dot{m}_{in} \cdot |\dot{m}_{in}| \cdot
                \frac{v_{in} + v_{out}}{2}}{\pi^2}

        Note
        ----
        The :math:`\zeta/D^4` value is calculated on the basis of a given
        pressure loss at a given flow rate in the design case. As the cross
        sectional area A will not change, it is possible to handle the equation
        in this way:

        .. math::

            \frac{\zeta}{D^4} = \frac{\Delta p \cdot \pi^2}
            {8 \cdot \dot{m}^2 \cdot v}

        The residual is formulated in terms of the pressure difference: the
        coefficient formulation saturates at the :math:`\zeta` value with
        vanishing derivatives when the pressure difference approaches zero
        or the mass flow diverges, leaving the newton algorithm without
        gradient information exactly where the equation is most violated.
        """
        data = self.get_attr(zeta)
        i = self.inl[inconn]
        o = self.outl[outconn]

        v_i = i.calc_vol(T0=i.T.val_SI)
        v_o = o.calc_vol(T0=o.T.val_SI)
        return (
            i.p.val_SI - o.p.val_SI
            - data.val_SI * 8 * abs(i.m.val_SI) * i.m.val_SI
            * (v_i + v_o) / 2 / math.pi ** 2
        )

    def zeta_d4_dependents(self, zeta=None, inconn=0, outconn=0):
        return [
            self.inl[inconn].m,
            self.inl[inconn].p,
            self.inl[inconn].h,
            self.outl[outconn].p,
            self.outl[outconn].h,
        ]

    def dp_structure_matrix(self, k, dp=None, inconn=0, outconn=0):
        r"""
        Create linear relationship between inflow and outflow pressure

        .. math::

            p_{in} - dp = p_{out}

        Parameters
        ----------
        k : int
            equation number in systems of equations

        dp : str
            Component parameter, e.g. :code:`dp1`.

        inconn : int
            Connection index of inlet.

        outconn : int
            Connection index of outlet.
        """
        inlet_conn = self.inl[inconn]
        outlet_conn = self.outl[outconn]
        self._structure_matrix[k, inlet_conn.p.sm_col] = 1
        self._structure_matrix[k, outlet_conn.p.sm_col] = -1
        self._rhs[k] = self.get_attr(dp).val_SI
