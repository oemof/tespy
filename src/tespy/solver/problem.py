# -*- coding: utf-8

"""Module for the solver problem representation.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/solver/problem.py

SPDX-License-Identifier: MIT
"""
import math
from time import time

import numpy as np
from numpy.linalg import norm
from scipy.linalg.lapack import dgecon
from scipy.linalg.lapack import dgetrf
from scipy.linalg.lapack import dgetrs
from scipy.optimize import lsq_linear

from tespy.connections.connection import ConnectionBase
from tespy.solver.decomposition import Block
from tespy.solver.decomposition import dulmage_mendelsohn
from tespy.solver.strategies import BlockDriver
from tespy.solver.strategies import NewtonStrategy
from tespy.solver.strategies import search_reducing_step
from tespy.solver.structure import StructureGraph
from tespy.tools import helpers as hlp
from tespy.tools import logger
from tespy.tools.data_containers import ScalarVariable as dc_scavar
from tespy.tools.data_containers import VectorVariable as dc_vecvar
from tespy.tools.fluid_properties.wrappers.base import next_cache_generation
from tespy.tools.global_vars import ERR
from tespy.tools.global_vars import FLAT_ENTHALPY_DIFFERENCE
from tespy.tools.global_vars import INCREMENT_FILTER_CONTRACTION
from tespy.tools.global_vars import INCREMENT_FILTER_RTOL
from tespy.tools.global_vars import LINE_SEARCH_STEPS
from tespy.tools.global_vars import SCALED_INCREMENT_TOLERANCE
from tespy.tools.global_vars import SCALED_RESIDUAL_TOLERANCE

# weight of the phase expectation priors in the starting value least
# squares: low enough that any information transported by the guess edges
# dominates, only holding the absolute level where nothing else reaches
PRIOR_WEIGHT = 0.1
# numerical noise of a converged solution with coinciding temperatures, in K
TEMPERATURE_CONDITION_TOLERANCE = 1e-3
# distance of a repaired starting temperature to its counterpart, in K
TEMPERATURE_CONDITION_MARGIN = 1.0
_PROPERTY_ERRORS = (ValueError, KeyError, IndexError, NotImplementedError)
# rescue measures of the simultaneous solve on a singular jacobian
SINGULAR_RESCUE_ITERATIONS = 20
SINGULAR_RESCUE_DAMPING = 1e-3
# a jacobian is singular, if the reciprocal condition number of the scaled
# system is below the machine epsilon: no digit of the solution is reliable
SINGULAR_RCOND = np.finfo(float).eps

# deviation of the slope at the solution from the slope of the jacobian that is
# attributed to a jump of the residual
SLOPE_CHECK_FACTOR = 10

# Only require cupy if Cuda shall be used
try:
    import cupy as cu
except ModuleNotFoundError:
    cu = None


class Problem:
    r"""
    Solver representation of a prepared network.

    The problem holds the variable space, the equation lookups and the state
    of the newton algorithm (residual vector, jacobian and increment). It is
    created by the network in the preprocessing stage of every :code:`solve`
    call and remains accessible through :code:`Network.problem` afterwards
    for inspection.
    """

    def __init__(self, network):
        self.network = network
        # the property memos of the wrappers live for one solve: the states
        # of connections solved in an earlier block repeat in every later
        # block iteration, within a block the keys change with the variables
        next_cache_generation()
        self.increment_filter_rtol = INCREMENT_FILTER_RTOL

        self.variable_counter = 0
        self.variables_dict = {}

        self.num_comp_eq = 0
        self.num_conn_eq = 0
        self.num_ude_eq = 0

        self._equation_lookup = {}
        self._equation_obj_lookup = {}
        self._incidence_matrix = {}
        self._declared_incidence = {}
        self._inferred_incidence = {}
        self._incidence_matrix_dense = None
        self._composition_derivatives = False
        self._frozen_columns = set()
        self._seeded_starting_values = []

        self.status = 99
        self.iter = 0
        self.line_search = "always"
        self._line_search_active = False
        self._best_residual = np.inf
        self._best_state = None
        self._jumping_equations = []
        self.residual = None
        self.jacobian = None
        self.increment = None
        self.residual_scales = None
        self.variable_weights = None
        self.lin_dep = False
        self.singularity_msg = ""
        self.singular_rescue = True
        self._rescue_iterations = 0

        self.structure_graph = None
        self._decomposition = None
        self._paused_driver = None
        self.fallback_used = False

        self.num_original_variables = 0
        self.num_original_equations = 0
        self.num_specified_variables = 0

    def decompose(self):
        """Get the Dulmage-Mendelsohn decomposition of the solver incidence.

        The result is cached for the lifetime of the problem instance.

        Returns
        -------
        tespy.solver.decomposition.Decomposition
            Ordered block structure of the equation system.
        """
        if self._decomposition is None:
            # variable mass fractions of one fluid vector are coupled through
            # their normalization outside of the equation system, so they must
            # stay within one block
            coupled = {}
            for j_col, data in self.variables_dict.items():
                if data["variable"] == "fluid":
                    coupled.setdefault(id(data["obj"]), set()).add(j_col)
            groups = [group for group in coupled.values() if len(group) > 1]
            self._decomposition = dulmage_mendelsohn(
                self._incidence_matrix, self.variable_counter,
                coupled_variables=groups
            )
            for block in self._decomposition.blocks:
                block.equation_labels = [
                    self._equation_lookup[eq] for eq in block.equations
                ]
                block.variable_labels = [
                    self.format_var_label(col) for col in block.variables
                ]
        return self._decomposition

    def get_structural_analysis(self):
        """Get the over- and under-determined parts of the problem.

        Returns
        -------
        list
            One dictionary per defective part of the maximum matching of
            the incidence with its kind (:code:`"overdetermined"` or
            :code:`"underdetermined"`), the equations as tuples of object
            label and equation name and the short variable labels. An empty
            list means the problem is structurally sound.
        """
        return [
            {
                "kind": block.kind,
                "equations": list(block.equation_labels),
                "variables": list(block.variable_labels),
            }
            for block in self.decompose().defective_blocks
        ]

    def _structural_summary(self):
        parts = []
        for block in self.decompose().defective_blocks:
            num_eq = len(block.equations)
            num_var = len(block.variables)
            eq_word = "equation" if num_eq == 1 else "equations"
            var_word = "variable" if num_var == 1 else "variables"
            if block.kind == "overdetermined":
                parts.append(
                    f"an over-determined part ({num_eq} {eq_word} competing "
                    f"for {num_var} {var_word})"
                )
            else:
                parts.append(
                    f"an under-determined part ({num_var} {var_word} "
                    f"constrained by {num_eq} {eq_word})"
                )
        if not parts:
            return ""
        return (
            "\nStructural analysis - the problem contains "
            f"{' and '.join(parts)}."
        )

    def build(self):
        """Construct the problem from the prepared network.

        - Assemble the structure matrix and the structure graph and reduce the
          variable space by the affine linear dependencies.
        - Presolve fluid vectors and fluid properties iteratively.
        - Assign the solver variable space and collect the equations and their
          incidence.
        """
        self._create_structure_matrix()

        self.num_original_variables = len(self._variable_lookup)
        self.num_original_equations = len(self._equation_set_lookup)
        num_affine = len(self._presolved_equations)
        msg = (
            f"Original problem: {self.num_original_variables} variables and "
            f"{self.num_original_equations} equations, of which {num_affine} "
            "equations were consumed by the affine variable elimination."
        )
        logger.debug(msg)

        self._presolve()

        # counted only now: during the structure matrix assembly the
        # specification and variable flags of the containers are transient,
        # e.g. propagated fluid compositions read as set while their
        # variable fractions are only marked during the presolving
        self.num_specified_variables = 0
        for data in self._variable_lookup.values():
            container = data["object"].get_attr(data["property"])
            if data["property"] == "fluid":
                if len(container.is_set) == len(container.val):
                    self.num_specified_variables += 1
            elif container.is_set and not container.is_var:
                # is_set alone does not suffice: component variables and
                # user defined variables carry the flag together with the
                # variable flag
                self.num_specified_variables += 1

        msg = (
            "Fluid property presolving consumed "
            f"{len(self._presolved_equations) - num_affine} further "
            f"equations. {self.num_specified_variables} of the original "
            "variables were directly specified."
        )
        logger.debug(msg)

        self._prepare_for_solver()

        num_remaining_eq = (
            self.num_comp_eq + self.num_conn_eq + self.num_ude_eq
        )
        msg = (
            f"Reduced problem for the solver: {self.variable_counter} "
            f"variables and {num_remaining_eq} equations."
        )
        logger.debug(msg)

    def _create_structure_matrix(self):
        """Assemble the structural equations and eliminate affine groups.

        Enumerates all potential variables, collects the structural (symbolic
        linear) equation rows of every connection, component and user defined
        equation, and derives the affine variable groups from the resulting
        graph. Every group receives one shared reference container the members
        attach to with their :code:`factor` and :code:`offset`. The equations
        consumed by this elimination are recorded in
        :code:`self._presolved_equations`.
        """
        self._structure_matrix = {}
        self._rhs = {}
        self._variable_lookup = {}
        self._object_to_variable_lookup = {}
        self._equation_set_lookup = {}
        self._equation_set_origin = {}
        self._presolved_equations = []
        self._presolve_log = []
        self._presolve_logged_refs = set()
        self._presolve_round = 0
        self._reference_container_lookup = {}

        num_vars = self._prepare_variables()

        self._reassign_ude_objects()

        sum_eq = 0
        sum_eq = self._preprocess_network_parts(self.network.conns["object"], sum_eq)
        sum_eq = self._preprocess_network_parts(self.network.comps["object"], sum_eq)
        sum_eq = self._preprocess_network_parts(self.network.user_defined_eq.values(), sum_eq)

        self.structure_graph = StructureGraph(
            self._structure_matrix, self._rhs,
            self._variable_lookup, self._equation_set_lookup,
            self._equation_set_origin
        )
        _linear_dependencies = (
            self.structure_graph.find_linear_dependent_variables()
        )
        _linear_dependent_variables = [
            var for linear_dependents in _linear_dependencies
            for var in linear_dependents["variables"]
        ]
        # variables without any affine partner become singleton groups
        # referencing themselves: every variable owns a reference
        # container this way and no consumer has to distinguish grouped
        # from ungrouped variables
        _missing_variables = [
            {
                "variables": [var],
                "reference": var,
                "factors": {var: 1.0},
                "offsets": {var: 0.0},
                "equation_indices": {}
            }
            for var in set(range(num_vars)) - set(_linear_dependent_variables)
        ]
        self._variable_dependencies = _missing_variables + _linear_dependencies

        for linear_dependents in self._variable_dependencies:
            reference_variable = self._variable_lookup[
                linear_dependents["reference"]
            ]
            reference = reference_variable["object"].get_attr(
                reference_variable["property"]
            )
            d = reference.d
            if hasattr(reference, "min_val"):
                min_val = reference.min_val
                max_val = reference.max_val
            else:
                min_val = None
                max_val = None

            if reference_variable["property"] != "fluid":
                DataContainer = dc_scavar
                reference_container = DataContainer(
                    _is_var=True,
                    _d=d,
                    min_val=min_val,
                    max_val=max_val,
                )
            else:
                DataContainer = dc_vecvar
                reference_container = DataContainer(
                    _d=d
                )

            self._reference_container_lookup[
                linear_dependents['reference']
            ] = reference_container

            for variable in linear_dependents["variables"]:
                variable_data = self._variable_lookup[variable]
                if variable_data["property"] != reference_variable["property"]:
                    msg = (
                        "There is a direct linear dependency between two "
                        "variables of different properties. This is unexpected "
                        "and might not work as intended: "
                        f"{reference_variable['object'].label}: "
                        f"{reference_variable['property']} and "
                        f"{variable_data['object'].label}: "
                        f"{variable_data['property']}."
                    )
                    logger.warning(msg)

                container = variable_data["object"].get_attr(variable_data["property"])
                container._reference_container = reference_container
                container._factor = linear_dependents["factors"][variable]
                container._offset = linear_dependents["offsets"][variable]

        # the user specifications were written to the local containers
        # before the reference containers existed: push them through the
        # affine relation now, so a value specified on any member of a
        # group reaches the shared reference
        for conn in self.network.conns["object"]:
            for prop, container in conn.get_variables().items():
                if conn.get_attr(prop).is_set:
                    conn.get_attr(prop).set_reference_val_SI(conn.get_attr(prop)._val_SI)

        # collect all presolved equations
        self._presolved_equations = [
            indices
            for dependents in self._variable_dependencies
            for indices in dependents["equation_indices"].values()
        ]

    def _prepare_variables(self):
        """Assign a structural column to every potential variable.

        Scalar connection properties, one column per fluid composition
        vector (the fractions are only split into individual solver
        variables later, after the vector groups are resolved) and the
        component variables. The :code:`_potential_var` flag marks what
        is not directly specified.

        Returns
        -------
        int
            Number of structural variables.
        """
        num_vars = 0
        for conn in self.network.conns["object"]:
            for prop, container in conn.get_variables().items():
                # flag potential variables
                container._potential_var = not container.is_set
                container.sm_col = num_vars
                num_vars += 1

                self._variable_lookup[container.sm_col] = {
                    "object": conn, "property": prop
                }
                if conn not in self._object_to_variable_lookup:
                    self._object_to_variable_lookup[conn] = {}
                self._object_to_variable_lookup[conn].update(
                    {prop: container.sm_col}
                )

            if hasattr(conn, "fluid"):
                # fluid is handled separately
                container = conn.fluid
                container.sm_col = num_vars
                num_vars += 1
                self._variable_lookup[container.sm_col] = {
                    "object": conn, "property": "fluid"
                }
                if conn not in self._object_to_variable_lookup:
                    self._object_to_variable_lookup[conn] = {}
                self._object_to_variable_lookup[conn].update(
                    {"fluid": container.sm_col}
                )

        for comp in self.network.comps["object"]:
            for prop, container in comp.get_variables().items():
                container.sm_col = num_vars
                num_vars += 1

                self._variable_lookup[container.sm_col] = {
                    "object": comp, "property": prop
                }
                if comp not in self._object_to_variable_lookup:
                    self._object_to_variable_lookup[comp] = {}
                self._object_to_variable_lookup[comp].update(
                    {prop: container.sm_col}
                )

        for udv in self.network.user_defined_var.values():
            for prop, container in udv.get_variables().items():
                container.sm_col = num_vars
                num_vars += 1

                self._variable_lookup[container.sm_col] = {
                    "object": udv, "property": prop
                }
                if udv not in self._object_to_variable_lookup:
                    self._object_to_variable_lookup[udv] = {}
                self._object_to_variable_lookup[udv].update(
                    {prop: container.sm_col}
                )
        return num_vars

    def _reassign_ude_objects(self):
        """Re-point user defined equations to this network's objects.

        The user may have created the equation with objects of a
        different network instance, e.g. after loading a network from
        file: the labels identify the objects, the instances are looked
        up here.
        """
        for ude in self.network.user_defined_eq.values():
            ude.conns = [self.network.get_conn(c.label) for c in ude.conns]
            ude.comps = [self.network.get_comp(c.label) for c in ude.comps]

    def _preprocess_network_parts(self, parts, eq_counter):
        """Collect the structural equation rows of a group of objects.

        Every object writes its rows against a global row numbering
        starting at :code:`eq_counter`; the rows, right hand sides and
        the equation set lookups are merged into the problem level
        dictionaries and every equation set is classified by its origin.

        Parameters
        ----------
        parts : iterable
            Connection, component or user defined equation objects.

        eq_counter : int
            Global structural row number to continue from.

        Returns
        -------
        int
            Structural row number after the group's equations.
        """
        for obj in parts:
            obj._preprocess(eq_counter)
            self._structure_matrix.update(obj._structure_matrix)
            self._rhs.update(obj._rhs)
            eq_map = {
                eq_num: (obj.label, eq_name)
                for eq_num, eq_name in obj._equation_set_lookup.items()
            }
            self._equation_set_lookup.update(eq_map)
            # mandatory (and bypass) constraints exist independently of the
            # parametrization, all other equations are specification imposed
            self._equation_set_origin.update({
                eq_num: (
                    "topology"
                    if eq_name in getattr(obj, "constraints", {})
                    else "specification"
                )
                for eq_num, eq_name in obj._equation_set_lookup.items()
            })
            eq_counter += obj.num_eq

        return eq_counter

    def _presolve(self):
        """Determine variables from specifications in fixpoint rounds.

        After the fluid vectors are resolved and the user specifications
        are imposed on the affine groups, the connections check whether
        their specifications determine further variables (e.g. a
        temperature at known pressure fixes the enthalpy). The rounds
        are event driven: a group of variables that became known only
        triggers a recheck of the connections actually holding one of
        its members, until nothing new is determined.
        """
        self._presolve_fluid_vectors()

        # impose the user specifications on the affine groups first, so the
        # first round of connection presolving already sees them as known
        self._presolve_linear_dependents()

        # only scalar references are tracked: the fluid vectors were
        # fully resolved above and their is_var holds a set of fraction
        # names, not a boolean
        known_references = set()
        for linear_dependents in self._variable_dependencies:
            reference = linear_dependents["reference"]
            if self._variable_lookup[reference]["property"] == "fluid":
                continue
            container = self._reference_container_lookup[reference]
            if not container.is_var:
                known_references.add(id(container))

        # a determination on one connection can only enable further
        # determinations on the connections holding a variable of a group
        # that became known, so only those have to be checked again
        connections = set(self.network.conns['object'])
        to_check = self.network.conns['object'].tolist()
        rounds = 0
        while to_check:
            rounds += 1
            self._presolve_round = rounds
            for c in to_check:
                # cleared here, not in _presolve: custom connection classes are
                # not required to know about the log
                c._presolve_determinations = []
                self._presolved_equations += c._presolve()
                for determination in c._presolve_determinations:
                    self._presolve_log.append({
                        "round": rounds,
                        "kind": "combination",
                        "object": c.label,
                        "property": determination["property"],
                        "via": determination["via"],
                        "requires": determination["requires"],
                    })
            self._presolve_linear_dependents()

            newly_known = []
            for linear_dependents in self._variable_dependencies:
                reference = linear_dependents["reference"]
                if self._variable_lookup[reference]["property"] == "fluid":
                    continue
                container = self._reference_container_lookup[reference]
                if (
                        not container.is_var
                        and id(container) not in known_references
                    ):
                    known_references.add(id(container))
                    newly_known.append(linear_dependents)

            candidates = {}
            for group in newly_known:
                for variable in group["variables"]:
                    obj = self._variable_lookup[variable]["object"]
                    if obj in connections:
                        candidates[obj] = None
            to_check = list(candidates)

        msg = f"Fluid property presolving finished after {rounds} rounds."
        logger.debug(msg)

    def _presolve_fluid_vectors(self):
        """Resolve the fluid composition of every fluid vector group.

        Per affine group of fluid vectors the specified mass fractions
        of all members are combined: fully determined compositions are
        imposed, otherwise the unspecified fractions become solver
        variables and are registered in the variable space (one column
        per variable fraction).

        Limitations: factors and offsets between the vectors of a group
        are ignored, and a branch of constant composition consisting of
        a single connection is not detected as constant.
        """
        generic_starts = []
        for linear_dependents in self._variable_dependencies:
            reference = linear_dependents["reference"]

            if self._variable_lookup[reference]["property"] != "fluid":
                continue

            all_connections = [
                self._variable_lookup[var]["object"]
                for var in linear_dependents["variables"]
            ]
            reference_container = self._reference_container_lookup[reference]
            reference_conn = all_connections[0]

            fluid_specs = [f for c in all_connections for f in c.fluid.is_set]
            fluid0 = {
                f: value for c in all_connections
                for f, value in c.fluid.val0.items()
            }
            if len(fluid_specs) == 0:

                if len(reference_conn._potential_fluids) > 1:
                    reference_container.is_var = {
                        f for f in reference_conn._potential_fluids
                    }
                    reference_container.val = {
                        f: 1 / len(reference_container.is_var)
                        for f in reference_container.is_var
                    }
                    # load up specification of starting values if any are
                    # available
                    reference_container.val.update(fluid0)
                else:
                    reference_container.val[
                        list(reference_conn._potential_fluids)[0]
                    ] = 1

            elif len(fluid_specs) != len(set(fluid_specs)):
                msg = (
                    "The mass fraction of a single fluid has been been "
                    "specified more than once in the following linear branch "
                    "of connections: "
                    f"{', '.join([c.label for c in all_connections])}."
                )
                raise hlp.TESPyNetworkError(msg)
            else:
                fixed_fractions = {
                    f: c.fluid._val[f]
                    for c in all_connections
                    for f in fluid_specs
                    if f in c.fluid._is_set
                }
                mass_fraction_sum = sum(fixed_fractions.values())
                if mass_fraction_sum > 1 + ERR:
                    msg = (
                        "The mass fraction of fluids within a linear branch "
                        "of connections cannot exceed 1: "
                        f"{', '.join([c.label for c in all_connections])}."
                    )
                    raise ValueError(msg)
                elif mass_fraction_sum < 1 - ERR:
                    # set the fluids with specified mass fraction
                    # remaining fluids are variable, create wrappers for them
                    all_fluids = reference_conn._potential_fluids
                    num_remaining_fluids = len(all_fluids) - len(fixed_fractions)
                    if num_remaining_fluids == 0:
                        msg = (
                            "The specified mass fractions within a linear "
                            "branch of connections sum up to "
                            f"{mass_fraction_sum:.4g} instead of 1: "
                            f"{', '.join([c.label for c in all_connections])}."
                        )
                        logger.warning(msg)
                        variable = set()
                    elif num_remaining_fluids == 1:
                        missing_fluid = list(
                            set(all_fluids) - set(fixed_fractions.keys())
                        )[0]
                        fixed_fractions[missing_fluid] = 1 - mass_fraction_sum
                        variable = set()
                    else:
                        missing_fluids = (
                            set(all_fluids) - set(fixed_fractions.keys())
                        )
                        variable = {f for f in missing_fluids}

                else:
                    # fluid mass fraction is 100 %, all other fluids are 0 %
                    all_fluids = reference_container.val.keys()
                    remaining_fluids = (
                        reference_container.val.keys() - fixed_fractions.keys()
                    )
                    for f in remaining_fluids:
                        fixed_fractions[f] = 0

                    variable = set()

                reference_container.val.update(fixed_fractions)
                reference_container.is_set = {f for f in fixed_fractions}
                reference_container.is_var = variable
                # the remaining share is split evenly as starting value,
                # user provided starting fractions override the split.
                # NOTE: that override has caused convergence issues in
                # some models, e.g. the basic gas turbine tutorial
                num_var = len(variable)
                for f in variable:
                    reference_container.val[f] = (1 - mass_fraction_sum) / num_var
                    if f in fluid0:
                        reference_container.val[f] = fluid0[f]

            if reference_container.is_var and not fluid0:
                generic_starts.append((reference_container, all_connections))

            for fluid in reference_container.is_var:
                reference_container._J_col[fluid] = self.variable_counter
                self.variables_dict[self.variable_counter] = {
                    "obj": reference_container,
                    "variable": "fluid",
                    "fluid": fluid,
                    "_represents": linear_dependents["variables"]
                }
                self.variable_counter += 1

        self._propagate_starting_compositions(generic_starts)

    def _propagate_starting_compositions(self, generic_starts):
        """Replace the even split of the variable mass fractions by the
        composition the source component of a branch suggests.

        A suggestion can build on the starting composition of another
        branch, e.g. in a recycle, so the branches are revisited until the
        suggestions settle.
        """
        for _ in range(len(generic_starts) + 1):
            changed = False
            for container, connections in generic_starts:
                for c in connections:
                    guess = c.source._initial_composition(c)
                    if guess is None:
                        continue
                    guess = {f: max(guess.get(f, 0), 0) for f in container.is_var}
                    total = sum(guess.values())
                    if total <= 0:
                        continue
                    share = 1 - sum(
                        value for f, value in container.val.items()
                        if f not in container.is_var
                    )
                    for f, value in guess.items():
                        value *= share / total
                        if abs(container.val[f] - value) > 1e-6:
                            changed = True
                        container.val[f] = value
                    break
            if not changed:
                break

    def _presolve_linear_dependents(self):
        """Impose user specifications on their affine groups.

        A group with exactly one specified member is known: its
        reference stops being a variable. More than one specification
        inside a group over-determines the group and raises, naming the
        involved variables.
        """
        for linear_dependents in self._variable_dependencies:
            reference = linear_dependents["reference"]

            if self._variable_lookup[reference]["property"] == "fluid":
                continue

            all_containers = [
                self._variable_lookup[var]["object"].get_attr(
                    self._variable_lookup[var]["property"]
                ) for var in linear_dependents["variables"]
            ]

            number_specifications = sum(
                [not c._potential_var for c in all_containers]
            )
            if number_specifications > 1:
                variables_properties = [
                    f"{self._variable_lookup[var]['object'].label} "
                    f"({self._variable_lookup[var]['property']})"
                    for var in linear_dependents["variables"]
                ]
                var_str = ", ".join(variables_properties)
                msg = (
                    "You specified more than one variable within a set of "
                    "linearly dependent variables.\n"
                    f"  Variables:  {var_str}"
                )
                raise hlp.TESPyNetworkError(msg)
            elif number_specifications == 1:
                reference_data = self._variable_lookup[reference]
                reference_container = reference_data["object"].get_attr(
                    reference_data["property"]
                )._reference_container
                reference_container.is_var = False
                if id(reference_container) not in self._presolve_logged_refs:
                    self._presolve_logged_refs.add(id(reference_container))
                    cause_var = next(
                        var for var, container in zip(
                            linear_dependents["variables"], all_containers
                        ) if not container._potential_var
                    )
                    self._record_group_determination(
                        linear_dependents, cause_var
                    )

    def _record_group_determination(self, linear_dependents, cause_var):
        """Log that an affine group left the variable space.

        The record names the member whose specification or presolved value
        determined the group and the variables the group represents. A debug
        message prints it to the solver log.

        Parameters
        ----------
        linear_dependents : dict
            Affine group entry from :code:`self._variable_dependencies`.

        cause_var : int
            Structural column of the member variable that determined the group.
        """
        cause = self._variable_lookup[cause_var]
        cause_container = cause["object"].get_attr(cause["property"])
        represents = [
            (
                self._variable_lookup[var]["object"].label,
                self._variable_lookup[var]["property"],
            )
            for var in linear_dependents["variables"]
        ]
        kind = "specification" if cause_container.is_set else "derived"
        self._presolve_log.append({
            "round": self._presolve_round,
            "kind": kind,
            "object": cause["object"].label,
            "property": cause["property"],
            "represents": represents,
        })
        members = ", ".join(f"{lbl} ({prop})" for lbl, prop in represents)
        source = kind if kind == "specification" else "presolved value"
        msg = (
            f"Presolved {cause['property']} of {members} through the "
            f"{source} at {cause['object'].label}."
        )
        logger.debug(msg)

    def get_presolve_log(self) -> list:
        """Get the presolve determinations in order of occurrence.

        Every record names

        - :code:`round`
        - :code:`kind`:

          - :code:`specification`: a user specification determines its affine
            group,
          - :code:`derived`: a presolved value does
          - :code:`combination`: a connection determines a property from
            specified property combinations),

        - :code:`object`
        - :code:`property`
        - :code:`origins`: the original specifications as (label, parameter)
          pairs that enabled the determination.

        Group records additionally list the member variables :code:`represents`

        Returns
        -------
        list
            List of determination records.
        """
        combination = {}
        group_of = {}
        for record in self._presolve_log:
            if record["kind"] == "combination":
                combination[(record["object"], record["property"])] = record
            else:
                for member in record["represents"]:
                    group_of[member] = record

        def combination_origins(record, seen):
            result = {
                (record["object"], spec) for spec in record["via"]
            }
            for required in record["requires"]:
                result |= member_origins(
                    (record["object"], required), seen
                )
            return result

        def member_origins(member, seen):
            if member in seen:
                return set()
            seen = seen | {member}
            group = group_of.get(member)
            if group is None:
                return {member}
            cause = (group["object"], group["property"])
            if group["kind"] == "specification":
                return {cause}
            if cause in combination:
                return combination_origins(combination[cause], seen)
            return {cause}

        resolved = []
        for record in self._presolve_log:
            entry = dict(record)
            if record["kind"] == "combination":
                origins = combination_origins(record, set())
            else:
                origins = member_origins(
                    (record["object"], record["property"]), set()
                )
            entry["origins"] = sorted(origins)
            resolved.append(entry)
        return resolved

    def _prepare_for_solver(self):
        """Assign the solver variable space and collect the equations.

        Every reference that is still a variable after presolving receives a
        solver column, the network parts contribute their iterated equations
        and incidence, and the solver incidence is attached to the structure
        graph.
        """
        for variable in self._variable_dependencies:
            reference = self._variable_lookup[variable["reference"]]
            represents = variable["variables"]
            if reference["property"] != "fluid":
                self._assign_variable_space(reference, represents)

        eq_counter = 0

        _eq_counter = self._prepare_network_parts(self.network.comps["object"], eq_counter)
        self.num_comp_eq = _eq_counter - eq_counter
        eq_counter = _eq_counter

        _eq_counter = self._prepare_network_parts(self.network.conns["object"], eq_counter)
        self.num_conn_eq = _eq_counter - eq_counter
        eq_counter = _eq_counter

        _eq_counter = self._prepare_network_parts(self.network.user_defined_eq.values(), eq_counter)
        self.num_ude_eq = _eq_counter - eq_counter
        eq_counter = _eq_counter

        self._infer_composition_dependents()

        self.structure_graph.attach_solver_incidence(
            self._incidence_matrix, self.variables_dict
        )

    def _prepare_network_parts(self, parts, eq_counter):
        """Collect the iterated equations and incidence of a group of
        objects.

        Every object numbers its remaining equations against the global
        counter, skipping the equation sets consumed by the affine elimination
        and the presolving (:code:`self._presolved_equations`). The incidence
        rows are assembled from the declared scalar and vector dependents.

        Parameters
        ----------
        parts : iterable
            Connection, component or user defined equation objects.

        eq_counter : int
            Global solver equation number to continue from.

        Returns
        -------
        int
            Solver equation number after the group's equations.
        """
        for obj in parts:
            eq_counter = obj._prepare_for_solver(self._presolved_equations, eq_counter)
            eq_map = {
                eq_num: (obj.label, eq_name)
                for eq_num, eq_name in obj._equation_lookup.items()
            }
            self._equation_lookup.update(eq_map)
            self._equation_obj_lookup.update(
                {eq_num: obj for eq_num in obj._equation_lookup}
            )

            dependents_map = {
                eq_num: [dependent.J_col for dependent in dependents]
                for eq_num, dependents in obj._equation_scalar_dependents_lookup.items()
            }
            self._incidence_matrix.update(dependents_map)

            dependents_map = {
                eq_num: [
                    dependent.J_col[key]
                    for dependent, keys in dependents.items()
                    for key in keys
                ]
                for eq_num, dependents in obj._equation_vector_dependents_lookup.items()
            }
            for eq_num, dependents in dependents_map.items():
                if eq_num in self._incidence_matrix:
                    self._incidence_matrix[eq_num] += dependents

                else:
                    self._incidence_matrix[eq_num] = dependents

        return eq_counter

    def _infer_composition_dependents(self):
        """Complete the incidence by the composition dependence of the fluid
        property equations.

        Every fluid property is a function of pressure, enthalpy and
        composition, but the dependents of most equations only declare
        pressure and enthalpy. An equation listing the pressure or the
        enthalpy of a connection is therefore assumed to depend on all
        variable mass fractions of that connection as well. The assumption
        errs on the safe side: a dependence assumed but not real merges
        blocks and costs derivatives, a real dependence not assumed breaks
        the block order.

        The declared dependents are evaluated as written, not filtered for
        variables: a presolved pressure is not a dependent anymore, while
        the property call on its connection still reads the composition.
        The declared incidence is kept, the flow presolve works on it.
        """
        self._declared_incidence = self._incidence_matrix
        self._inferred_incidence = {}
        for obj in self._all_objects():
            for data in obj.equations.values():
                data._inferred_vector_dependents = None

        if not self._variable_composition():
            return

        self._declared_incidence = {
            row: list(cols) for row, cols in self._incidence_matrix.items()
        }
        owners = {}
        for conn in self.network.conns["object"]:
            if not hasattr(conn, "fluid") or len(conn.fluid.is_var) == 0:
                continue
            for prop in ("p", "h"):
                owners[id(conn.get_attr(prop))] = (
                    conn.fluid._reference_container
                )

        for obj in self._all_objects():
            for data in obj.equations.values():
                if (
                        data.dependents is None or data.constant_deriv
                        or not data.infer_composition
                    ):
                    continue

                dependents = data.dependents(**data.func_params)
                if isinstance(dependents, dict):
                    dependents = dependents["scalars"]
                if len(dependents) == 0:
                    continue
                if not isinstance(dependents[0], list):
                    dependents = [dependents]

                inferred = [{} for _ in range(data.num_eq)]
                for i, variables in enumerate(dependents[:data.num_eq]):
                    declared = data._vector_dependents[i]
                    for variable in variables:
                        container = owners.get(id(variable))
                        if container is None:
                            continue
                        missing = (
                            container.is_var
                            - declared.get(container, set())
                            - inferred[i].get(container, set())
                        )
                        if missing:
                            inferred[i].setdefault(
                                container, set()
                            ).update(missing)

                if not any(inferred):
                    continue

                data._inferred_vector_dependents = inferred
                for i, entries in enumerate(inferred):
                    if not entries:
                        continue
                    eq_num = data._first_eq_index + i
                    columns = [
                        container.J_col[fluid]
                        for container, fluids in entries.items()
                        for fluid in sorted(fluids)
                    ]
                    self._incidence_matrix[eq_num] = (
                        self._incidence_matrix.get(eq_num, []) + columns
                    )
                    self._inferred_incidence[eq_num] = columns

        if self._inferred_incidence:
            equations = ", ".join(
                f"{label}.{self.format_eq_name(name)}"
                for label, name in (
                    self._equation_lookup[eq_num]
                    for eq_num in sorted(self._inferred_incidence)
                )
            )
            msg = (
                "The dependence on the fluid composition is inferred from "
                "the pressure and enthalpy dependents for "
                f"{len(self._inferred_incidence)} equations: {equations}."
            )
            logger.debug(msg)

    def _assign_variable_space(self, reference, represents):
        """Register a variable reference container in the solver space.

        The container receives its jacobian column and the entry records which
        structural variables the column represents.

        Parameters
        ----------
        reference : dict
            Entry of :code:`self._variable_lookup` for the group's reference
            variable, holding the owning object and the property name.

        represents : list
            Structural variable numbers the solver column represents.
        """
        container = reference["object"].get_attr(reference["property"])._reference_container
        if container.is_var:
            container.J_col = self.variable_counter
            self.variables_dict[self.variable_counter] = {
                "obj": container,
                "variable": reference["property"],
                "fluid": None,
                "_represents": represents
            }
            self.variable_counter += 1

    def unload_variables(self):
        """Detach all containers from their reference containers.

        Detaching writes the final value (through factor and offset) back into
        every member container, so the results remain after the shared
        references are released.
        """
        for dependents in self._variable_dependencies:
            for variable_num in dependents["variables"]:
                variable_dict = self._variable_lookup[variable_num]
                variable = variable_dict["object"].get_attr(variable_dict["property"])
                variable.detach()

    def repair_infeasible_seeds(self, seeded):
        """Repair seeded starting values that contradict the specifications.

        The values of a previous solution or an init file can violate the
        temperature conditions of a component after a specification has
        changed. At a violated condition the seeded value that determines
        the temperature of the colder or of the hotter connection moves next
        to the temperature of its counterpart, all other seeds are kept.
        User provided starting values do not move. A violated condition
        without a value to move is logged on debug level.

        Parameters
        ----------
        seeded : list
            Reference containers of the seeded variables.

        Returns
        -------
        int
            Number of repaired conditions.
        """
        seeded = set(seeded)
        user = set()
        for c in self.network.conns["object"]:
            for variable in c.get_variables().values():
                if variable.is_var and variable._val0_user:
                    user.add(variable._reference_container)
        movable = seeded - user

        conditions = [
            (cp, condition)
            for cp in self.network.comps["object"]
            for condition in cp._temperature_conditions()
        ]
        num_repaired = 0
        unresolved = {}
        # a repaired value can be part of the condition of a neighbor
        for _ in conditions:
            unresolved = {}
            moved = False
            for cp, condition in conditions:
                cold_side, hot_side = condition
                colder, T_colder, move_colder, name_colder = cold_side
                hotter, T_hotter, move_hotter, name_hotter = hot_side
                references = {
                    variable._reference_container
                    for variable in (colder.p, colder.h, hotter.p, hotter.h)
                    if variable.is_var
                }
                # an open value is still to be generated: nothing to check
                if not references <= seeded:
                    continue
                try:
                    T_cold = T_colder()
                    T_hot = T_hotter()
                except _PROPERTY_ERRORS:
                    continue
                if not T_hot - T_cold < -TEMPERATURE_CONDITION_TOLERANCE:
                    continue

                repaired = False
                for move, T in (
                        (move_colder, T_hot - TEMPERATURE_CONDITION_MARGIN),
                        (move_hotter, T_cold + TEMPERATURE_CONDITION_MARGIN)
                    ):
                    try:
                        repaired = move(T, movable)
                    except _PROPERTY_ERRORS:
                        continue
                    if repaired:
                        break
                if repaired:
                    moved = True
                    num_repaired += 1
                else:
                    unresolved[(name_colder, name_hotter)] = (cp, T_cold, T_hot)
            if not moved:
                break

        units = self.network.units
        unit = units.default["temperature"]
        for (name_colder, name_hotter), (cp, T_cold, T_hot) in unresolved.items():
            T_cold = units.value_from_SI(T_cold, "K", unit)
            T_hot = units.value_from_SI(T_hot, "K", unit)
            msg = (
                f"{cp.__class__.__name__} {cp.label}: the {name_hotter} "
                f"({T_hot:.1f} {unit}) is below the {name_colder} "
                f"({T_cold:.1f} {unit}) and no starting value of a previous "
                "solution can be moved."
            )
            logger.debug(msg)
        return num_repaired

    def starting_values_inconsistent(self, block, solved):
        """Check the starting values of a block against the previous blocks.

        The starting values are generated once for the complete network. The
        blocks solved first move their variables to the solution, the
        starting values of the following blocks stay. A component of the
        block that declares temperature conditions, i.e. a heat exchanger,
        can then find one of them violated or its heat transfer reversed.
        A contradiction only counts if a value solved by a previous block is
        involved.

        Parameters
        ----------
        block : tespy.solver.decomposition.Block
            Block to check before its solution starts.

        solved : set
            Variable containers solved by the previous blocks.

        Returns
        -------
        bool
            Whether a component of the block contradicts the current values.
        """
        owners = self._block_owners(block)
        for cp in self.network.comps["object"]:
            if cp not in owners:
                continue
            conditions = cp._temperature_conditions()
            if not conditions:
                continue
            is_solved = {
                c: (
                    c.p._reference_container in solved
                    or c.h._reference_container in solved
                )
                for c in cp.inl + cp.outl
            }
            if any(is_solved.values()) and cp._heat_transfer_reversed():
                return True
            for cold_side, hot_side in conditions:
                if not (is_solved[cold_side[0]] or is_solved[hot_side[0]]):
                    continue
                try:
                    difference = hot_side[1]() - cold_side[1]()
                except _PROPERTY_ERRORS:
                    continue
                if difference < -TEMPERATURE_CONDITION_TOLERANCE:
                    return True
        return False

    def regenerate_starting_values(self):
        """Generate the starting values of the unsolved variables again.

        The variables solved by the previous blocks of the block-wise
        solution have no variable status, the starting value generation
        treats them as known values like specifications. Starting values of
        the user, of an init file or of a previous solution stay as well.
        """
        # the flow presolve evaluates the equations on arrays of its own
        names = (
            "residual", "jacobian", "increment", "residual_scales",
            "variable_weights", "increment_filter"
        )
        state = {name: getattr(self, name, None) for name in names}
        # the mass fractions of solved blocks keep their variable status
        solved_fractions = {
            col: hlp.get_variable_value(self.variables_dict[col])
            for col in self._frozen_columns
        }
        self.network._generate_starting_values(self._seeded_starting_values)
        for col, value in solved_fractions.items():
            hlp.set_variable_value(self.variables_dict[col], value)
        for name, value in state.items():
            setattr(self, name, value)

    def starting_temperature_field(self):
        """Reconcile a temperature per connection for the starting values.

        The components provide approximate temperature relations between their
        ports, including the terminal temperature differences of heat
        exchangers - so known temperature levels reach coupled circuits the
        enthalpy relations cannot connect. The known temperatures -
        specifications, values derived from saturation specifications and
        converted fixed states - anchor a least squares problem per connected
        component of that graph; the temperature hints of the component state
        expectations act as soft priors.

        Returns
        -------
        dict
            Map of connections to reconciled temperatures.
        """
        edges = []
        neighbors = {}
        for cp in self.network.comps["object"]:
            for c_from, c_to, offset, weight in cp._initial_temperature_edges():
                edges.append((c_from, c_to, offset, weight))
                neighbors.setdefault(c_from, []).append(c_to)
                neighbors.setdefault(c_to, []).append(c_from)

        fixed = {}
        priors = {}
        for c in self.network.conns["object"]:
            hint = c._temperature_hint()
            if hint is not None:
                fixed[c] = hint
                continue
            state = (
                c._declared_state() if hasattr(c, "_declared_state") else None
            )
            if state is not None and state.get("T") is not None:
                priors[c] = state["T"]

        field = dict(fixed)
        visited = set()
        for start in neighbors:
            if start in visited or start in fixed:
                continue
            component = []
            anchored = False
            stack = [start]
            visited.add(start)
            while stack:
                node = stack.pop()
                component.append(node)
                if node in priors:
                    anchored = True
                for neighbor in neighbors[node]:
                    if neighbor in fixed:
                        anchored = True
                    elif neighbor not in visited:
                        visited.add(neighbor)
                        stack.append(neighbor)

            if not anchored:
                continue

            index = {c: i for i, c in enumerate(component)}
            rows = []
            rhs = []
            for c_from, c_to, offset, weight in edges:
                from_in = c_from in index
                to_in = c_to in index
                if not from_in and not to_in:
                    continue
                row = np.zeros(len(component))
                if from_in and to_in:
                    row[index[c_to]] = 1.0
                    row[index[c_from]] = -1.0
                    residual = offset
                elif to_in:
                    if c_from not in fixed:
                        continue
                    row[index[c_to]] = 1.0
                    residual = offset + fixed[c_from]
                else:
                    if c_to not in fixed:
                        continue
                    row[index[c_from]] = -1.0
                    residual = offset - fixed[c_to]
                rows.append(row * weight)
                rhs.append(residual * weight)

            for c, value in priors.items():
                if c not in index:
                    continue
                row = np.zeros(len(component))
                row[index[c]] = PRIOR_WEIGHT
                rows.append(row)
                rhs.append(value * PRIOR_WEIGHT)

            solution = np.linalg.lstsq(
                np.array(rows), np.array(rhs), rcond=None
            )[0]
            for c, value in zip(component, solution):
                if not np.isnan(value):
                    field[c] = float(value)
        return field

    def propagate_starting_values(self, seeded, props):
        """Propagate starting values through approximate affine relations.

        The components provide rough affine guesses between their inlet and
        outlet properties, mapped into the space of the reference variables
        through the exact affine relations of the variable groups. The
        known values - specified, presolved or one of the passed source
        containers - anchor a least squares problem over every connected
        component of the guess graph, minimizing the sum of the squared
        edge residuals. Along a chain this reproduces the composed guesses,
        between several known values it interpolates, and around a cycle
        the closure residual of the guesses distributes over the edges
        instead of accumulating at an arbitrary meeting point. Returns the
        set of reference containers that received a value; unreached
        variables are left to the local component anchors and generic
        values.
        """
        properties = {}
        known = []
        for sm_col, container in self._reference_container_lookup.items():
            if type(container) == dc_vecvar:
                continue
            prop = self._variable_lookup[sm_col]["property"]
            properties[container] = prop
            if prop in props and not container.is_var:
                known.append(container)

        edges = []
        neighbors = {}
        for cp in self.network.comps["object"]:
            for edge in cp._initial_affine_edges():
                c_from, c_to, factor, offset = edge[:4]
                weight = edge[4] if len(edge) > 4 else 1.0
                ref_from = c_from._reference_container
                ref_to = c_to._reference_container
                if ref_from is None or ref_to is None or ref_from is ref_to:
                    continue
                if (
                        properties.get(ref_from) not in props
                        or properties.get(ref_to) not in props
                    ):
                    continue
                # with member = f * ref + o on both sides, the approximate
                # relation to = factor * from + offset maps to reference space
                a = factor * c_from._factor / c_to._factor
                b = (
                    factor * c_from._offset + offset - c_to._offset
                ) / c_to._factor
                edges.append((ref_from, ref_to, a, b, weight))
                neighbors.setdefault(ref_from, []).append(ref_to)
                neighbors.setdefault(ref_to, []).append(ref_from)

        fixed = {}
        for ref in dict.fromkeys(seeded + known):
            if properties.get(ref) in props and not np.isnan(ref.val_SI):
                fixed[ref] = ref.val_SI

        # the phase expectations of the components act as soft priors: they
        # hold the absolute level where no fixed value reaches, but any
        # real information transported by the edges dominates them
        priors = {}
        if "h" in props:
            for c in self.network.conns["object"]:
                if not hasattr(c, "_state_prior"):
                    continue
                ref = c.h._reference_container
                if (
                        ref is None or not getattr(ref, "is_var", False)
                        or ref in fixed or ref in priors
                    ):
                    continue
                value = c._state_prior()
                if value is not None:
                    priors[ref] = value
                    neighbors.setdefault(ref, [])

        assigned = set()
        visited = set()
        for start in neighbors:
            if start in visited or start in fixed:
                continue
            # collect the connected component of unknowns around this node,
            # the known values act as its boundary
            component = []
            anchored = False
            stack = [start]
            visited.add(start)
            while stack:
                node = stack.pop()
                component.append(node)
                if node in priors:
                    anchored = True
                for neighbor in neighbors[node]:
                    if neighbor in fixed:
                        anchored = True
                    elif neighbor not in visited:
                        visited.add(neighbor)
                        stack.append(neighbor)

            if not anchored:
                continue

            index = {ref: i for i, ref in enumerate(component)}
            rows = []
            rhs = []
            for ref_from, ref_to, a, b, weight in edges:
                from_in = ref_from in index
                to_in = ref_to in index
                if not from_in and not to_in:
                    continue
                row = np.zeros(len(component))
                if from_in and to_in:
                    row[index[ref_to]] = 1.0
                    row[index[ref_from]] = -a
                    residual = b
                elif to_in:
                    if ref_from not in fixed:
                        continue
                    row[index[ref_to]] = 1.0
                    residual = b + a * fixed[ref_from]
                else:
                    if ref_to not in fixed:
                        continue
                    row[index[ref_from]] = -a
                    residual = b - fixed[ref_to]
                rows.append(row * weight)
                rhs.append(residual * weight)

            for ref, value in priors.items():
                if ref not in index:
                    continue
                row = np.zeros(len(component))
                row[index[ref]] = PRIOR_WEIGHT
                rows.append(row)
                rhs.append(value * PRIOR_WEIGHT)

            solution = np.linalg.lstsq(
                np.array(rows), np.array(rhs), rcond=None
            )[0]
            if any(
                np.isnan(value)
                or (properties[ref] in ("p", "m") and value <= 0)
                for ref, value in zip(component, solution)
            ):
                continue
            for ref, value in zip(component, solution):
                ref._val_SI = float(value)
                assigned.add(ref)
        return assigned

    def presolve_flow_variables(self, seeded):
        """Solve the flow variables on the completed property field.

        With pressures and enthalpies frozen at their starting values,
        the structural equations determining the flows - mass balances,
        energy balances, heat and power specifications, energy connector
        and bus balances - are linear in the mass and energy flow
        variables. A single newton step restricted to those variables
        therefore solves them with respect to the guessed property field,
        replacing the random mass flow starting values by consistent
        levels and branch ratios. Seeded values stay untouched.

        Equations depending on mass and energy flows only (e.g. the mass
        balances of nodes) are exact and dominate that step, equations
        evaluated on the guessed field only enter a least squares compromise
        and no mass flow may drop below a tenth of its current value. Energy
        balances whose mass flow coefficients, the enthalpy differences, are
        flat on the guessed field carry no information on the flow and are left
        out: the flows they would determine keep their propagated level instead
        of being extrapolated. Component, connection and user defined equations
        are treated alike; each object is evaluated on its own, so an equation
        failing on the guessed values only drops its own rows.

        Returns the number of updated variables.
        """
        # a flow without variable status is solved already by a previous
        # block of the block-wise solution
        columns = [
            key for key, data in self.variables_dict.items()
            if data["variable"] in ("m", "E") and data["obj"] not in seeded
            and data["obj"].is_var
        ]
        if not any(
                self.variables_dict[col]["variable"] == "m"
                for col in columns
            ):
            return 0

        column_set = set(columns)
        # the frozen property field only reconciles pressures and enthalpies
        # equations depending on a guessed fluid composition (e.g. combustion
        # stoichiometry and energy balances) would inject arbitrary flow
        # information and are left to the solver
        fluid_columns = set()
        for data in self.variables_dict.values():
            if data["variable"] == "fluid":
                fluid_columns.update(data["obj"].J_col.values())
        rows = [
            row for row, cols in self._declared_incidence.items()
            if not column_set.isdisjoint(cols)
            and fluid_columns.isdisjoint(cols)
        ]
        flow_only_rows = {
            row for row in rows if self._is_flow_only_row(row)
        }
        # approximate relations between the flows complement the retained rows
        # where the physical relation cannot enter the presolve, e.g. the air
        # to fuel proportion of combustion components. Without them the least
        # squares would pick an arbitrary split of the respective total mass
        # balance. They apply even when no physical row was retained at all,
        # e.g. all of them consumed by the structural presolve.
        values = np.array([
            self.variables_dict[col]["obj"]._val_SI for col in columns
        ])
        col_index = {col: idx for idx, col in enumerate(columns)}
        mass_flow_cols = np.array([
            self.variables_dict[col]["variable"] == "m" for col in columns
        ])
        relation_rows = []
        relation_rhs = []
        for cp in self.network.comps["object"]:
            for relation in cp._initial_flow_relations():
                row = np.zeros(len(columns))
                rhs_value = 0.0
                for container, coefficient in relation.items():
                    reference = container._reference_container
                    if reference is None:
                        reference = container
                        factor, offset = 1.0, 0.0
                    else:
                        factor = container._factor
                        offset = container._offset
                    rhs_value -= coefficient * offset
                    if reference.is_var and reference.J_col in col_index:
                        row[col_index[reference.J_col]] += coefficient * factor
                    else:
                        # presolved and seeded flows are known values
                        rhs_value -= coefficient * factor * reference._val_SI
                if np.any(row):
                    relation_rows.append(row)
                    relation_rhs.append(rhs_value - row @ values)

        num = 0
        if rows or relation_rows:
            num = self._presolve_flow_step(
                columns, values, rows, flow_only_rows, mass_flow_cols,
                relation_rows, relation_rhs
            )
        return num

    def _is_flow_only_row(self, row):
        """Whether an equation depends on mass and energy flow variables only,
        e.g. the mass balance of a node, a power bus balance or a heat
        specification with known enthalpies. With pressures and enthalpies
        frozen such an equation carries no error of the guessed property
        field, it is exact information on the flows."""
        cols = self._declared_incidence.get(row, [])
        return len(cols) > 0 and all(
            self.variables_dict[col]["variable"] in ("m", "E") for col in cols
        )

    def _presolve_flow_step(
            self, columns, values, rows, flow_only_rows, mass_flow_cols,
            relation_rows, relation_rhs):
        """Newton step for flow variables :py:meth:`presolve_flow_variables`."""
        matrix = np.zeros((0, len(columns)))
        rhs = np.zeros(0)
        flow_only = np.zeros(0, dtype=bool)
        if rows:
            # fresh solver arrays for a single evaluation of the equations
            n = self.variable_counter
            self.residual = np.zeros(n)
            self.jacobian = np.zeros((n, n))
            self.increment = np.ones(n)
            self.residual_scales = np.ones(n)
            self.variable_weights = np.ones(n)
            self.increment_filter = np.absolute(self.increment) < ERR ** 2

            # evaluate residuals and Jacobian object by object
            objects = {
                id(self._equation_obj_lookup[row]):
                    self._equation_obj_lookup[row]
                for row in rows
            }
            failed = set()
            for key, obj in objects.items():
                try:
                    self._solve_equations(objects=[obj])
                except Exception as e:
                    msg = (
                        f"Flow presolve leaves out the equations of "
                        f"{obj.label}, their evaluation on the starting "
                        f"values failed: {e}"
                    )
                    logger.debug(msg)
                    failed.add(key)

            # linearized system of the rows evaluated successfully
            rows = [
                row for row in rows
                if id(self._equation_obj_lookup[row]) not in failed
                and np.isfinite(self.residual[row])
                and np.isfinite(self.jacobian[row, columns]).all()
            ]
            matrix = self.jacobian[np.ix_(rows, columns)]
            rhs = -self.residual[rows]
            flow_only = np.array(
                [row in flow_only_rows for row in rows], dtype=bool
            )
            # the mass flow coefficients of an energy balance are enthalpy
            # differences: a flat one (the propagation copied the enthalpy
            # through that stream, or the temperature field guessed a few
            # Kelvin) makes the flow of the other streams towards zero. This
            # row is dropped and the flows keep their propagated level
            incident = np.array([
                [col in self._declared_incidence[row] for col in columns]
                for row in rows
            ], dtype=bool).reshape(len(rows), len(columns))
            incident_m = incident & mass_flow_cols
            coefficients = np.where(incident_m, np.abs(matrix), np.inf)
            # a row defining an energy flow (E = m * dh) stays: a small
            # enthalpy difference means a small energy flow there and does not
            # extrapolate the mass flow
            defines_energy_flow = (incident & ~mass_flow_cols).any(axis=1)
            flat = (
                incident_m.any(axis=1) & ~defines_energy_flow
                & (coefficients.min(axis=1) < FLAT_ENTHALPY_DIFFERENCE)
            )
            # a row proportional to a single flow, e.g. the energy balance of
            # an internal heat exchanger carrying the same mass flow on both
            # sides (homogeneous), only holds for a zero flow unless the
            # guessed enthalpies balance exactly
            linear_part = matrix @ values
            homogeneous = (
                (incident.sum(axis=1) == 1)
                & (np.abs(-rhs - linear_part) <= 1e-6 * np.abs(linear_part))
            )
            # rows the components leave out on the guessed property field
            ignored = set()
            for cp in self.network.comps["object"]:
                ignored.update(cp._flow_presolve_ignored_rows())
            component_ignored = np.array(
                [row in ignored for row in rows], dtype=bool
            )
            # rows of the physical equations entering the least squares
            keep = flow_only | ~(flat | homogeneous | component_ignored)
            # report the left out rows
            for row, is_flat, is_homogeneous, is_component_ignored in zip(
                    rows, flat, homogeneous, component_ignored
                ):
                if (
                        (is_flat or is_homogeneous or is_component_ignored)
                        and row not in flow_only_rows
                    ):
                    label, name = self._equation_lookup[row]
                    if is_flat:
                        reason = "flat enthalpy difference"
                    elif is_homogeneous:
                        reason = "proportional to a single flow"
                    else:
                        reason = "left out by its component on the guessed field"
                    logger.debug(
                        f"Flow presolve leaves out {label}.{name}: {reason}."
                    )
            matrix, rhs = matrix[keep], rhs[keep]
            flow_only = flow_only[keep]

        # append the approximate relations between flows
        if relation_rows:
            matrix = np.vstack([matrix] + relation_rows)
            rhs = np.append(rhs, relation_rhs)
            flow_only = np.append(
                flow_only, np.zeros(len(relation_rows), dtype=bool)
            )
        num_physical_rows = matrix.shape[0] - len(relation_rows)

        # normalization to cope with different magnitudes
        norms = np.linalg.norm(matrix, axis=1)
        # rows with any nonzero coefficient, physical and relation rows
        keep = norms > 0
        if not keep.any():
            return 0
        matrix = matrix[keep] / norms[keep, None]
        rhs = rhs[keep] / norms[keep]
        flow_only = flow_only[keep]

        # relations outweigh the physical rows of the guessed field
        relation_weight = 10.0
        is_relation = np.arange(len(keep))[keep] >= num_physical_rows
        matrix[is_relation] *= relation_weight
        rhs[is_relation] *= relation_weight

        # solve the weighted, bounded least squares
        delta = self._bounded_flow_step(
            columns, values, matrix, rhs, flow_only
        )
        if delta is None or not np.isfinite(delta).all():
            return 0
        # deliberately stay short of the exact solution of the linearized
        # system to avoid linear dependent Jacobian
        delta *= 0.9

        # apply the step to the flow variables
        for col, increment in zip(columns, delta):
            data = self.variables_dict[col]
            value = data["obj"]._val_SI + float(increment)
            # prevent negative mass flow
            if (
                    data["variable"] == "m" and data["obj"]._val_SI > 0
                    and value <= 0
                ):
                value = data["obj"]._val_SI * 0.1
            data["obj"]._val_SI = value
        return len(columns)

    def _bounded_flow_step(self, columns, values, matrix, rhs, flow_only):
        """Least squares step on the flow variables.

        Rows that depend on mass and energy flows only are exact and enter with
        a large weight, the rows involving the guessed property field as they
        are. A mass flow may not drop below a tenth of its current value: an
        energy row inconsistent with the guessed field (e.g. a mixing outlet
        enthalpy outside the range of its inlets) would otherwise drive the
        flow negative, with the bound the remaining rows still set the flow
        level.

        The bounded least squares uses the BVLS method: the system is small
        and dense, and the iterations of BVLS are bounded. The default TRF
        method can loop forever on a nearly singular system, in which its
        backtracking line search shrinks the step length to zero without
        ever accepting a step.
        """
        weight = np.where(flow_only, 100.0, 1.0)
        lower = np.array([
            -0.9 * value
            if self.variables_dict[col]["variable"] == "m" and value > 0
            else -np.inf
            for col, value in zip(columns, values)
        ])
        upper = np.full(len(columns), np.inf)
        try:
            result = lsq_linear(
                matrix * weight[:, None], rhs * weight, bounds=(lower, upper),
                method="bvls"
            )
        except (ValueError, np.linalg.LinAlgError):
            return None
        return result.x

    def check_determination(self):
        r"""Check, if the number of supplied parameters is sufficient."""
        _hint = (
            "\nInspect the problem with\n"
            "  - nw.print_structural_analysis() for the over- or "
            "under-determined part of the model,\n"
            "  - nw.print_variables() and nw.print_equations() for the "
            "variables and equations that are present,\n"
            "  - nw.print_equations_with_dependents() for the variables "
            "each equation depends on,\n"
            "  - nw.print_incidence_matrix() for a compact overview."
        )
        n = self.num_comp_eq + self.num_conn_eq + self.num_ude_eq
        _reduction = (
            f"\nThe original problem holds {self.num_original_variables} "
            f"variables, {self.num_specified_variables} directly specified, "
            f"and {self.num_original_equations} equations. "
            f"Presolving consumed {len(self._presolved_equations)} equations "
            f"and reduced the problem to {self.variable_counter} variables "
            f"and {n} equations."
        )
        if n > self.variable_counter:
            msg = (
                f"You have provided too many parameters: {self.variable_counter} "
                f"required, {n} supplied. Aborting calculation!{_reduction}"
                f"{self._structural_summary()}{_hint}"
            )
            logger.error(msg)
            self.status = 12
            raise hlp.TESPyNetworkError(msg)
        elif n < self.variable_counter:
            msg = (
                f"You have not provided enough parameters: {self.variable_counter} "
                f"required, {n} supplied. Aborting calculation!{_reduction}"
                f"{self._structural_summary()}{_hint}"
            )
            logger.error(msg)
            self.status = 11
            raise hlp.TESPyNetworkError(msg)

    def no_progress_message(self):
        jump_hint = self._jump_hint()
        if jump_hint:
            return f"The calculation did not converge. {jump_hint}"
        return (
            "The calculation did not converge, the last scaled residual is "
            "{:.2e}{}.".format(
                self.scaled_residual().max(), self._worst_equation_hint()
            ) +
            "\nPossible reasons include:\n"
            " - fluid properties moving outside the valid range of the "
            "property database (consider adjusting p_range or h_range),\n"
            " - an impossible constraint that can never be satisfied \n"
            " - bad starting values causing the Newton solver to diverge.\n"
            "Use nw.print_residuals() to identify which equations have "
            "the largest residuals."
        )

    @property
    def paused(self):
        """Whether the solution process is paused at a failed block."""
        return self._paused_driver is not None

    def _release_pause(self):
        if self._paused_driver is not None:
            self._paused_driver._unfreeze()
            self._paused_driver = None

    def solve_loop(self, max_iter, min_iter, use_cuda, robust_relax,
                   oscillation_damping, iterinfo, print_results=True,
                   block_solve=False, pause_on_block_failure=None,
                   line_search="always",
                   increment_filter=INCREMENT_FILTER_RTOL,
                   block_solve_fluid_composition=True,
                   skip_fallbacks=None):
        r"""Loop of the newton algorithm."""
        if line_search not in ("off", "stagnation", "always"):
            msg = (
                "The line_search option must be one of 'off', 'stagnation' "
                f"or 'always', got {line_search!r}."
            )
            raise ValueError(msg)
        if increment_filter is not None and not 0 <= increment_filter < 1:
            msg = (
                "The increment_filter option must be None or a relative "
                f"increment in [0, 1), got {increment_filter!r}."
            )
            raise ValueError(msg)
        self.line_search = line_search
        self.increment_filter_rtol = increment_filter
        self._line_search_active = line_search == "always"
        self.max_iter = max_iter
        self.min_iter = min_iter
        self.use_cuda = use_cuda
        self.robust_relax = robust_relax
        self.oscillation_damping = oscillation_damping
        self._auto_damping = False
        self.fallback_used = False

        if self._paused_driver is not None:
            driver = self._paused_driver
            if pause_on_block_failure is not None:
                driver.pause_on_block_failure = pause_on_block_failure
            if skip_fallbacks is not None:
                driver.skip_fallbacks = skip_fallbacks
            self.start_time = time()
            driver.resume(iterinfo, print_results)
            self.end_time = time()
            return

        variable_composition = self._variable_composition()
        self._composition_derivatives = (
            variable_composition and block_solve
            and block_solve_fluid_composition
        )
        self._frozen_columns = set()
        if (
                block_solve and variable_composition
                and not block_solve_fluid_composition
            ):
            msg = (
                "The fluid composition is part of the variable space, "
                "solving the full system simultaneously."
            )
            logger.info(msg)
            block_solve = False
        if pause_on_block_failure and not block_solve:
            msg = (
                "Pausing on a failed block is not possible for the "
                "simultaneous solution, the option has no effect."
            )
            logger.info(msg)
        if skip_fallbacks and not block_solve:
            msg = (
                "The simultaneous solution has no fallbacks to skip, the "
                "option has no effect."
            )
            logger.info(msg)

        n = self.variable_counter
        self._incidence_matrix_dense = np.zeros((n, n))
        for row, cols in self._jacobian_incidence().items():
            self._incidence_matrix_dense[row, cols] = 1

        # parameter definitions
        self.residual_history = np.array([])
        self.residual = np.zeros([self.variable_counter])
        self.increment = np.full(self.variable_counter, np.inf)
        self.jacobian = np.zeros((self.variable_counter, self.variable_counter))
        self.residual_scales = np.ones([self.variable_counter])
        self.variable_weights = np.ones([self.variable_counter])
        self._prev_residual = None

        self.start_time = time()

        if block_solve:
            BlockDriver(
                self, pause_on_block_failure=bool(pause_on_block_failure),
                skip_fallbacks=bool(skip_fallbacks)
            ).solve(iterinfo, print_results)
        else:
            self._solve_simultaneous(iterinfo, print_results)

        self.end_time = time()

    def _solve_simultaneous(self, iterinfo, print_results=True):
        """Solve the full system as a single block."""
        block = self._full_block()
        self.status = NewtonStrategy().solve(
            self, block, iterinfo, print_results
        )
        self.residual_history = np.append(
            self.residual_history, block.residual_history
        )
        self.end_time = time()
        if iterinfo:
            self._print_iterinfo_tail(print_results)

    def _variable_composition(self):
        return any(
            data["variable"] == "fluid" for data in self.variables_dict.values()
        )

    def _jacobian_incidence(self):
        # the inferred composition dependence enters the structure always,
        # but the jacobian only when its derivatives are computed
        if self._composition_derivatives:
            return self._incidence_matrix
        return self._declared_incidence

    def _full_block(self):
        """The full equation system in the shape of a decomposition block."""
        n = self.variable_counter
        return Block(
            id=-1, kind="full", equations=list(range(n)),
            variables=list(range(n))
        )

    def _all_objects(self):
        return (
            self.network.comps["object"].tolist()
            + self.network.conns["object"].tolist()
            + list(self.network.user_defined_eq.values())
        )

    def _block_owners(self, block):
        """Objects owning the equations or the variables of a block."""
        owners = {self._equation_obj_lookup[eq] for eq in block.equations}
        for col in block.variables:
            for sm_col in self.variables_dict[col]["_represents"]:
                owners.add(self._variable_lookup[sm_col]["object"])
        return owners

    def _reset_attempt_state(self, variables=None):
        """Fresh solver state for a solution attempt of a block or the full
        system. The increment is seeded with infinity for all variables so no
        increment filter suppresses the first derivative evaluation: the
        residual scales use the full jacobian rows of the block's equations,
        so the derivatives with respect to the variables of other blocks
        must be current as well."""
        self.increment = np.full(self.variable_counter, np.inf)
        self._prev_residual = None
        self._auto_damping = False
        self._jumping_equations = []
        self._line_search_active = self.line_search == "always"
        self._rescue_iterations = 0
        self._reset_best_state()

    def _fallback_available(self):
        return (
            self.line_search == "stagnation" and not self._line_search_active
        )

    def _accepts(self, history, variables=None):
        """Convergence acceptance on the scaled residual history.

        At least one newton update must have been applied before the
        residual evaluation. A deeply converged residual is accepted right
        away (exactly solved blocks), otherwise two consecutive small
        residuals are required, forcing another newton iteration while
        convergence is still in progress. The increment must be small as
        well, but it does not need to be that small.
        """
        if self.iter < max(1, self.min_iter - 1):
            return False
        deep = history[-1] < SCALED_RESIDUAL_TOLERANCE ** 2
        confirmed = (
            len(history) >= 2 and max(history[-2:]) < SCALED_RESIDUAL_TOLERANCE
        )
        if not (deep or confirmed):
            return False
        increment = self.increment
        weights = self.variable_weights
        if variables is not None:
            increment = increment[variables]
            weights = weights[variables]
        return bool(
            (np.abs(increment) / weights < SCALED_INCREMENT_TOLERANCE).all()
        )

    def _slopes_confirmed(self, equations=None):
        """Whether the variables can close the equations as the scaled
        residuals claim.

        A scaled residual below the tolerance states that a relative change
        of the variables by the tolerance closes the equation. A derivative
        reaching across a jump of the residual inflates the scale and makes
        any residual look small. The change is therefore applied to the
        variables: next to a jump the residual does not respond, or by far
        more than expected. The side with the larger response counts, at a
        kink the residual can be constant on the other one. The variables
        are changed in the order of their influence until the response closes
        the equation. Residuals below the tolerance on the smallest possible
        scale are not checked.
        """
        self._jumping_equations = []
        rows = (
            np.arange(self.variable_counter) if equations is None
            else np.asarray(equations)
        )
        rows = rows[np.abs(self.residual[rows]) > SCALED_RESIDUAL_TOLERANCE]
        if len(rows) == 0:
            return True

        residual = self.residual.copy()
        required = np.abs(residual) / SLOPE_CHECK_FACTOR
        allowed = (
            self.residual_scales * SCALED_RESIDUAL_TOLERANCE
            * SLOPE_CHECK_FACTOR
        )
        for row in rows:
            objects = [self._equation_obj_lookup[row]]
            influence = np.abs(self.jacobian[row]) * self.variable_weights
            columns = np.argsort(-influence, kind="stable")
            response = 0.0
            try:
                self._solve_equations(objects, residual_only=True)
                current = self.residual[row]
                for col in columns[:np.count_nonzero(influence)]:
                    response += self._residual_response(
                        objects, row, col, current, required[row] - response
                    )
                    if response >= required[row]:
                        break
            except hlp.TESPyNetworkError:
                raise
            except Exception:
                # the last increment left the range of the fluid properties
                response = np.inf
            if not required[row] <= response <= allowed[row]:
                self._jumping_equations.append(int(row))

        self.residual = residual
        return not self._jumping_equations

    def _residual_response(self, objects, row, col, current, required):
        """Largest change of a residual, when the variable changes by the
        relative acceptance tolerance in either direction."""
        data = self.variables_dict[col]
        value = hlp.get_variable_value(data)
        step = SCALED_RESIDUAL_TOLERANCE * self.variable_weights[col]
        response = 0.0
        for trial in (value + step, value - step):
            try:
                hlp.set_variable_value(data, trial)
                self._solve_equations(objects, residual_only=True)
                response = max(response, abs(self.residual[row] - current))
            except hlp.TESPyNetworkError:
                raise
            except Exception:
                # one side is sufficient at the edge of the property range
                continue
            finally:
                hlp.set_variable_value(data, value)
            if response >= required:
                break
        return response

    def _jump_hint(self):
        """Name the equations whose residual jumps at the current state."""
        if not self._jumping_equations:
            return ""
        labels = ", ".join(
            f"{obj.label if hasattr(obj, 'label') else obj}: "
            f"{self.format_eq_name(name)}"
            for obj, name in self._get_equations_by_number(
                self._jumping_equations
            ).values()
        )
        return (
            f"The residual of the following equation(s) jumps close to the "
            f"current state: {labels}. The specified value may lie inside of "
            "the gap, change the specification or the starting values."
        )

    def _stagnating(self, history):
        """The scaled residual has not dropped by 5 % over the last three
        iterations of a long iteration."""
        return (
            self.iter > 40 and len(history) >= 4
            and all(h >= history[-3] * 0.95 for h in history[-4:])
            and history[-1] >= history[-2] * 0.95
        )

    def _print_iterinfo_head(self, print_results=True):
        """Print head of convergence progress."""
        # Start with defining the format here
        self.iterinfo_fmt = ' {iter:5s} | {residual:10s} | {progress:10s} '
        self.iterinfo_fmt += '| {massflow:10s} | {pressure:10s} | {enthalpy:10s} '
        self.iterinfo_fmt += '| {fluid:10s} | {energy:10s} | {component:10s} '
        # Use the format to create the first logging entry
        msg = self.iterinfo_fmt.format(
            iter='iter',
            residual='residual',
            progress='progress',
            massflow='massflow',
            pressure='pressure',
            enthalpy='enthalpy',
            fluid='fluid',
            energy='energy',
            component='component'
        )
        logger.progress(0, msg)
        msg2 = '-' * 7 + '+------------' * 8

        logger.progress(0, msg2)
        if print_results and not logger.console_logging_enabled():
            print(f"\n{msg}\n{msg2}")

    def _print_iterinfo_body(self, print_results=True):
        """Print convergence progress."""
        m = [k for k, v in self.variables_dict.items() if v["variable"] == "m"]
        p = [k for k, v in self.variables_dict.items() if v["variable"] == "p"]
        h = [k for k, v in self.variables_dict.items() if v["variable"] == "h"]
        fl = [k for k, v in self.variables_dict.items() if v["variable"] == "fluid"]
        e = [k for k, v in self.variables_dict.items() if v["variable"] == "E"]
        cp = [k for k in self.variables_dict if k not in m + p + h + fl + e]

        iter_str = str(self.iter + 1)
        residual_norm = self.scaled_residual().max()
        residual = 'NaN'
        progress = 'NaN'
        massflow = 'NaN'
        pressure = 'NaN'
        enthalpy = 'NaN'
        fluid = 'NaN'
        energy = 'NaN'
        component = 'NaN'

        progress_val = -1

        if not np.isnan(residual_norm):
            residual = '{:.2e}'.format(residual_norm)

            if not self.lin_dep:
                massflow = '{:.2e}'.format(norm(self.increment[m]))
                pressure = '{:.2e}'.format(norm(self.increment[p]))
                enthalpy = '{:.2e}'.format(norm(self.increment[h]))
                fluid = '{:.2e}'.format(norm(self.increment[fl]))
                energy  = '{:.2e}'.format(norm(self.increment[e]))
                component  = '{:.2e}'.format(norm(self.increment[cp]))

            # 0 % at a scaled residual of 1 (variables off by their own
            # magnitude), 100 % at the acceptance tolerance
            if residual_norm > np.finfo(float).eps * 100:
                progress_scaled = (
                    math.log(max(residual_norm, SCALED_RESIDUAL_TOLERANCE))
                    / math.log(SCALED_RESIDUAL_TOLERANCE)
                )
                progress_val = int(max(0, min(1, progress_scaled)) * 100)
            else:
                progress_val = 100

            progress = '{:d} %'.format(progress_val)

        msg = self.iterinfo_fmt.format(
            iter=iter_str,
            residual=residual,
            progress=progress,
            massflow=massflow,
            pressure=pressure,
            enthalpy=enthalpy,
            fluid=fluid,
            energy=energy,
            component=component
        )
        logger.progress(progress_val, msg)
        if print_results and not logger.console_logging_enabled():
            print(msg)

    def _print_iterinfo_tail(self, print_results=True):
        """Print tail of convergence progress."""
        num_iter = self.iter + 1
        clc_time = self.end_time - self.start_time
        num_ips = num_iter / clc_time if clc_time > 1e-10 else np.inf
        msg = '-' * 7 + '+------------' * 7
        logger.progress(100, msg)
        msg = (
            "Total iterations: {0:d}, Calculation time: {1:.2f} s, "
            "Iterations per second: {2:.2f}"
        ).format(num_iter, clc_time, num_ips)
        logger.debug(msg)
        if print_results and not logger.console_logging_enabled():
            print(msg)
        return

    def _fill_jacobian_surrogates(self, equations=None, variables=None):
        """Restore invertibility for all-zero rows and find better steps.

        For each row that is entirely zero but expected to have non-zero
        entries (per the incidence matrix), inserts 1 in the expected positions
        so the Jacobian can be inverted for all other variables.
        Subsequently searches value of associated variable(s) to find the
        increment for the affected variable(s) that reduces that equation's
        residual.

        Returns a dict {col: step} of increment overrides to apply after the
        inversion.
        """
        overrides = {}
        if equations is None:
            zero_rows = self._check_all_zero_rows(self.jacobian)
            columns = None
        else:
            # in the restricted case only the block's columns matter: both
            # the zero row check and the surrogate placeholders must ignore
            # other columns, otherwise a stale placeholder of a non block
            # column masks the all-zero row in subsequent iterations
            zero_rows = [
                row for row in equations
                if not self.jacobian[row, variables].any()
            ]
            columns = set(variables)
        for row in zero_rows:
            for col in self._jacobian_incidence().get(row, []):
                if columns is not None and col not in columns:
                    continue
                if self.jacobian[row, col] == 0.0:
                    self.jacobian[row, col] = 1.0
                    step = search_reducing_step(self, row, col)
                    if step is not None:
                        overrides[col] = step
        return overrides

    def _singular_step(self, equations=None, variables=None):
        """Damped least squares increment for a singular jacobian.

        A singular Jacobian in the middle of the iteration is mostly caused by
        temperature based equations (terminal temperature differences,
        referenced temperatures) losing their enthalpy derivative because a
        port moved into the two phase region. The damped step stays defined
        for a singular matrix, the iteration returns to plain newton steps as
        soon as the Jacobian is regular.

        Returns whether an increment was computed, applying it is left to
        the caller so it takes the same route as a newton step. The number
        of such steps per solution attempt is limited by
        :code:`SINGULAR_RESCUE_ITERATIONS`.
        """
        if (
                not self.singular_rescue
                or self._rescue_iterations >= SINGULAR_RESCUE_ITERATIONS
            ):
            return False
        # a structurally singular problem cannot be rescued numerically, its
        # diagnosis needs the unmodified first iteration. The blocks of the
        # decomposition have full structural rank
        if (
                equations is None and self.iter == 0
                and self.decompose().defective_blocks
            ):
            return False
        self._rescue_iterations += 1
        if not self._damped_least_squares_step(equations, variables):
            return False
        self.lin_dep = False
        msg = (
            "Singular jacobian: continuing with a damped least squares step "
            "from the current iterate."
        )
        logger.debug(msg)
        return True

    def _scaled_system(self, equations=None, variables=None):
        """Jacobian and negative residual of the full or a block system,
        equilibrated by the largest entry of every row and column. Returns
        the scaled matrix, the scaled right hand side and the column scales
        mapping a solution back to the increment."""
        if equations is None:
            jacobian = self.jacobian
            residual = self.residual
        else:
            jacobian = self.jacobian[np.ix_(equations, variables)]
            residual = self.residual[equations]
        row_scales = np.abs(jacobian).max(axis=1)
        row_scales[row_scales == 0] = 1.0
        J_eq = jacobian / row_scales[:, None]
        col_scales = np.maximum(np.abs(J_eq).max(axis=0), 1e-10)
        return J_eq / col_scales[None, :], -residual / row_scales, col_scales

    def _damped_least_squares_step(self, equations=None, variables=None):
        """
        Increment calculated by Levenberg-Marquardt step on the scaled system.
        """
        J_sc, r_eq, col_scales = self._scaled_system(equations, variables)
        normal = J_sc.T @ J_sc
        damping = SINGULAR_RESCUE_DAMPING * max(np.trace(normal) / len(normal), 1e-12)
        try:
            step = np.linalg.solve(
                normal + damping * np.eye(len(normal)), J_sc.T @ r_eq
            )
        except np.linalg.LinAlgError:
            return False
        increment = step / col_scales
        if not np.isfinite(increment).all():
            return False
        if equations is None:
            self.increment = increment
        else:
            self.increment = np.zeros(self.variable_counter)
            self.increment[variables] = increment
        return True

    @staticmethod
    def _solve_linear_system(matrix, rhs):
        """Solve the scaled linear system, raise if it is singular.

        An exact zero pivot depends on the order of rows and columns and is
        not reported on every platform (e.g. WebAssembly). The matrix is
        therefore also singular, if its condition number reaches the
        round-off level or the solution is not finite.
        """
        lu, pivots, info = dgetrf(matrix)
        if info == 0:
            rcond, _ = dgecon(lu, np.abs(matrix).sum(axis=0).max())
            if rcond > SINGULAR_RCOND:
                solution, info = dgetrs(lu, pivots, rhs)
                if info == 0 and np.isfinite(solution).all():
                    return solution
        raise np.linalg.LinAlgError("Singular matrix")

    def _invert_jacobian(self, equations=None, variables=None):
        """Compute Newton step and store result in self.increment."""
        self.lin_dep = False
        self.increment = self.residual * 0
        if len(self.variables_dict) == 0:
            return

        self._check_residual_and_jacobian_for_nan(equations)

        overrides = self._fill_jacobian_surrogates(equations, variables)

        try:
            if self.use_cuda and equations is None:
                self.increment = cu.asnumpy(cu.dot(
                    cu.linalg.inv(cu.asarray(self.jacobian)),
                    -cu.asarray(self.residual)
                ))
            else:
                J_sc, r_eq, col_scales = self._scaled_system(
                    equations, variables
                )
                increment = self._solve_linear_system(J_sc, r_eq) / col_scales
                if equations is None:
                    self.increment = increment
                else:
                    self.increment[variables] = increment
        except np.linalg.LinAlgError:
            self.lin_dep = True
            return

        for col, step in overrides.items():
            self.increment[col] = step

    def _check_residual_and_jacobian_for_nan(self, equations=None):
        """Raise an informative error if a NaN or inf entry is found.

        NaN or inf in the residual or Jacobian breaks the whole solution vector
        This helps to identify the respective equation and prevents surfacing
        of a otherwise difficult to understand error masses downstream.
        """
        if equations is None:
            nan_rows = set(np.where(~np.isfinite(self.residual))[0])
            nan_rows |= set(np.where(~np.isfinite(self.jacobian).any(axis=1))[0])
        else:
            nan_rows = {
                row for row in equations
                if not np.isfinite(self.residual[row])
                or not np.isfinite(self.jacobian[row]).any()
            }
        if len(nan_rows) == 0:
            return

        eq_str = ", ".join(
            f"{lbl}.{self.format_eq_name(eq_name)}"
            for lbl, eq_name in self._get_equations_by_number(nan_rows).values()
        )
        msg = (
            "The residual or one of the partial derivatives of the following "
            f"equation(s) is NaN or inf: {eq_str}. Please check the inputs to "
            "and the implementation of these equations."
        )
        logger.error(msg)
        raise hlp.TESPyNetworkError(msg)

    def _diagnose_singularity(self):
        """Build singularity_msg after a failed matrix solve."""
        if self.iter == 0 and self.decompose().defective_blocks:
            self.singularity_msg = (
                "Detected singularity in Jacobian matrix. This "
                "singularity is caused by the structure of your problem "
                "and NOT a numerical issue. Double check your setup."
                f"{self._structural_summary()}\nUse "
                "nw.print_structural_analysis() for the affected equations "
                "and variables.\n"
            )
            self._find_linear_dependencies(self.jacobian)
            return

        # the numerical rank of the incidence pattern is below its term rank
        # (the matching above) if equations share identical dependency
        # patterns: no structural defect, but a singular jacobian then points
        # at the parametrization rather than at missing derivatives
        if (
                self.iter == 0
                and np.linalg.matrix_rank(self._incidence_matrix_dense)
                < self._incidence_matrix_dense.shape[0]
            ):
            self.singularity_msg = (
                "Detected singularity in Jacobian matrix. This singularity "
                "is most likely caused by the parametrization of your "
                "problem and NOT a numerical issue. Double check your "
                "setup.\n"
            )
            self._find_linear_dependencies(self.jacobian)
            return

        expected_entries = self._incidence_matrix_dense.astype(bool)
        actual_entries = self.jacobian.astype(bool)
        rows, cols = np.where(expected_entries != actual_entries)

        missing_entries = []
        for row, col in zip(rows, cols):
            lbl, eq_name = self._equation_lookup[row]
            eq_str = f"{lbl}.{self.format_eq_name(eq_name)}"
            var_str = self.format_var_label(col)
            missing_entries += [f"{eq_str}: {var_str}"]

        entries_str = ", ".join(missing_entries)
        self.singularity_msg = (
            "Found singularity in Jacobian matrix, calculation aborted! "
            "The setup of your problem seems to be solvable. It failed "
            "due to partial derivatives in the Jacobian being zero where "
            "a non-zero was expected, or vice versa. This usually lies in "
            "starting value selection or bad convergence.\n"
            "  The following equation/variable pairs may have an "
            f"unexpected zero/non-zero partial derivative:  {entries_str}\n"
        )
        self._find_linear_dependencies(self.jacobian)

    def _find_linear_dependencies(self, matrix):
        all_zero_cols = self._check_all_zero_columns(matrix)
        all_zero_rows = self._check_all_zero_rows(matrix)
        if len(all_zero_cols) + len(all_zero_rows) == 0:
            eq_indices = self._cauchy_schwarz_inequality(matrix)
            eq_str = ", ".join(
                f"{lbl}.{self.format_eq_name(eq_name)}"
                for lbl, eq_name in self._get_equations_by_number(eq_indices).values()
            )
            self.singularity_msg += (
                "The following equations form a linear dependency:\n"
                f"  {eq_str}\n"
            )
        else:
            if len(all_zero_cols) > 0:
                var_str = ", ".join(self.format_var_label(i) for i in all_zero_cols)
                self.singularity_msg += (
                    "The following variables are not associated with any equation:\n"
                    f"  {var_str}\n"
                )
            if len(all_zero_rows) > 0:
                eq_str = ", ".join(
                    f"{lbl}.{self.format_eq_name(eq_name)}"
                    for lbl, eq_name in self._get_equations_by_number(all_zero_rows).values()
                )
                self.singularity_msg += (
                    "The following equations do not depend on any variable:\n"
                    f"  {eq_str}\n"
                )

    def _check_all_zero_columns(self, matrix):
        return np.where((matrix == 0).all(axis=0))[0]

    def _check_all_zero_rows(self, matrix):
        return np.where((matrix == 0).all(axis=1))[0]

    def _cauchy_schwarz_inequality(self, matrix):
        n = matrix.shape[0]
        dependent_equations = []
        for i in range(n):
            for j in range(n):
                if i != j:
                    inner_product = np.inner(
                        matrix[i,:],
                        matrix[j,:]
                    )
                    norm_i = np.linalg.norm(matrix[i,:])
                    norm_j = np.linalg.norm(matrix[j,:])

                    if np.abs(inner_product - norm_j * norm_i) < 1e-5:
                        dependent_equations += [i]
        return list(set(dependent_equations))

    def _detect_residual_oscillation(self, history):
        """Detect a two-cycle of the residual norm.

        Newton bouncing between two states produces an alternating
        residual norm: the last two values repeat the two before them
        while differing from each other. Such a cycle is stable up to
        floating point noise and does not resolve on its own within any
        reasonable iteration budget.
        """
        if len(history) < 4:
            return False
        a, b, c, d = history[-1], history[-2], history[-3], history[-4]
        if a == 0 or b == 0:
            return False
        return (
            abs(a - c) < 1e-3 * abs(a)
            and abs(b - d) < 1e-3 * abs(b)
            and abs(a - b) > 1e-1 * max(abs(a), abs(b))
        )

    def _dampen_oscillating_increments(self):
        """Halve increments for variables whose residuals changed sign since the last iteration.

        A sign change means the Newton step overshot the zero of that equation.
        Halving the dependent columns' increments keeps the bracket from growing
        and makes subsequent iterations behave like bisection for those variables.
        """
        if self._prev_residual is None:
            return
        sign_flips = np.where(self._prev_residual * self.residual < 0)[0]
        for row in sign_flips:
            cols = np.nonzero(self.jacobian[row, :])[0]
            self.increment[cols] *= 0.5

    def _update_variables(self, variables=None):
        # cast dtype to float from numpy float64
        # this is necessary to keep the doctests running and note make them
        # look ugly all over the place
        # I have yet to come up with a better idea, or vectorize all operations
        # which requires major changes in tespy
        increment = [float(val) for val in self.increment]
        # the J_cols here point to actual variables, no need to call to
        # get_J_col yet
        relax = 1
        if self.robust_relax:
            relax = 0.05 + 0.95 * min(1, self.iter / (0.25 * self.max_iter))

        for key, data in self.variables_dict.items():
            if variables is not None and key not in variables:
                continue
            if data["variable"] in ["m", "h", "E"]:
                container = data["obj"]
                container._val_SI += increment[container.J_col] * relax
            elif data["variable"] in ["p"]:
                container = data["obj"]
                p_relax = max(
                    1, -2 * increment[container.J_col] / container.val_SI
                )
                container._val_SI += increment[container.J_col] / p_relax
            elif data["variable"] == "fluid":
                container = data["obj"]
                inc = increment[container.J_col[data["fluid"]]]
                value = container.val[data["fluid"]]
                if value > ERR:
                    f_relax = max(1, -2 * inc / value)
                else:
                    f_relax = 1

                container.val[data["fluid"]] += inc / f_relax

                if container.val[data["fluid"]] < ERR:
                    container.val[data["fluid"]] = 0
                elif container.val[data["fluid"]] > 1 - ERR:
                    container.val[data["fluid"]] = 1
            else:
                # add increment
                data["obj"]._val_SI += increment[data["obj"].J_col] * relax

                # keep value within specified value range
                if data["obj"].val_SI < data["obj"].min_val:
                    data["obj"].val_SI = data["obj"].min_val
                elif data["obj"].val_SI > data["obj"].max_val:
                    data["obj"].val_SI = data["obj"].max_val

    def _restore_variables(self, values):
        # the snapshots are numpy arrays, the containers hold plain floats
        for col, data in self.variables_dict.items():
            hlp.set_variable_value(data, float(values[col]))

    def _record_best_state(self, equations=None):
        """Keep the variable values with the lowest scaled residual so far."""
        residual = self.scaled_residual(equations).max()
        if residual < self._best_residual:
            self._best_residual = residual
            self._best_state = self._variable_values()

    def _reset_best_state(self):
        self._best_residual = np.inf
        self._best_state = None

    def _start_line_search(self, variables=None):
        """Return to the best state and continue with line search steps."""
        msg = (
            "The newton iteration fails, returning to the state with the "
            f"lowest scaled residual ({self._best_residual:.2e}) and "
            "continuing with a backtracking line search."
        )
        logger.debug(msg)
        best = self._best_state
        self._reset_attempt_state(variables)
        if best is not None:
            self._restore_variables(best)
        self._line_search_active = True
        self.lin_dep = False

    def _merit(self, equations=None):
        return float(norm(self.scaled_residual(equations)))

    def _update_with_line_search(
            self, variables=None, connections=None, components=None,
            equations=None, objects=None
        ):
        """Apply the newton increment shortened by a backtracking line search.

        The step is halved until the scaled residual norm decreases
        sufficiently (Armijo condition), a failing evaluation counts as an
        infinite residual. Without sufficient decrease the trial step with
        the lowest residual is applied. Returns whether the value heuristics
        modified any value.
        """
        if objects is None:
            objects = self._all_objects()
        start = self._variable_values()
        residual = self.residual.copy()
        increment = self.increment.copy()
        merit_start = self._merit(equations)

        alpha = 1.0
        best_alpha, best_merit = alpha, np.inf
        accepted = False
        for _ in range(LINE_SEARCH_STEPS):
            self.increment = increment * alpha
            try:
                self._update_variables(variables)
                modified = self._adapt_to_variable_bounds(
                    connections, components
                )
                self._solve_equations(objects, residual_only=True)
                merit = self._merit(equations)
            except hlp.TESPyNetworkError:
                raise
            except Exception:
                merit = np.inf
            if not np.isfinite(merit):
                merit = np.inf
            if merit <= (1 - 1e-4 * alpha) * merit_start:
                accepted = True
                break
            if merit < best_merit:
                best_alpha, best_merit = alpha, merit
            self._restore_variables(start)
            alpha *= 0.5

        if not accepted:
            # the shortest step if none of the trials could be evaluated
            alpha = best_alpha if np.isfinite(best_merit) else alpha * 2
            self.increment = increment * alpha
            self._update_variables(variables)
            modified = self._adapt_to_variable_bounds(connections, components)

        self.residual = residual
        return modified

    def _variable_values(self):
        values = np.empty(self.variable_counter)
        for key, data in self.variables_dict.items():
            values[key] = hlp.get_variable_value(data)
        return values

    def _adapt_to_variable_bounds(self, connections=None, components=None):
        """Apply value bounds and convergence heuristics.

        Returns whether any variable value was modified. As long as the
        heuristics interfere, residual and increment do not describe the
        state the next iteration will see, so convergence must not be
        accepted.
        """
        if connections is None:
            connections = self.network.conns['object']
        if components is None:
            components = self.network.comps['object']

        values_before = self._variable_values()

        # this could be in a different place, its kind of in between
        # network and connection
        if self.iter < 10:
            for data in self.variables_dict.values():
                if type(data["obj"]) == dc_vecvar:
                    total_mass_fractions = sum(data["obj"].val.values())
                    # renormalizing an already normalized vector would
                    # rewrite the fractions in their last bits and flag a
                    # modification, vetoing the convergence acceptance
                    if abs(total_mass_fractions - 1) < 1e-12:
                        continue
                    for fluid in data["obj"].is_var:
                        data["obj"]._val[fluid] /= total_mass_fractions

        # gate the heuristics on the scaled increment: an absolute norm
        # over mixed units opens the gate for meaningless steps, e.g.
        # sub-watt energy flow increments on a megawatt scale plant at a
        # warm started solution
        increment_moving = (
            np.abs(self.increment) / self.variable_weights
        ).max() > 1e-6

        # a bound can only be violated by a variable that moved: the newton
        # step moves the variables here
        moved = np.abs(self.increment) / self.variable_weights > 1e-6
        if increment_moving:
            self._apply_property_bounds(connections, moved)
            for c in connections:
                c._adjust_to_property_limits(self.network)

            for cp in components:
                cp._adjust_to_property_limits()

        # second check based on component heuristics
        # - for first three iterations
        # - only if the increment is sufficiently large
        # - only in design case
        if (
                self.iter < 3
                and increment_moving
                and self.network.mode == "design"
            ):
            values_before_heuristics = self._variable_values()
            for cp in components:
                cp.convergence_check()

            # the heuristics move variables without an increment
            moved = self._variable_values() != values_before_heuristics
            self._apply_property_bounds(connections, moved)
            for c in connections:
                c._adjust_to_property_limits(self.network)

        # the mass fractions of solved blocks keep their variable status,
        # so the heuristics above do not skip them as they skip the scalars
        for col in self._frozen_columns:
            hlp.set_variable_value(
                self.variables_dict[col], float(values_before[col])
            )

        # detect if any heuristic modifications were applied. Changes
        # below the solver's resolution do not count: e.g. the mass
        # fraction renormalization and the converged solution can disagree
        # by less than the acceptance tolerance indefinitely - such a
        # rewrite must not veto the convergence acceptance
        if self.variable_counter == 0:
            return False
        relative_change = (
            np.abs(self._variable_values() - values_before)
            / self.variable_weights
        )
        return bool(relative_change.max() > SCALED_RESIDUAL_TOLERANCE)

    def _apply_property_bounds(self, connections, moved=None):
        """Clamp variables to the tightest bounds of their represented ones.

        :code:`moved` masks the variables whose values changed since the
        last check, only those (and the enthalpies of connections whose
        pressure changed, the enthalpy bounds depend on it) are checked.

        Every connection provides the bounds of its own m, p and h in its
        value space. The bounds are mapped through the affine relation into
        the space of the reference variable and intersected, so a variable
        representing several linearly dependent ones is adjusted exactly
        once instead of every connection clamping the shared reference in
        turn.
        """
        connections = set(connections)
        if moved is None:
            moved = np.ones(self.variable_counter, dtype=bool)
        # the enthalpy bounds depend on pressure, so pressures are adjusted
        # first
        for props in (("m", "p"), ("h",)):
            for key, data in self.variables_dict.items():
                if data["variable"] not in props or not data["obj"].is_var:
                    continue
                if not moved[key]:
                    if props != ("h",):
                        continue
                    pressures = [
                        self._variable_lookup[var]["object"].p
                        for var in data["_represents"]
                    ]
                    if not any(
                            pres.is_var and moved[pres.J_col]
                            for pres in pressures
                        ):
                        continue

                lower, upper = -np.inf, np.inf
                labels = []
                for var in data["_represents"]:
                    member = self._variable_lookup[var]
                    obj = member["object"]
                    if obj not in connections:
                        continue

                    bounds = obj._property_bounds(
                        member["property"], self.network
                    )
                    if bounds is None:
                        continue

                    labels.append(obj.label)
                    container = obj.get_attr(member["property"])
                    f = container._factor
                    lo, hi = (
                        (b - container._offset) / f if b is not None else None
                        for b in bounds
                    )
                    if f < 0:
                        lo, hi = hi, lo
                    if lo is not None and lo > lower:
                        lower = lo
                    if hi is not None and hi < upper:
                        upper = hi

                if lower > upper:
                    msg = (
                        "The value bounds of variable "
                        f"{self.format_var_label(key)} mapped from its "
                        f"represented variables ({', '.join(labels)}) are "
                        "incompatible, skipping the value adjustment."
                    )
                    logger.warning(msg)
                    continue

                if data["obj"]._val_SI < lower:
                    data["obj"]._val_SI = lower
                elif data["obj"]._val_SI > upper:
                    data["obj"]._val_SI = upper
                else:
                    continue
                msg = (
                    f"Value of variable {self.format_var_label(key)} out of "
                    f"bounds, adjusted to {data['obj']._val_SI}."
                )
                logger.debug(msg)

    def _update_residual_scales(self):
        """Per equation scales from the current jacobian.

        The scale of an equation is its response to order one relative
        changes of the variables it depends on, so the scaled residual
        :code:`|r| / s` reads as the relative change of the variables
        required to close the equation. This makes the convergence
        acceptance independent of the physical magnitude of the
        equations - a heat exchanger energy balance on a megawatt scale
        plant would otherwise have to close to fractions of a watt,
        below the noise of the fluid property evaluations chained into
        its residual.
        """
        values = np.abs(self._variable_values())
        self.variable_weights = np.maximum(values, 1.0)
        self.residual_scales = np.maximum(
            np.abs(self.jacobian) @ self.variable_weights, 1.0
        )

    def scaled_residual(self, rows=None):
        """Residuals divided by their per equation scales."""
        if rows is None:
            return np.abs(self.residual) / self.residual_scales
        return np.abs(self.residual[rows]) / self.residual_scales[rows]

    def _increment_filter(self):
        """Mask of the variables whose derivatives are not recomputed in this
        iteration.

        Variables that are not updated at all (zero increment, e.g. the
        variables of other blocks) keep their derivatives. The derivatives
        of a variable that moved by less than the relative tolerance are
        kept only while the whole iterate contracts: the jacobian column of
        a converged variable still changes through the mixed partials when
        other variables move by large steps. The mass fractions of solved
        blocks are constants for the subsequent blocks and never recomputed.
        """
        increment = np.absolute(self.increment)
        if self.increment_filter_rtol is None:
            mask = increment < ERR ** 2
        else:
            relative = increment / self.variable_weights
            if relative.max() > INCREMENT_FILTER_CONTRACTION:
                mask = increment == 0
            else:
                mask = relative < self.increment_filter_rtol
        if self._frozen_columns:
            mask[list(self._frozen_columns)] = True
        return mask

    def _solve_equations(self, objects=None, residual_only=False):
        r"""
        Calculate the residual and derivatives of all equations.
        """
        to_solve = self._all_objects() if objects is None else objects

        if residual_only:
            for obj in to_solve:
                hlp.solve_residuals(obj)
                if len(obj.residual) > 0:
                    rows = list(obj.residual.keys())
                    self.residual[rows] = list(obj.residual.values())
            return

        for obj in to_solve:
            hlp.solve(
                obj, self.increment_filter,
                composition_derivatives=self._composition_derivatives
            )
            if len(obj.jacobian) > 0:
                rows = list(obj.residual.keys())
                data = list(obj.residual.values())
                self.residual[rows] = data

                rows = [k[0] for k in obj.jacobian]
                columns = [k[1] for k in obj.jacobian]
                data = list(obj.jacobian.values())
                self.jacobian[rows, columns] = data

    def format_var_label(self, v_idx):
        v_data = self.variables_dict[v_idx]
        v_type = v_data["variable"]
        if v_type == "fluid" and v_data["fluid"] is not None:
            return f"{v_data['fluid']}{v_idx}"
        return f"{v_type}{v_idx}"

    @staticmethod
    def format_eq_name(eq_name):
        if isinstance(eq_name, tuple):
            name, sub_idx = eq_name
            return f"{name}{{{sub_idx}}}" if sub_idx > 0 else name
        return eq_name

    def _get_equations_by_number(self, number_list) -> dict:
        """Get the actual equations after presolving the problem by equation
        number

        Returns
        -------
        dict
            Lookup with equation number as index and tuple of label and
            parameter defining the equation. In case one parameter defines
            multiple equations, the same equation is repeated.
        """
        return {
            k: v for k, v in self._equation_lookup.items() if k in number_list
        }

    def get_sorted_residual_index(self) -> list[int]:
        """Get the equation indices sorted by scaled residual.

        Returns
        -------
        list[int]
            List of equation numbers, the index values.
        """
        return list(np.argsort(self.scaled_residual())[::-1])

    def _worst_equation_hint(self):
        """Name the equation with the largest scaled residual."""
        if self.residual is None or len(self.residual) == 0:
            return ""
        worst = int(np.argmax(self.scaled_residual()))
        equations = self._get_equations_by_number([worst])
        for obj, name in equations.values():
            label = obj.label if hasattr(obj, "label") else str(obj)
            return f" ({label}: {self.format_eq_name(name)})"
        return ""

    def get_linear_dependent_variables(self) -> list:
        """Get the sets of linearly dependent variables by label."""
        variable_list = []
        for dependents in self._variable_dependencies:
            variables = [
                self._variable_lookup[v] for v in dependents["variables"]
            ]
            variable_list += [
                [(v["object"].label, v["property"]) for v in variables]
            ]
        return variable_list

    def get_presolved_equations(self) -> list:
        """Get the equations consumed by presolving by label."""
        return [
            v for k, v in self._equation_set_lookup.items()
            if k in self._presolved_equations
        ]

    def get_variables_before_presolve(self) -> list:
        """Get the original variables by label."""
        return [
            (v["object"].label, v["property"])
            for v in self._variable_lookup.values()
        ]

    def get_presolved_variables(self) -> list:
        """Get the variables solved by presolving by label."""
        represented_variables = []
        for v in self.variables_dict.values():
            represented_variables += v["_represents"]
        if len(self.variables_dict) == 0 and len(self._presolved_equations) == 0:
            return []
        return [
            (v["object"].label, v["property"])
            for key, v in self._variable_lookup.items()
            if key not in represented_variables
        ]

    def get_variables(self) -> dict:
        """Get the variables with the original variables they represent."""
        return {
            (key, data["variable"]):
            [
                (
                    self._variable_lookup[v]["object"].label,
                    self._variable_lookup[v]["property"]
                ) for v in data["_represents"]
            ]
            for key, data in self.variables_dict.items()
        }

    def get_variable_values(self, block=None) -> dict:
        """Get the variables with the current values of the original
        variables they represent, optionally restricted to the variables
        of the block with the given id."""
        if block is not None:
            blocks = {b.id: b for b in self.decompose().blocks}
            if block not in blocks:
                msg = f"There is no block with id {block}."
                raise KeyError(msg)
            columns = set(blocks[block].variables)

        result = {}
        for key, data in self.variables_dict.items():
            if block is not None and key not in columns:
                continue
            represents = []
            for v in data["_represents"]:
                lookup = self._variable_lookup[v]
                container = lookup["object"].get_attr(lookup["property"])
                if data["variable"] == "fluid":
                    value = container.val[data["fluid"]]
                else:
                    value = container.val_SI
                represents.append(
                    (lookup["object"].label, lookup["property"], value)
                )
            result[(key, data["variable"])] = represents
        return result

    def get_block_jacobian(self, block) -> dict:
        """Get the linear system of a failed block at its state of failure.

        The jacobian and residual restricted to the block's equations and
        variables are recorded as evaluated in the failing iteration of the
        last solution attempt (surrogate placeholders for all-zero rows
        appear as their fill-in value of 1). They are only available for
        blocks whose solution failed. The result also holds the expected
        entries declared by the incidence matrix, so evaluated entries can
        be compared against the declared dependencies, e.g. to find
        derivatives that are zero although the equation declares the
        dependency.
        """
        blocks = {b.id: b for b in self.decompose().blocks}
        if block not in blocks:
            msg = f"There is no block with id {block}."
            raise KeyError(msg)

        data = blocks[block]
        if data.jacobian is None:
            msg = (
                f"There is no recorded jacobian for block {block}: it is "
                "only recorded in case the solution of the block fails."
            )
            raise hlp.TESPyNetworkError(msg)

        expected = np.zeros(data.jacobian.shape, dtype=bool)
        for i, eq in enumerate(data.equations):
            declared = set(self._jacobian_incidence().get(eq, []))
            for j, col in enumerate(data.variables):
                expected[i, j] = col in declared

        return {
            "equations": [
                f"{lbl}.{self.format_eq_name(name)}"
                for lbl, name in data.equation_labels
            ],
            "variables": list(data.variable_labels),
            "jacobian": data.jacobian.copy(),
            "residual": data.residual.copy(),
            "expected": expected,
            "values": list(data.variable_values),
        }

    def get_block_states(self, block, at="current") -> list:
        """Get the states of the connections a block touches.

        The properties of every connection involved in the block's
        equations and variables. What is reported comes from the
        connection classes, e.g. mass flow, pressure, enthalpy, temperature
        and phase for fluid connections. With :code:`at="current"` the
        states are evaluated from the current variable values - while the
        solution process is paused at the block this is its entry state,
        including any modification made in between. :code:`at="failure"`
        returns the states as recorded in the failing iteration of the
        block's last solution attempt, only available for blocks whose
        solution failed.
        """
        blocks = {b.id: b for b in self.decompose().blocks}
        if block not in blocks:
            msg = f"There is no block with id {block}."
            raise KeyError(msg)

        if at == "current":
            return self._connection_states(blocks[block])
        elif at == "failure":
            data = blocks[block]
            if data.connection_states is None:
                msg = (
                    f"There are no recorded states for block {block}: they "
                    "are only recorded in case the solution of the block "
                    "fails."
                )
                raise hlp.TESPyNetworkError(msg)
            return [dict(state) for state in data.connection_states]
        else:
            msg = "The at parameter must either be 'current' or 'failure'."
            raise ValueError(msg)

    def _connection_states(self, block):
        """Collect the state of every connection the block touches."""
        columns = set(block.variables)
        owners = self._block_owners(block)
        network = self.network
        objects = [
            o for o in
            network.conns["object"].tolist() + network.comps["object"].tolist()
            if o in owners
        ]

        states = []
        seen = set()
        for obj in objects:
            if isinstance(obj, ConnectionBase):
                connections = [obj]
            else:
                connections = (
                    getattr(obj, "inl", []) + getattr(obj, "outl", [])
                )
            for c in connections:
                if not isinstance(c, ConnectionBase) or c.label in seen:
                    continue
                seen.add(c.label)
                state = {"label": c.label, "block_variables": []}
                for prop, value, container in c._debug_state():
                    state[prop] = value
                    if container is None:
                        continue
                    try:
                        if container.is_var and container.J_col in columns:
                            state["block_variables"].append(prop)
                    except ValueError:
                        pass
                states.append(state)
        return states

    def set_variable_value(self, obj, prop, value):
        """Set the SI value of a variable through any of the linearly
        dependent variables it represents.

        Raises a :code:`KeyError` in case the object does not hold a
        variable of the given name and a :code:`TESPyNetworkError` in case
        the property is not part of the variable space.
        """
        lookup = self._object_to_variable_lookup
        if obj not in lookup or prop not in lookup[obj]:
            msg = f"The object {obj.label} does not have a variable {prop}."
            raise KeyError(msg)

        if self._paused_driver is not None:
            block = self._paused_driver.paused_block
            allowed = {
                sm_col for col in block.variables
                for sm_col in self.variables_dict[col]["_represents"]
            }
            if lookup[obj][prop] not in allowed:
                var_str = ", ".join(block.variable_labels)
                msg = (
                    f"The solution process is paused at block {block.id}: "
                    "only the variables of that block can be modified "
                    f"({var_str})."
                )
                raise hlp.TESPyNetworkError(msg)

        container = obj.get_attr(prop)
        if prop == "fluid":
            msg = (
                "Setting fluid mass fractions through set_variable_value is "
                "not supported."
            )
            raise hlp.TESPyNetworkError(msg)
        if not container.is_var:
            msg = (
                f"{obj.label} ({prop}) is not part of the variable space, "
                "its value is fixed by specification or presolving."
            )
            raise hlp.TESPyNetworkError(msg)

        container.set_reference_val_SI(value)

    def get_linear_dependents_by_object(self, obj, prop) -> list:
        """Get the linearly dependent variables of a variable by label.

        Raises a :code:`KeyError` in case the object does not hold a
        variable of the given name.
        """
        if obj not in self._object_to_variable_lookup:
            msg = f"The object {obj.label} does not have any variables."
            raise KeyError(msg)

        if prop not in self._object_to_variable_lookup[obj]:
            msg = f"The object {obj.label} does not have a variable {prop}."
            raise KeyError(msg)

        variable_idx = self._object_to_variable_lookup[obj][prop]
        for dependents in self._variable_dependencies:
            if variable_idx in dependents["variables"]:
                variables = [
                    self._variable_lookup[v] for v in dependents["variables"]
                ]
                return [
                    (v["object"].label, v["property"]) for v in variables
                ]
        msg = (
            f"Variable index {variable_idx} not found in any dependency "
            "group."
        )
        raise KeyError(msg)

    def _get_variables_by_number(self, number_list) -> dict:
        return {
            (key, data["variable"]):
            [
                (
                    self._variable_lookup[v]["object"].label,
                    self._variable_lookup[v]["property"]
                ) for v in data["_represents"]
            ]
            for key, data in self.variables_dict.items()
            if key in number_list
        }

    def get_equations(self) -> dict:
        """Get the lookup of solver equation numbers to labels."""
        return self._equation_lookup

    def get_incidence(self) -> dict:
        """Get the lookup of solver equation numbers to the variable
        numbers each equation depends on."""
        return self._incidence_matrix

    def get_equations_with_dependents(self) -> dict:
        """Get the equations with the variables they depend on."""
        dependencies = {}
        for eq_idx, dependents in self._incidence_matrix.items():
            dependencies.update({
                self._equation_lookup[eq_idx]:
                list(self._get_variables_by_number(dependents).keys())
            })
        return dependencies

    def structure_variables(self) -> list:
        """Get the serializable description of the structural variables."""
        affine_map = {}
        for dependents in self._variable_dependencies:
            for var in dependents["variables"]:
                affine_map[var] = (
                    dependents["reference"],
                    dependents["factors"][var],
                    dependents["offsets"][var]
                )

        variables = []
        for col, data in sorted(self._variable_lookup.items()):
            obj = data["object"]
            prop = data["property"]
            container = obj.get_attr(prop)
            reference, factor, offset = affine_map.get(col, (col, 1.0, 0.0))

            if prop == "fluid":
                if len(container.is_var) > 0:
                    state = "variable"
                    solver_index = {
                        fluid: int(j_col)
                        for fluid, j_col in container.J_col.items()
                    }
                elif len(container._is_set) > 0:
                    state = "specified"
                    solver_index = None
                else:
                    state = "presolved"
                    solver_index = None
            elif container.is_set:
                state = "specified"
                solver_index = None
            elif container.is_var:
                state = "variable"
                solver_index = int(container.J_col)
            else:
                state = "presolved"
                solver_index = None

            variables.append({
                "id": int(col),
                "object": obj.label,
                "object_type": (
                    "connection" if isinstance(obj, ConnectionBase)
                    else "component"
                ),
                "class_name": type(obj).__name__,
                "property": prop,
                "quantity": getattr(container, "quantity", None),
                "state": state,
                "reference": int(reference),
                "factor": float(factor),
                "offset": float(offset),
                "solver_index": solver_index,
            })
        return variables

    def structure_equations(self) -> list:
        """Get the serializable description of the structural equations."""
        graph = self.structure_graph
        edge_by_row = {row: edge for edge, row in graph.edge_eq_idx.items()}
        solver_equations = {}
        for eq_num, (label, eq_name) in self._equation_lookup.items():
            name = eq_name[0] if isinstance(eq_name, tuple) else eq_name
            solver_equations.setdefault((label, name), []).append(int(eq_num))

        equations = []
        for row, (label, name) in sorted(self._equation_set_lookup.items()):
            if row in edge_by_row:
                kind = "affine"
                related = [int(col) for col in edge_by_row[row]]
            elif row in graph.linear_rows:
                kind = "linear"
                related = [int(col) for col in graph.linear_rows[row]]
            else:
                kind = "nonlinear"
                related = []

            state = (
                "consumed" if row in self._presolved_equations else "active"
            )
            indices = (
                solver_equations.get((label, name), [])
                if state == "active" else []
            )
            if kind == "nonlinear" and indices:
                related = sorted({
                    int(col)
                    for eq_num in indices
                    for col in graph.nonlinear_incidence.get(eq_num, [])
                })

            equations.append({
                "id": int(row),
                "object": label,
                "name": name,
                "kind": kind,
                "origin": self._equation_set_origin[row],
                "state": state,
                "variables": related,
                "solver_indices": indices,
            })
        return equations
