# -*- coding: utf-8

"""Module for the block solve strategies.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/solver/strategies.py

SPDX-License-Identifier: MIT
"""
import numpy as np
from scipy.optimize import brentq

from tespy.solver.decomposition import Block
from tespy.tools import helpers as hlp
from tespy.tools import logger
from tespy.tools.global_vars import ERR
from tespy.tools.global_vars import SCALED_RESIDUAL_TOLERANCE

# the inflated slope only allows for tiny steps, the iteration cannot leave the
# jump after this number of successive rejections
SLOPE_CHECK_REJECTIONS = 3

FAILURE_RECORD = (
    "status", "residual_history", "failure_cause", "jacobian", "residual",
    "variable_values", "connection_states"
)


def scalar_residual_closure(problem, row, col):
    """Build an evaluator of equation row over variable col.

    The evaluator computes the equation's residual at a given value of
    the variable and restores the current value afterwards. Works for
    both scalar variables (m, h, p, E) and vector variables (fluid mass
    fractions), where the largest other variable fluid is adjusted in
    the opposite direction to maintain the sum of 1.

    Returns the evaluator and the current variable value, or None in
    case the equation cannot be evaluated standalone.
    """
    obj = problem._equation_obj_lookup.get(row)
    if obj is None:
        return None
    _, (param_name, sub_idx) = problem._equation_lookup[row]
    if param_name not in obj.equations:
        return None
    data = obj.equations[param_name]

    var_data = problem.variables_dict[col]
    container = var_data["obj"]

    if var_data["variable"] == "fluid":
        fluid_key = var_data["fluid"]
        x0 = container.val[fluid_key]
        # Maintain sum=1 by adjusting the largest other variable fluid by
        # the same delta in the opposite direction.
        other_var_fluids = [f for f in container.is_var if f != fluid_key]
        if other_var_fluids:
            companion = max(other_var_fluids, key=lambda f: container.val.get(f, 0))
            companion_x0 = container.val[companion]
        else:
            companion = None
            companion_x0 = None

        def set_x(v):
            container.val[fluid_key] = v
            if companion is not None:
                container.val[companion] = companion_x0 - (v - x0)
    else:
        x0 = container._val_SI

        def set_x(v):
            container._val_SI = v

    def eval_r(x):
        set_x(x)
        try:
            result = data.func(**data.func_params)
        except Exception:
            return None
        finally:
            set_x(x0)
        if hasattr(result, '__iter__'):
            result = list(result)
            return result[sub_idx] if sub_idx < len(result) else result[0]
        return result

    return eval_r, x0


def bracketed_step(problem, row, col, bracket_value):
    """Refine the root of a scalar equation within a known bracket.

    The bracket value is the variable value of a preceding newton
    iteration whose residual had the opposite sign of the current one,
    so the root is enclosed between the two values and can be refined
    directly without searching for a bracket first.

    Returns the step to add to the variable, or None in case the
    refinement fails, e.g. because the residual function changed
    between the iterations through other variables or heuristics.
    """
    closure = scalar_residual_closure(problem, row, col)
    if closure is None:
        return None
    eval_r, x0 = closure

    # each iteration costs a single equation evaluation, so the root is
    # refined to close to machine precision right away
    try:
        tol = max(abs(x0) * 1e-12, 1e-12)
        x_root = brentq(
            eval_r, min(x0, bracket_value), max(x0, bracket_value),
            xtol=tol, maxiter=60
        )
        return x_root - x0
    except Exception:
        return None


def search_reducing_step(problem, row, col):
    """Find the increment for variable col that reduces equation row's
    residual.

    Searches both +/- directions with geometrically growing step sizes
    (x2 per iteration, up to 20 iterations each). Prefers the side that
    produces a sign change in the residual, which guarantees a root in
    the bracket [x0, x0±d] by the IVT, and refines its location with
    Brent's method. If both sides bracket a root, the tighter one
    (smaller :code:`abs(residual)` at the probe point) is used. Falls back to a secant
    step if brentq raises, and to the lower-magnitude heuristic when
    neither side yields a sign change.

    Returns the step to add to the variable, or None if neither direction
    improves the residual.
    """
    closure = scalar_residual_closure(problem, row, col)
    if closure is None:
        return None
    eval_r, x0 = closure

    r0 = problem.residual[row]
    abs_r0 = abs(r0)

    def changed(r):
        # a probe only counts once the residual changed sign or moved
        # significantly: on nearly flat landscapes, e.g. drifting residuals
        # in the supercritical region, every probe differs by floating
        # point amounts and a strict comparison would stop the walk at the
        # very first probe
        return r * r0 < 0 or abs(r - r0) > 0.1 * abs_r0

    # Guard against x0 == 0 producing a zero initial step
    d = max(abs(x0) * 0.1, 1e-3)
    found_plus = None
    found_minus = None
    # outermost probes whose residual still matches the starting residual:
    # they tighten the bracket, e.g. cutting off most of a residual plateau
    # the search walked across
    same_plus = 0.0
    same_minus = 0.0

    invalid_plus = None
    invalid_minus = None

    for _ in range(20):
        if found_plus is None:
            r = eval_r(x0 + d)
            if r is not None and changed(r):
                found_plus = (d, r)
            elif r is not None:
                same_plus = d
            elif invalid_plus is None:
                invalid_plus = d

        if found_minus is None:
            r = eval_r(x0 - d)
            if r is not None and changed(r):
                found_minus = (d, r)
            elif r is not None:
                same_minus = d
            elif invalid_minus is None:
                invalid_minus = d

        if found_plus is not None and found_minus is not None:
            break
        d *= 2

    def bisect_domain_edge(sign, same, invalid):
        # the doubling probes jump across the end of the property range: a
        # residual change close to the range boundary, e.g. the liquid
        # region below a two phase plateau spanning the valid enthalpy
        # range, lies between the outermost valid probe and the first
        # invalid one
        lo, hi = same, invalid
        for _ in range(20):
            mid = (lo + hi) / 2
            r = eval_r(x0 + sign * mid)
            if r is None:
                hi = mid
            elif changed(r):
                return (mid, r), lo
            else:
                lo = mid
        return None, lo

    if found_plus is None and invalid_plus is not None:
        found_plus, same_plus = bisect_domain_edge(
            +1, same_plus, invalid_plus
        )
    if found_minus is None and invalid_minus is not None:
        found_minus, same_minus = bisect_domain_edge(
            -1, same_minus, invalid_minus
        )

    plus_sign_change = found_plus is not None and r0 * found_plus[1] < 0
    minus_sign_change = found_minus is not None and r0 * found_minus[1] < 0

    if plus_sign_change or minus_sign_change:
        # Both sides bracket a root: prefer the tighter probe (smaller |r|)
        if plus_sign_change and minus_sign_change:
            plus_d, plus_r = found_plus
            minus_d, minus_r = found_minus
            if abs(plus_r) <= abs(minus_r):
                sign, step_d, r_val = +1, plus_d, plus_r
            else:
                sign, step_d, r_val = -1, minus_d, minus_r
        elif plus_sign_change:
            sign, step_d, r_val = +1, found_plus[0], found_plus[1]
        else:
            sign, step_d, r_val = -1, found_minus[0], found_minus[1]

        a = x0 + sign * (same_plus if sign > 0 else same_minus)
        b = x0 + sign * step_d
        try:
            tol = max(abs(x0) * 1e-6, 1e-10)
            # residual plateaus (e.g. temperatures inside the two phase
            # region) degrade brentq to bisection, which needs the iterations
            x_root = brentq(
                eval_r, min(a, b), max(a, b), xtol=tol, maxiter=60
            )
            return x_root - x0
        except Exception:
            pass

        # Secant fallback: linear interpolation between x0 and the probe
        return sign * step_d * (-r0) / (r_val - r0)

    # No sign change found - fall back to lower-magnitude direction
    if found_plus is None and found_minus is None:
        return None
    if found_plus is None:
        step_d, r_val = found_minus
        return -step_d if abs(r_val) < abs_r0 else None
    if found_minus is None:
        step_d, r_val = found_plus
        return +step_d if abs(r_val) < abs_r0 else None

    plus_d, plus_r = found_plus
    minus_d, minus_r = found_minus
    if abs(plus_r) <= abs(minus_r):
        return +plus_d if abs(plus_r) < abs_r0 else None
    else:
        return -minus_d if abs(minus_r) < abs_r0 else None


class NewtonStrategy:
    r"""
    Solve a single block with the newton algorithm restricted to the block.

    The residuals and derivatives of all objects owning the block's
    equations are evaluated, the linear system is restricted to the block's
    equation rows and variable columns and only the block's variables are
    updated. Variables of preceding blocks act as constants.

    If the block does not converge or an equation evaluation raises an
    error, the block's variables are restored to their values at entry, so
    a failed attempt does not degrade the starting point of any subsequent
    solution attempt.
    """

    def solve(self, problem, block, iterinfo=False, print_results=True):
        """Solve the block and return its status (0, 2 or 3)."""
        full = block.kind == "full"
        # the value heuristics can modify variables outside of the block -
        # other properties of the block's connections - so a failed attempt
        # must restore the full variable state to be side effect free
        snapshot = problem._variable_values()

        try:
            status = self._iterate(problem, block, iterinfo, print_results)
            if status == 3:
                block.failure_cause = (
                    "a linear dependency in the jacobian of the block"
                )
            elif status == 2:
                residual = (
                    block.residual_history[-1]
                    if block.residual_history else float("nan")
                )
                block.failure_cause = (
                    "no acceptance within the iteration budget of "
                    f"{problem.max_iter} iterations, the last scaled residual "
                    f"is {residual:.2e}"
                )
                jump_hint = problem._jump_hint()
                if jump_hint:
                    block.failure_cause = jump_hint
            else:
                block.failure_cause = None
        except hlp.TESPyNetworkError:
            # informative errors, e.g. on NaN residuals pointing at the
            # equation that produced them, must reach the user
            raise
        except Exception as e:
            # the network reports an error of the full system
            if full:
                raise
            msg = f"Solving the block raised an error: {e}"
            logger.warning(msg)
            block.failure_cause = (
                f"an error during the equation evaluation: {e}"
            )
            status = 2

        # the failed state of the full system stays for inspection
        if status != 0 and not full:
            # record the linear system of the failing iteration for
            # inspection before the variables are restored
            block.jacobian = problem.jacobian[
                np.ix_(block.equations, block.variables)
            ].copy()
            block.residual = problem.residual[block.equations].copy()
            block.variable_values = (
                problem._variable_values()[block.variables].tolist()
            )
            block.connection_states = problem._connection_states(block)
            problem._restore_variables(snapshot)

        return status

    def _iterate(self, problem, block, iterinfo=False, print_results=True):
        r"""
        Newton iteration on a block or on the full system.

        Every iteration evaluates the residuals and the jacobian of the
        block's equations, computes the newton increment, updates the
        block's variables and applies the value heuristics. A failing
        iteration (an evaluation error, a singular jacobian, stagnation or
        the exhausted iteration budget) returns to the state with the lowest
        residual and continues with line search steps on a fresh budget, if
        the line search option allows. A singular jacobian without that
        fallback takes a damped least squares step instead.
        """
        full = block.kind == "full"
        # the full system takes the unrestricted code paths of the problem
        rows = None if full else block.equations
        cols = None if full else block.variables
        variable_set = None if full else set(block.variables)
        if full:
            connections = components = equation_objects = None
        else:
            owners = problem._block_owners(block)
            # the value heuristics applied to these objects can interact
            # through shared values - iterate them in the deterministic
            # network order, not in the per process id order of the set
            network = problem.network
            connections = [
                o for o in network.conns["object"] if o in owners
            ]
            components = [
                o for o in network.comps["object"] if o in owners
            ]
            equation_objects = list(dict.fromkeys(
                problem._equation_obj_lookup[eq] for eq in block.equations
            ))
        label = "the full system" if full else f"block {block.id}"
        # the iteration progress is reported when the block is the whole
        # system: the full block, a decomposition with a single block or the
        # remainder after a failed first block
        verbose = iterinfo and len(block.equations) == problem.variable_counter

        problem._reset_attempt_state(cols)
        history = block.residual_history = []
        if verbose:
            problem._print_iterinfo_head(print_results)

        budget = problem.max_iter
        rejections = 0
        it = -1
        while it < budget - 1:
            it += 1
            problem.iter = it
            problem.increment_filter = problem._increment_filter()
            fallback = problem._fallback_available()
            failed = rescued = False
            try:
                problem._solve_equations(equation_objects)
                problem._update_residual_scales()
                problem._record_best_state(rows)
                problem._invert_jacobian(rows, cols)
            except hlp.TESPyNetworkError:
                raise
            except Exception:
                if not fallback:
                    raise
                failed = True

            if not failed and problem.lin_dep:
                if fallback:
                    failed = True
                else:
                    rescued = problem._singular_step(rows, cols)
                    if not rescued:
                        if full:
                            problem._diagnose_singularity()
                        return 3

            stagnating = False
            if not failed:
                if problem.oscillation_damping or problem._auto_damping:
                    problem._dampen_oscillating_increments()
                self._modify_increment(problem, block)
                if problem._line_search_active:
                    modified = problem._update_with_line_search(
                        variable_set, connections, components, rows,
                        equation_objects
                    )
                else:
                    problem._update_variables(variable_set)
                    modified = problem._adapt_to_variable_bounds(
                        connections, components
                    )
                problem._prev_residual = problem.residual.copy()
                history.append(float(problem.scaled_residual(rows).max()))
                if verbose:
                    problem._print_iterinfo_body(print_results)

                if (
                        not problem._auto_damping
                        and problem._detect_residual_oscillation(history)
                    ):
                    problem._auto_damping = True
                    msg = (
                        f"The residual norm of {label} alternates between "
                        "two values, dampening the oscillating increments."
                    )
                    logger.debug(msg)
                # a damped step is not a newton step, convergence is not
                # accepted on it
                if (
                        not (modified or rescued)
                        and problem._accepts(history, cols)
                    ):
                    if problem._slopes_confirmed(rows):
                        return 0
                    rejections += 1
                else:
                    rejections = 0
                # the stagnation rule judges plain newton steps, line search
                # steps decrease slowly by construction
                stagnating = (
                    not problem._line_search_active
                    and problem._stagnating(history)
                ) or rejections >= SLOPE_CHECK_REJECTIONS

            if failed or (fallback and (stagnating or it == budget - 1)):
                problem._start_line_search(cols)
                budget = it + 1 + problem.max_iter
                rejections = 0
            elif stagnating:
                return 2

        return 2

    def _modify_increment(self, problem, block):
        pass


class ScalarBracketingStrategy(NewtonStrategy):
    r"""
    Solve a scalar block with newton steps and bracketing as fallback.

    When the block's residual changes sign between two iterations, the
    newton step overshot the root - but the two iterates then enclose it.
    The increment is replaced by a refinement of the root within that known
    bracket (Brent's method), which restores monotone convergence for
    non-smooth residuals. Only if the refinement fails, e.g. because
    heuristics modified the state between the iterations, a bracketing
    search on the equation is performed instead.
    """

    def __init__(self):
        self._prev_residual = None
        self._prev_value = None

    def _modify_increment(self, problem, block):
        row = block.equations[0]
        col = block.variables[0]
        residual = problem.residual[row]
        value = hlp.get_variable_value(problem.variables_dict[col])

        if (
                self._prev_residual is not None
                and self._prev_residual * residual < 0
            ):
            step = bracketed_step(problem, row, col, self._prev_value)
            if step is None:
                step = search_reducing_step(problem, row, col)
            if step is not None:
                problem.increment[col] = step
        elif (
                self._prev_residual is not None
                and abs(residual) / problem.residual_scales[row]
                > SCALED_RESIDUAL_TOLERANCE
                and abs(residual - self._prev_residual)
                < 1e-3 * abs(residual)
            ):
            # the iteration stalls: the residual is high but barely moves,
            # e.g. on a residual plateau with a surrogate derivative. The
            # bracketing search probes geometrically growing steps to find
            # a value that actually changes the residual
            step = search_reducing_step(problem, row, col)
            if step is not None:
                problem.increment[col] = step

        self._prev_residual = residual
        self._prev_value = value


class BlockDriver:
    r"""
    Orchestrate the block wise solution of a problem.

    The blocks of the decomposition are solved in precedence order and the
    variables of every solved block are frozen for the subsequent ones.
    Failures escalate in stages: a failed block restores its variables and
    the remaining blocks are solved as one coupled system; if that fails as
    well, the full system is solved simultaneously from its initial state,
    reproducing the plain simultaneous solution exactly. After a successful
    block phase the full residual vector is verified and a simultaneous
    polish runs in case couplings outside of the declared incidence left a
    remaining residual.

    With :code:`pause_on_block_failure` a failed block pauses the solution
    process instead of escalating: the solved blocks stay frozen, the
    failed block's variables can be inspected and modified and
    :code:`resume` retries the block and continues from there.

    With :code:`skip_fallbacks` the solution process ends without
    convergence instead of escalating, both at a failed block and at a
    remaining residual of the verification.
    """

    def __init__(self, problem, pause_on_block_failure=False,
                 skip_fallbacks=False):
        self.problem = problem
        self.pause_on_block_failure = pause_on_block_failure
        self.skip_fallbacks = skip_fallbacks
        self._frozen = []
        self._decomposition = None
        self._snapshot = None
        self._position = 0

    @property
    def paused_block(self):
        return self._decomposition.blocks[self._position]

    def solve(self, iterinfo, print_results=True):
        problem = self.problem
        decomposition = problem.decompose()
        if decomposition.defective_blocks:
            problem.singularity_msg = (
                "The problem is structurally singular, block-wise solving "
                f"is not possible.{problem._structural_summary()}"
                "\nUse nw.print_structural_analysis() for the affected "
                "equations and variables. If the structural defect stems "
                "from an incomplete dependency declaration of a custom "
                "equation, the simultaneous solution can still be attempted "
                "with nw.solve(mode, block_solve=False)."
            )
            problem.status = 3
            return

        self._log_decomposition(decomposition)

        # snapshot to restore the starting state in the final escalation
        # stage, so it behaves exactly like the default simultaneous solver
        self._snapshot = problem._variable_values()
        self._decomposition = decomposition

        self._run(0, iterinfo, print_results)

    def resume(self, iterinfo, print_results=True):
        """Retry the paused block and continue the block-wise solution."""
        problem = self.problem
        block = self.paused_block
        problem._paused_driver = None
        msg = f"Resuming the block-wise solution at block {block.id}."
        logger.info(msg)
        self._run(self._position, iterinfo, print_results, resume=True)

    def _run(self, start, iterinfo, print_results, resume=False):
        problem = self.problem
        decomposition = self._decomposition
        snapshot = self._snapshot

        num_blocks = len(decomposition.blocks)
        for position in range(start, num_blocks):
            block = decomposition.blocks[position]
            # the values of a paused block are in the hands of the user
            resumed = resume and position == start
            self._solve_block(
                block, num_blocks, iterinfo, print_results,
                alternative_start=not resumed
            )

            if block.status != 0:
                if self.pause_on_block_failure:
                    self._pause(block, position)
                    return
                if self.skip_fallbacks:
                    msg = (
                        f"Block {block.id} did not converge, the solution "
                        "of the remaining blocks is skipped.\n"
                        f"  Cause: {block.failure_cause}"
                    )
                    logger.warning(msg)
                    self._unfreeze()
                    problem.status = 2
                    return
                # the preceding blocks stay solved: their equations do not
                # depend on any variable of the failed or later blocks. The
                # failed block's variables were restored by the strategy, so
                # the coupled solution of everything remaining starts from
                # the solved blocks plus the original starting values.
                problem.fallback_used = True
                remainder = self._remainder_of(decomposition, position)
                eq_str = ", ".join(
                    f"{lbl}.{problem.format_eq_name(name)}"
                    for lbl, name in block.equation_labels
                )
                var_str = ", ".join(block.variable_labels)
                msg = (
                    f"Block {block.id} did not converge, solving remaining "
                    f"{num_blocks - position} blocks simultaneously.\n"
                    f"  Cause: {block.failure_cause}\n"
                    f"  Equations: {eq_str}\n"
                    f"  Variables: {var_str}"
                )
                logger.warning(msg)

                self._solve_block(
                    remainder, num_blocks, iterinfo, print_results
                )
                if remainder.status != 0:
                    msg = (
                        "The remaining system did not converge either, "
                        "restarting with the simultaneous solution of the "
                        "full system from its initial state."
                    )
                    logger.warning(msg)
                    self._restart(snapshot, iterinfo, print_results)
                    return
                break

            self._freeze(block)

        if not self._verified():
            self._unfreeze()
            if self.skip_fallbacks:
                problem.status = 2
                return
            problem.fallback_used = True
            problem._solve_simultaneous(iterinfo, print_results)
            return

        self._unfreeze()
        problem.status = 0

    def _log_decomposition(self, decomposition):
        kinds = {}
        for block in decomposition.blocks:
            kinds[block.kind] = kinds.get(block.kind, 0) + 1
        kind_str = ", ".join(f"{num} {kind}" for kind, num in kinds.items())
        msg = (
            f"Block decomposition: {len(decomposition.blocks)} blocks "
            f"({kind_str})."
        )
        logger.debug(msg)
        for block in decomposition.blocks:
            eq_str = ", ".join(
                f"{lbl}.{self.problem.format_eq_name(name)}"
                for lbl, name in block.equation_labels
            )
            var_str = ", ".join(block.variable_labels)
            msg = (
                f"Block {block.id} ({block.kind}): equations [{eq_str}], "
                f"variables [{var_str}]"
            )
            logger.debug(msg)

    def _solve_block(self, block, num_blocks, iterinfo, print_results,
                     alternative_start=True):
        if alternative_start and self._has_alternative_start(block):
            self._solve_from_two_starts(block, iterinfo, print_results)
        else:
            self._attempt(block, iterinfo, print_results)

        residual = (
            block.residual_history[-1] if block.residual_history else 0.0
        )
        self.problem.residual_history = np.append(
            self.problem.residual_history, residual
        )

        if iterinfo:
            if block.kind == "remainder":
                progress = 100
                detail = f"{len(block.equations)} equations"
            else:
                progress = 100 * (block.id + 1) // num_blocks
                detail = ", ".join(
                    f"{lbl}.{self.problem.format_eq_name(name)}"
                    for lbl, name in block.equation_labels
                )
            msg = (
                f" block {block.id:3d} | {block.kind:15s} | "
                f"iterations: {len(block.residual_history):3d} | "
                f"residual: {residual:.2e} | {detail}"
            )
            logger.progress(progress, msg)
            if print_results and not logger.console_logging_enabled():
                print(msg)

    def _attempt(self, block, iterinfo, print_results):
        if block.kind == "scalar":
            strategy = ScalarBracketingStrategy()
        else:
            strategy = NewtonStrategy()
        block.status = strategy.solve(
            self.problem, block, iterinfo, print_results
        )

    def _has_alternative_start(self, block):
        """A block of several equations following solved blocks, with at
        least one starting value that was generated."""
        if block.kind != "square":
            return False
        problem = self.problem
        if not self._frozen and not problem._frozen_columns:
            return False
        seeded = set(problem._seeded_starting_values)
        return any(
            problem.variables_dict[col]["obj"] not in seeded
            for col in block.variables
        )

    def _solve_from_two_starts(self, block, iterinfo, print_results):
        """Solve a block with a second set of starting values at hand.

        The starting values generated before the solution process do not
        know the values of the blocks solved in the meantime, the starting
        values generated on those values do. The block starts from the
        generated ones unless they contradict the solved values, and a
        failed block is solved again from the respective other set.
        """
        problem = self.problem
        generated = problem._variable_values()
        regenerated_first = problem.starting_values_inconsistent(
            block, set(self._frozen)
        )
        if regenerated_first:
            msg = (
                f"The starting values of block {block.id} contradict the "
                "solved blocks, generating starting values on the solved "
                "values."
            )
            logger.debug(msg)
            problem.regenerate_starting_values()
        first = problem._variable_values()[block.variables]

        self._attempt(block, iterinfo, print_results)
        if block.status == 0:
            return

        record = {name: getattr(block, name) for name in FAILURE_RECORD}
        if regenerated_first:
            problem._restore_variables(generated)
        else:
            problem.regenerate_starting_values()
        second = problem._variable_values()[block.variables]
        if (first != second).any():
            msg = (
                f"Block {block.id} did not converge, solving it again from "
                "the starting values generated "
                f"{'before' if regenerated_first else 'on'} the solution of "
                "the previous blocks."
            )
            logger.info(msg)
            self._attempt(block, iterinfo, print_results)
            if block.status == 0:
                return

        # a failed block leaves the starting point of any subsequent
        # solution attempt as it was, and reports the attempt from there
        problem._restore_variables(generated)
        if not regenerated_first:
            for name, value in record.items():
                setattr(block, name, value)

    def _remainder_of(self, decomposition, position):
        remaining = decomposition.blocks[position:]
        remainder = Block(
            id=decomposition.blocks[position].id,
            kind="remainder",
            equations=sorted(eq for b in remaining for eq in b.equations),
            variables=sorted(col for b in remaining for col in b.variables),
        )
        equations = self.problem.get_equations()
        remainder.equation_labels = [
            equations[eq] for eq in remainder.equations
        ]
        remainder.variable_labels = [
            self.problem.format_var_label(col) for col in remainder.variables
        ]
        return remainder

    def _pause(self, block, position):
        problem = self.problem
        self._position = position
        problem._paused_driver = self
        problem.status = 20
        msg = (
            f"Block {block.id} did not converge, pausing the solution "
            "process.\n"
            f"  Cause: {block.failure_cause}\n"
            "Inspect the failed block with\n"
            "  - Network.print_blocks() for the block decomposition with "
            "the equations, variables and solve status of every block,\n"
            f"  - Network.print_variable_values(block={block.id}) for the "
            "variables of the block and their current values,\n"
            f"  - Network.print_block_jacobian(block={block.id}) for the "
            "jacobian and residual as evaluated in the failing iteration,\n"
            f"  - Network.print_block_states(block={block.id}) for the "
            "states of the involved connections at the current values, "
            "with at='failure' as evaluated in the failing iteration.\n"
            "Modify variable values with Network.set_variable_value and "
            "retry with Network.solve_continue(). Passing "
            "pause_on_block_failure=False there continues with the "
            "standard escalation stages instead in case the block fails "
            "again."
        )
        logger.warning(msg)

    def _freeze(self, block):
        # the is_var guards of the convergence heuristics and of the
        # derivative computation skip frozen scalars automatically in all
        # subsequent blocks
        for col in block.variables:
            data = self.problem.variables_dict[col]
            if data["variable"] == "fluid":
                # the mass fractions keep their variable status, the fluid
                # balance and the normalization of the vector read it. The
                # problem masks their derivatives and restores their values
                # after the convergence heuristics instead
                self.problem._frozen_columns.add(col)
                continue
            container = data["obj"]
            container.is_var = False
            self._frozen.append(container)

    def _unfreeze(self):
        for container in self._frozen:
            container.is_var = True
        self._frozen = []
        self.problem._frozen_columns = set()

    def _restart(self, snapshot, iterinfo, print_results):
        problem = self.problem
        self._unfreeze()
        problem._restore_variables(snapshot)
        problem._solve_simultaneous(iterinfo, print_results)

    def _verified(self):
        """Evaluate the full residual vector as convergence certificate.

        Couplings acting outside of the declared incidence (e.g. equations
        internally manipulating their residual during iteration) can leave
        a global residual the per-block convergence cannot see.
        """
        problem = self.problem
        if problem.variable_counter == 0:
            return True

        problem._solve_equations(residual_only=True)
        # the scales stem from the last evaluated jacobian - one state
        # stale, but they only serve as magnitude reference
        residual_norm = problem.scaled_residual().max()
        if residual_norm > SCALED_RESIDUAL_TOLERANCE:
            msg = (
                "Block-wise solving finished with a remaining global "
                f"residual of {residual_norm:.2e}"
            )
            if self.skip_fallbacks:
                msg += ", the simultaneous solution is skipped."
            else:
                msg += (
                    ", continuing with the simultaneous solution of the "
                    "full system."
                )
            logger.info(msg)
            return False

        msg = f"Block solution verified, global residual {residual_norm:.2e}."
        logger.debug(msg)
        return True
