# -*- coding: utf-8

"""Module for global variables used by other modules of the tespy package.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/tools/global_vars.py

SPDX-License-Identifier: MIT
"""
import CoolProp as CP
import pint

ERR = 1e-6
# convergence acceptance thresholds of the solver, the block wise and the
# simultaneous solution share these definitions. The scaled tolerances
# apply to residuals divided by their per equation scale (the response of
# the equation to order one relative changes of its variables) and to
# increments relative to the variable magnitudes. The scaled residual
# tolerance must stay well above the relative noise floor of the mixture
# property inversions (tol_rel of newton_with_kwargs)
RESIDUAL_TOLERANCE = ERR ** 0.5
INCREMENT_TOLERANCE = ERR ** 0.25
SCALED_RESIDUAL_TOLERANCE = 1e-7
SCALED_INCREMENT_TOLERANCE = 1e-7
# relative tolerance of the postprocessing limit checks: a value beyond a
# declared bound by less than this fraction of its scale is numerical noise
# of the converged solution and snapped onto the bound instead of reported
LIMIT_RTOL = 1e-6
# derivatives of a variable are not recomputed while its last increment
# relative to its magnitude is below INCREMENT_FILTER_RTOL and the largest
# relative increment of the iteration is below INCREMENT_FILTER_CONTRACTION
# (the jacobian column of a converged variable still changes through the
# mixed partials when other variables move by large steps). The default of
# the increment_filter argument of Network.solve, None restores the
# absolute filter of ERR ** 2
INCREMENT_FILTER_RTOL = 1e-6
INCREMENT_FILTER_CONTRACTION = 1e-3
GAS_CONSTANT_UNI = 8.314462618
GRAVITY = 9.80665

_display = {"mode": "compact"}


def set_display_mode(mode):
    """Set how tespy objects render in print, repl and debugger output.

    Parameters
    ----------
    mode : str
        :code:`"none"` for plain python reprs, :code:`"compact"` for
        constructor-like one-liners (default), :code:`"extensive"` for
        tabular views.
    """
    if mode not in ("none", "compact", "extensive"):
        msg = "The display mode must be 'none', 'compact' or 'extensive'."
        raise ValueError(msg)
    _display["mode"] = mode


def get_display_mode():
    return _display["mode"]


class FluidAliases:
    # this method should be able to handle different wrappers:
    # if not in CoolProp just take whatever the fluid name is

    def __init__(self):
        self.fluids = {}

    def get_fluid(self, fluid):
        if fluid not in self.fluids:
            try:
                self.fluids[fluid] = set(
                    alias.replace(" ", "")
                    for alias in CP.CoolProp.get_aliases(fluid)
                )
                # CoolProp does not list the primary name among the aliases
                self.fluids[fluid].add(
                    CP.CoolProp.get_fluid_param_string(fluid, "name")
                )
            except (RuntimeError, ValueError):  # RuntimeError: CoolProp < 8, ValueError: CoolProp >= 8
                self.fluids[fluid] = set([fluid])

        return self.fluids[fluid]


FLUID_ALIASES = FluidAliases()


class CombustionGases:

    def __init__(self):
        self.fluids={
            "hydrogen": {"hf": 0, "LHV": None},
            "methane": {"hf": -74.6, "LHV": None},
            "ethane": {"hf": -84.0, "LHV": None},
            "propane":{"hf": -103.8, "LHV": None},
            "butane":{"hf": -125.7, "LHV": None},
            "nDodecane": {"hf": -350.9, "LHV": None},
            "Dichloroethane":{"hf": -129.79, "LHV": None},
            "CO":{"hf": -110.5, "LHV": None},
        }

    def add_fluid(self, fluid, hf=None, LHV=None):
        """Add a new fluid to the possible combustion gases.

        Parameters
        ----------
        fluid : str
            Name of the fluid. Must be a valid fluid within the fluid property
            back end and must only contain carbon, hydrogen and oxygen.

        hf : float, pint.Quantity
            Molar enthalpy of formation of the pure fluid at 25 °C and 1 bar,
            a plain number is in kJ/mol.

        LHV : float, pint.Quantity
            Lower heating value of the pure fluid at 25 °C and 1 bar, a plain
            number is in J/kg. If given, it is used instead of the value
            calculated from :code:`hf`.

        Note
        ----
        Both values refer to the phase the pure fluid has at 25 °C and
        1 bar, e.g. the liquid for ethanol or n-dodecane, also if the fuel is
        fed as vapor. The combustion components account for the actual state
        of the fuel at their inlets.

        Example
        -------
        Quantities of any pint registry are converted on registration, the
        values are stored in kJ/mol and J/kg.

        >>> from tespy.tools import COMBUSTION_FLUIDS
        >>> from tespy.networks import Network
        >>> Q = Network().units.ureg.Quantity
        >>> COMBUSTION_FLUIDS.add_fluid("ethanol", hf=Q(-277600, "J/mol"))
        >>> COMBUSTION_FLUIDS.add_fluid("acetone", LHV=Q(28.603, "MJ/kg"))
        >>> round(COMBUSTION_FLUIDS.fluids["ethanol"]["hf"], 1)
        -277.6
        >>> round(COMBUSTION_FLUIDS.fluids["acetone"]["LHV"])
        28603000
        >>> del COMBUSTION_FLUIDS.fluids["ethanol"]
        >>> del COMBUSTION_FLUIDS.fluids["acetone"]
        """
        if hf is None and LHV is None:
            msg = (
                "Pass the formation enthalpy hf or the lower heating value "
                f"LHV to add the fluid {fluid}."
            )
            raise ValueError(msg)
        if isinstance(hf, pint.Quantity):
            hf = hf.m_as("kJ/mol")
        if isinstance(LHV, pint.Quantity):
            LHV = LHV.m_as("J/kg")
        self.fluids[fluid] = {"hf": hf, "LHV": LHV}


COMBUSTION_FLUIDS = CombustionGases()

# enthalpy difference in J/kg below which an energy balance on the starting
# value field is considered flat: it carries no information on the mass flow
# and is left out of the flow presolve (a few Kelvin of a liquid or a gas)
FLAT_ENTHALPY_DIFFERENCE = 5e3

# maximum number of trial steps of the backtracking line search, each halving
# the newton increment
LINE_SEARCH_STEPS = 5
