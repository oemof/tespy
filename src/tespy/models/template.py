import warnings

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from tespy.networks import Network
from tespy.tools import OptimizationProblem
from tespy.tools import get_plotting_data
from tespy.tools import logger
from tespy.tools.fluid_properties import single_fluid


class ModelTemplate():
    """Base class for reusable models with a flat parameter interface.

    Subclasses build the network in :code:`_create_network` and map
    parameter names to connection or component attributes in
    :code:`_parameter_lookup`. The network is available as :code:`nw`.
    """

    def __init__(self) -> None:
        self._diagram_cache = {}
        self._stable_solution = None
        self._ean = None
        self.parameter_lookup = self._parameter_lookup()
        self._create_network()

    def _create_network(self) -> None:
        self.nw = Network()

    def _parameter_lookup(self) -> dict:
        """
        Define the mapping between flat parameter names and their location in
        the model. Three entry forms are supported:

        - :code:`["Connections", "label", "attr"]` or
          :code:`["Components", "label", "attr"]`: maps to a network object
          attribute. The parameter is both settable and readable.

        - :code:`{"get": callable}`: read-only. The callable takes no arguments
          and returns the current value.

        - :code:`{"set": callable}`: write-only. The callable accepts a single
          value argument. Use this for parameters that cannot be associated
          with a single Connection or Component attribute, e.g. a
          UserDefinedEquation target value.

        - :code:`{"get": callable, "set": callable}`: custom readable and
          settable, e.g. a UDE target that can also be read back.

        Returns
        -------
        dict
            e.g.

            {
                "evaporator pinch": ["Components", "evaporator", "td_pinch"],
                "cop": {"get": self.calc_cop},
                "ude target": {"get": self.get_ude_target, "set": self.set_ude_target},
            }
        """
        return {}

    def get_results(self, labels):
        """Get the values of several parameters.

        Parameters
        ----------
        labels : list
            Names of the parameters as defined in the parameter lookup.

        Returns
        -------
        dict
            Value per parameter name.
        """
        return {label: self.get_parameter(label) for label in labels}

    def _map_parameter(self, parameter: str) -> list:
        mapped = self.parameter_lookup[parameter]
        if isinstance(mapped, dict):
            raise TypeError(
                f"'{parameter}' uses a custom get/set spec and cannot be "
                "translated to a Connections/Components path."
            )
        return mapped

    def get_parameter(self, parameter: str) -> float:
        """Get the value of a parameter.

        Parameters
        ----------
        parameter : str
            Name of the parameter as defined in the parameter lookup.

        Returns
        -------
        float
            Value of the parameter.
        """
        if parameter not in self.parameter_lookup:
            raise KeyError(f"'{parameter}' is not in parameter_lookup.")
        mapped = self.parameter_lookup[parameter]
        if isinstance(mapped, dict):
            if "get" not in mapped:
                raise AttributeError(f"'{parameter}' is write-only.")
            return mapped["get"]()
        if mapped[0] == "Connections":
            return self.nw.get_conn(mapped[1]).get_attr(mapped[2]).val
        elif mapped[0] == "Components":
            return self.nw.get_comp(mapped[1]).get_attr(mapped[2]).val

    def set_parameters(self, **kwargs) -> None:
        """Set the values of parameters.

        Parameters
        ----------
        **kwargs :
            Values by parameter name as defined in the parameter lookup,
            pass a dictionary for names with spaces:
            :code:`set_parameters(**{"evaporator pinch": 5})`.
        """
        conn_params = {}
        comp_params = {}
        for param, value in kwargs.items():
            if param not in self.parameter_lookup:
                raise KeyError(
                    f"The parameter '{param}' is not in parameter_lookup. "
                    f"Available: {', '.join(self.parameter_lookup)}."
                )
            mapped = self.parameter_lookup[param]
            if isinstance(mapped, dict):
                if "set" not in mapped:
                    raise AttributeError(f"'{param}' is read-only.")
                mapped["set"](value)
            else:
                obj_type, label, attr = mapped
                if obj_type == "Connections":
                    conn_params.setdefault(label, {})[attr] = value
                elif obj_type == "Components":
                    comp_params.setdefault(label, {})[attr] = value

        for label, params in conn_params.items():
            self.nw.get_conn(label).set_attr(**params)
        for label, params in comp_params.items():
            self.nw.get_comp(label).set_attr(**params)

    def solve_model_design(self, **kwargs) -> None:
        """Set parameters and solve the model in design mode.

        Parameters
        ----------
        **kwargs :
            Values by parameter name, see :py:meth:`set_parameters`.
        """
        self.set_parameters(**kwargs)

        self._solved = False
        self.nw.solve("design")

        if self.nw.status == 0:
            self._solved = True
            # path =
            # self.nw.export("stable_solution")
            # self._stable_solution = path
            # save the stable solution for later use in case of model corruption
        # is not required in this example, but could lead to handling some
        # stuff
        elif self.nw.status == 1:
            self._solved = False
        elif self.nw.status in [2, 3, 99]:
            # in this case model is very likely corrupted!!
            # fix it by running a presolve using the stable solution
            self._solved = False
            self.nw.solve("design", init_only=True, init_path=self._stable_solution)

    def solve_model_offdesign(self, **kwargs) -> None:
        """Set parameters and solve the model in offdesign mode.

        The design case must be saved with :py:meth:`save_design` before.

        Parameters
        ----------
        **kwargs :
            Values by parameter name, see :py:meth:`set_parameters`.
        """
        self.set_parameters(**kwargs)

        self._solved = False
        # Check whether the design path is available
        self.nw.solve("offdesign", design_path=self._design_path)

        if self.nw.status == 0:
            self._solved = True
        elif self.nw.status in [1, 2, 3, 99]:
            # in this case model is very likely corrupted!!
            # fix it by running a presolve using the stable solution
            self._solved = False
            # check whether the design path and stable solution path are available
            self.nw.solve(
                "offdesign", init_only=True, design_path=self._design_path, init_path=self._stable_solution
            )

    def create_diagram(self, fluid_name):
        """Create and configure a fluid property diagram for a fluid.

        Override this method to customize the diagram, e.g. to adjust the
        isoline ranges to the operating envelope of your model. The base
        implementation creates subcritical isolines between -20 °C and 200 °C.

        Parameters
        ----------
        fluid_name : str
            Name of the (pure) fluid.

        Returns
        -------
        fluprodia.FluidPropertyDiagram
            Diagram with calculated isolines.

        Note
        ----
        Only the deprecated fluprodia based plot methods use this diagram,
        it will be removed together with them in version 0.14. Customize the
        diagrams of :py:meth:`plot_property_diagram` with its
        :code:`diagram_hook`.
        """
        from fluprodia import FluidPropertyDiagram

        diagram = FluidPropertyDiagram(fluid_name)
        diagram.set_unit_system(self.nw.units)
        diagram.set_isolines_subcritical(-20, 200)
        diagram.calc_isolines()
        return diagram

    def register_diagram(self, fluid_name, diagram):
        """Register a pre-configured fluid property diagram for a fluid.

        A registered diagram replaces an existing cached diagram, which was
        created earlier. This is useful in interactive sessions, where a
        diagram can be configured once and reused for all subsequent plots.

        Parameters
        ----------
        fluid_name : str
            Name of the (pure) fluid.
        diagram : fluprodia.FluidPropertyDiagram
            Diagram with calculated isolines.
        """
        msg = (
            "register_diagram is deprecated and will be removed in version 0.14, "
            "use the diagram_hook of plot_property_diagram instead."
        )
        warnings.warn(msg, FutureWarning, stacklevel=2)
        self._diagram_cache[fluid_name] = diagram

    def _get_diagram(self, fluid_name, strict=False):
        if fluid_name not in self._diagram_cache:
            try:
                self._diagram_cache[fluid_name] = self.create_diagram(fluid_name)
            except Exception as e:
                if strict:
                    raise
                logger.warning(
                    f"Could not create a fluid property diagram for "
                    f"'{fluid_name}' ({type(e).__name__}: {e}). Plots will "
                    "only show the state points without isolines and process "
                    "lines. Overwrite the create_diagram method or register a "
                    "diagram with register_diagram to customize the isoline "
                    "creation."
                )
                self._diagram_cache[fluid_name] = None

        diagram = self._diagram_cache[fluid_name]
        if diagram is None and strict:
            msg = (
                f"A fluid property diagram for '{fluid_name}' could not be "
                "created."
            )
            raise ValueError(msg)
        return diagram

    def supports_fluid_diagram(self, connection_label):
        """Check whether a fluid property diagram is available for the fluid
        of a connection.

        This is the case, if the fluid of the connection is a pure fluid
        (fluprodia does not support mixtures) and the diagram creation via
        :py:meth:`create_diagram` succeeds (or a diagram was registered with
        :py:meth:`register_diagram`).

        Parameters
        ----------
        connection_label : str
            Label of the connection.

        Returns
        -------
        bool
        """
        msg = (
            "supports_fluid_diagram is deprecated and will be removed in "
            "version 0.14, plot_property_diagram raises a ValueError for fluids "
            "it cannot draw."
        )
        warnings.warn(msg, FutureWarning, stacklevel=2)
        if connection_label not in self.nw.conns.index:
            return False
        fluid_name = single_fluid(self.nw.get_conn(connection_label).fluid_data)
        if fluid_name is None:
            return False
        return self._get_diagram(fluid_name) is not None

    def _prepare_diagram_and_process_data(self, connection_label, diagram=None, strict=False):
        if connection_label not in self.nw.conns.index:
            msg = f"There is no connection with the label {connection_label}."
            raise KeyError(msg)

        fluid_name = single_fluid(self.nw.get_conn(connection_label).fluid_data)

        if fluid_name is None:
            msg = (
                f"The fluid of connection {connection_label} is a mixture, "
                "which is not supported by fluprodia. The plot will only show "
                "the state points without isolines and process lines."
            )
            if strict:
                raise ValueError(msg)
            logger.warning(msg)
            _, points = get_plotting_data(self.nw, connection_label)
            return {}, points, None

        if diagram is None:
            diagram = self._get_diagram(fluid_name, strict=strict)

        processes, points = get_plotting_data(self.nw, connection_label)

        if diagram is None:
            return {}, points, None

        processes = {
            key: diagram.calc_individual_isoline(**value)
            for key, value in processes.items()
            if value is not None
        }

        return processes, points, diagram

    def _plot_processes_and_states(self, ax, processes, points, x_property, y_property):

        for label, values in processes.items():
            _ = ax.plot(values[x_property], values[y_property], label=label, color="tab:red", zorder=10000)

        for label, point in points.items():
            _ = ax.scatter(point[x_property], point[y_property], label=label, color="tab:red", zorder=10000)

    def plot_Ts_diagram_matplotlib(self, connection_label, ax=None, save_dir=None, figsize=None, xlim=None, ylim=None, diagram=None, strict=False):
        """Plot the process into a Ts diagram.

        Parameters
        ----------
        connection_label : str
            Label of any connection of the process to plot.
        ax : matplotlib.axes.Axes, optional
            Axes to plot into.
        save_dir : str, optional
            Directory to save the figure to.
        figsize : tuple, optional
            Figure size for a new figure.
        xlim : tuple, optional
            x axis limits.
        ylim : tuple, optional
            y axis limits.
        diagram : fluprodia.FluidPropertyDiagram, optional
            Pre-configured diagram to use instead of the one from
            :py:meth:`create_diagram`.
        strict : bool, optional
            Raise instead of falling back to a state point only plot, if no
            diagram is available for the fluid, default False.

        Returns
        -------
        tuple
            matplotlib figure and axes.
        """
        msg = (
            "plot_Ts_diagram_matplotlib is deprecated and will be removed in version 0.14, "
            "use plot_property_diagram(..., 'Ts') instead."
        )
        warnings.warn(msg, FutureWarning, stacklevel=2)

        from matplotlib import pyplot as plt

        if ax is None:
            fig, ax = plt.subplots(figsize=figsize or (10, 6))
        else:
            fig = ax.get_figure()

        processes, points, diagram = self._prepare_diagram_and_process_data(
            connection_label, diagram=diagram, strict=strict
        )

        x_min, x_max = xlim or self._make_cycle_plot_limits(points, "s", "lin")
        if ylim:
            y_min, y_max = ylim
        elif diagram is None:
            y_min, y_max = self._make_cycle_plot_limits(points, "T", "lin")
        else:
            conn = self.nw.get_conn(connection_label)
            fluid_name = single_fluid(conn.fluid_data)
            ureg = self.nw.units.get_ureg()
            T_unit = self.nw.units.get_default('temperature')
            T_crit = ureg.Quantity(conn.fluid.wrapper[fluid_name]._T_crit, 'K').m_as(T_unit)
            y_min, y_max = self._make_cycle_plot_limits(points, "T", "lin", clamp_max=T_crit)

        if diagram is None:
            ax.set_xlim(x_min, x_max)
            ax.set_ylim(y_min, y_max)
            ax.set_xlabel(
                f"specific entropy in {self.nw.units.get_default('entropy')}"
            )
            ax.set_ylabel(
                f"temperature in {self.nw.units.get_default('temperature')}"
            )
        else:
            diagram.draw_isolines(
                fig, ax, "Ts", x_min, x_max, y_min, y_max,
                isoline_data={
                    "Q": {"values": np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])},
                }
            )
        self._plot_processes_and_states(ax, processes, points, "s", "T")

        if save_dir:
            fig.savefig(f"{save_dir}/ts_diagram.svg", bbox_inches="tight")

        return fig, ax

    def plot_logph_diagram_matplotlib(self, connection_label, ax=None, save_dir=None, figsize=None, xlim=None, ylim=None, diagram=None, strict=False):
        """Plot the process into a logph diagram.

        Parameters
        ----------
        connection_label : str
            Label of any connection of the process to plot.
        ax : matplotlib.axes.Axes, optional
            Axes to plot into.
        save_dir : str, optional
            Directory to save the figure to.
        figsize : tuple, optional
            Figure size for a new figure.
        xlim : tuple, optional
            x axis limits.
        ylim : tuple, optional
            y axis limits.
        diagram : fluprodia.FluidPropertyDiagram, optional
            Pre-configured diagram to use instead of the one from
            :py:meth:`create_diagram`.
        strict : bool, optional
            Raise instead of falling back to a state point only plot, if no
            diagram is available for the fluid, default False.

        Returns
        -------
        tuple
            matplotlib figure and axes.
        """
        msg = (
            "plot_logph_diagram_matplotlib is deprecated and will be removed in version 0.14, "
            "use plot_property_diagram(..., 'ph') instead."
        )
        warnings.warn(msg, FutureWarning, stacklevel=2)

        from matplotlib import pyplot as plt

        if ax is None:
            fig, ax = plt.subplots(figsize=figsize or (10, 6))
        else:
            fig = ax.get_figure()

        processes, points, diagram = self._prepare_diagram_and_process_data(
            connection_label, diagram=diagram, strict=strict
        )

        x_min, x_max = xlim or self._make_cycle_plot_limits(points, "h", "lin")
        if ylim:
            y_min, y_max = ylim
        elif diagram is None:
            y_min, y_max = self._make_cycle_plot_limits(points, "p", "log")
        else:
            conn = self.nw.get_conn(connection_label)
            fluid_name = single_fluid(conn.fluid_data)
            ureg = self.nw.units.get_ureg()
            p_unit = self.nw.units.get_default('pressure')
            p_crit = ureg.Quantity(conn.fluid.wrapper[fluid_name]._p_crit, 'Pa').m_as(p_unit)
            y_min, y_max = self._make_cycle_plot_limits(points, "p", "log", clamp_max=p_crit)

        if diagram is None:
            ax.set_yscale("log")
            ax.set_xlim(x_min, x_max)
            ax.set_ylim(y_min, y_max)
            ax.set_xlabel(
                f"specific enthalpy in {self.nw.units.get_default('enthalpy')}"
            )
            ax.set_ylabel(
                f"pressure in {self.nw.units.get_default('pressure')}"
            )
        else:
            diagram.draw_isolines(
                fig, ax, "logph", x_min, x_max, y_min, y_max,
                isoline_data={
                    "s": {"values": np.array([])},
                    "Q": {"values": np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])},
                }
            )
        self._plot_processes_and_states(ax, processes, points, "h", "p")

        if save_dir:
            fig.savefig(f"{save_dir}/log_ph_diagram.svg", bbox_inches="tight")

        return fig, ax

    def plot_QT_diagram_matplotlib(self, heatexchanger_label, ax=None, save_dir=None, figsize=None):
        """Plot the Q-T diagram of a heat exchanger with sections.

        Parameters
        ----------
        heatexchanger_label : str
            Label of the heat exchanger.
        ax : matplotlib.axes.Axes, optional
            Axes to plot into.
        save_dir : str, optional
            Directory to save the figure to.
        figsize : tuple, optional
            Figure size for a new figure.

        Returns
        -------
        tuple
            matplotlib figure and axes.
        """
        msg = (
            "plot_QT_diagram_matplotlib is deprecated and will be removed in version 0.14, "
            "use plot_QT_diagram instead."
        )
        warnings.warn(msg, FutureWarning, stacklevel=2)

        from matplotlib import pyplot as plt

        if ax is None:
            fig, ax = plt.subplots(figsize=figsize or (10, 6))
        else:
            fig = ax.get_figure()

        heatex = self.nw.get_comp(heatexchanger_label)

        ax.plot(heatex.Q_sections.val, heatex.T_hot_sections.val, "o-", color="red")
        ax.plot(heatex.Q_sections.val, heatex.T_cold_sections.val, "o-", color="blue")
        ax.set_ylabel(f"temperature in {self.nw.units.default['temperature']}")
        ax.set_xlabel(f"heat transferred in {self.nw.units.default['heat']}")

        if save_dir:
            fig.savefig(f"{save_dir}/qt_diagram.svg", bbox_inches="tight")

        return fig, ax

    def plot_property_diagram(self, connection_label, diagram_type="ph", **kwargs):
        """Plot a property diagram of a part of the model with matplotlib.

        Parameters
        ----------
        connection_label : str
            Label of any connection of the fluid branch to plot.

        diagram_type : str
            Type of diagram, vertical axis first, e.g. :code:`"ph"` or
            :code:`"Ts"`.

        kwargs
            See :py:func:`tespy.plotting.plot_property_diagram`.

        Returns
        -------
        matplotlib.axes.Axes
        """
        from tespy.plotting import plot_property_diagram
        return plot_property_diagram(self.nw, connection_label, diagram_type, **kwargs)

    def plot_property_diagram_plotly(self, connection_label, diagram_type="ph", **kwargs):
        """Plot a property diagram of a part of the model with Plotly, see
        :py:meth:`plot_property_diagram` and
        :py:func:`tespy.plotting.plot_property_diagram_plotly`.

        Returns
        -------
        plotly.graph_objects.Figure
        """
        from tespy.plotting import plot_property_diagram_plotly
        return plot_property_diagram_plotly(
            self.nw, connection_label, diagram_type, **kwargs
        )

    def plot_QT_diagram(self, heatexchanger_label, **kwargs):
        """Plot the Q-T diagram of a heat exchanger with matplotlib.

        Parameters
        ----------
        heatexchanger_label : str, list
            Label of the heat exchanger, or a list of labels to draw several
            heat exchangers next to each other.

        kwargs
            See :py:func:`tespy.plotting.plot_QT_diagram`.

        Returns
        -------
        matplotlib.axes.Axes
        """
        from tespy.plotting import plot_QT_diagram

        components = (
            self.nw.get_comp(heatexchanger_label)
            if isinstance(heatexchanger_label, str)
            else [self.nw.get_comp(label) for label in heatexchanger_label]
        )
        return plot_QT_diagram(components, **kwargs)

    def plot_QT_diagram_plotly(self, heatexchanger_label, **kwargs):
        """Plot the Q-T diagram of a heat exchanger with Plotly, see
        :py:meth:`plot_QT_diagram` and
        :py:func:`tespy.plotting.plot_QT_diagram_plotly`.

        Returns
        -------
        plotly.graph_objects.Figure
        """
        from tespy.plotting import plot_QT_diagram_plotly

        components = (
            self.nw.get_comp(heatexchanger_label)
            if isinstance(heatexchanger_label, str)
            else [self.nw.get_comp(label) for label in heatexchanger_label]
        )
        return plot_QT_diagram_plotly(components, **kwargs)

    def _make_cycle_plot_limits(self, states: list, quantity: str, scale: str, padding_rel=0.1, clamp_max=None) -> tuple:
        """Automatically retrieve the limits for an axes based on the process
        point limits in one axis

        Parameters
        ----------
        states : list
            List of process states
        quantity : str
            Name of the quantity, e.g. :code:`T`, :code:`h`
        scale : str
            Scale of the axis to plot on
        padding_rel : float, optional
            relative difference to overall distance between min and max value,
            by default 0.1
        clamp_max : float, optional
            if provided, the upper bound is computed using
            :code:`max(max_val, clamp_max)` so the axis always reaches at least
            this value (plus padding)

        Returns
        -------
        tuple
            minimum and maximum value for axis
        """
        all_values = [point[quantity] for point in states.values()]
        min_val = min(all_values)
        max_val = max(all_values)
        if clamp_max is not None:
            max_val = max(max_val, clamp_max)

        if scale == 'lin':
            delta_val = max_val - min_val
            ax_min_val = min_val - padding_rel * delta_val
            ax_max_val = max_val + padding_rel * delta_val
        elif scale == 'log':
            delta_val = np.log10(max_val) - np.log10(min_val)
            ax_min_val = 10 ** (np.log10(min_val) - padding_rel * delta_val)
            ax_max_val = 10 ** (np.log10(max_val) + padding_rel * delta_val)

        return ax_min_val, ax_max_val

    def save_design(self, path=None) -> None:
        """Save current network state as the design reference.

        Parameters
        ----------
        path : str, optional
            File to save the state to, default: :code:`None`, which keeps
            the state in memory.
        """
        if path is not None:
            self.nw.save(path)
            self._design_path = path
        else:
            self._design_path = self.nw.save()

    def run_exergy_analysis(self, Tamb, pamb, E_F, E_P, E_L=None):
        """Run an exergy analysis via exerpy and cache the result.

        Parameters
        ----------
        Tamb : float
            Ambient temperature in °C.
        pamb : float
            Ambient pressure in bar.
        E_F : dict
            Fuel exergy definition, e.g. :code:`{'inputs': [...], 'outputs': [...]}`.
        E_P : dict
            Product exergy definition.
        E_L : dict, optional
            Loss exergy definition.

        Returns
        -------
        exerpy.ExergyAnalysis
        """
        from exerpy import ExergyAnalysis
        kwargs = {'E_F': E_F, 'E_P': E_P}
        if E_L is not None:
            kwargs['E_L'] = E_L
        self._ean = ExergyAnalysis.from_tespy(self.nw, Tamb + 273.15, pamb * 1e5)
        self._ean.analyse(**kwargs)
        return self._ean

    def sensitivity_analysis(self, param_dict=None, result_param_list=None, mode='design', postproc_func=None) -> pd.DataFrame:
        """
        Parameters
        ----------
        param_dict : dict
            A dictionary of parameter names and lists of values to be used in
            the sensitivity analysis. All lists must have the same length,
            which determines the number of simulations to be run.
        result_param_list : list, optional
            Names of model parameters (from :meth:`_parameter_lookup`) to
            record after each simulation step.
        mode : str, optional
            :code:`'design'` or :code:`'offdesign'`. Default is :code:`'design'`.
        postproc_func : callable, optional
            A function :code:`postproc_func(model) -> dict | None` called after
            each successful solve. Use it to run any postprocessing - e.g.
            an exergy analysis, custom KPI calculation, or result export.
            The returned dict (if any) is merged into the result row as
            additional columns alongside :code:`result_param_list`. If the
            function returns :code:`None` no extra columns are added. Any
            other return value is ignored with a :code:`FutureWarning` and
            will raise an error in version 0.13. The keys of the
            dict must not be names of :code:`param_dict` or
            :code:`result_param_list`, otherwise a :code:`ValueError` is
            raised.

            Example - adding a custom KPI as column::

                def heat_in_MW(model):
                    return {"Q in MW": model.get_parameter("Q") / 1e6}

                hp.sensitivity_analysis(
                    param_dict={"T_geo": [8, 9, 10, 11]},
                    result_param_list=["Q"],
                    postproc_func=heat_in_MW,
                )

            Example - running an exergy analysis after each offdesign solve::

                def run_exergy(model):
                    model.run_exergy_analysis(Tamb, pamb, E_F, E_P)

                hp.sensitivity_analysis(
                    param_dict={"T_geo": [8, 9, 10, 11]},
                    result_param_list=["epsilon"],
                    mode="offdesign",
                    postproc_func=run_exergy,
                )

        Returns
        -------
        pandas.core.frame.DataFrame
            DataFrame with input parameter columns and result columns.
        """
        if param_dict is None:
            raise ValueError(
                "Parameters need to be provided for the sensitivity analysis."
            )
        # never enter kwarg=[] in function signature!
        if result_param_list is None:
            result_param_list = []

        self._check_parameter_lengths(param_dict)

        result_rows = []
        keys = list(param_dict.keys())
        input_values = np.array(list(param_dict.values())).T

        # check current state of model and get nearest to current state, the
        # current value of write-only parameters is not known
        readable = []
        for i, k in enumerate(keys):
            mapped = self.parameter_lookup.get(k)
            if not isinstance(mapped, dict) or "get" in mapped:
                readable.append(i)
        start_idx = 0
        if readable:
            current_values = [self.get_parameter(keys[i]) for i in readable]
            distances = cdist([current_values], input_values[:, readable])[0]
            start_idx = int(np.argmin(distances))

        # sort following simulations and force starting with the nearest to
        # current state
        order = self._order_min_change(input_values, start_idx=start_idx)
        sorted_input = input_values[order]

        # Sensitivity analysis loop:
        for row_num, row in enumerate(sorted_input):
            input_dict = {keys[i]: row[i] for i in range(len(keys))}
            if mode == 'offdesign':
                self.solve_model_offdesign(**input_dict)
            else:
                self.solve_model_design(**input_dict)

            if self.nw.status > 1:
                # TODO: get an example, which actually would trigger this
                # and then implement a respective logic
                # previous_input = {
                #     keys[i]: sorted_input[row_num - 1][i]
                #     for i in range(len(keys))
                # }
                # self._intermediate_simulations(previous_input, input_dict)

                # if self.nw.status > 1:
                result_rows.append({
                    **input_dict,
                    **{param: None for param in result_param_list}
                })
                continue

            result_row = {
                **input_dict,
                **self.get_results(result_param_list),
            }
            if postproc_func is not None:
                postproc_results = postproc_func(self)
                if postproc_results is None:
                    postproc_results = {}
                elif not isinstance(postproc_results, dict):
                    warnings.warn(
                        "The postproc_func must return a dictionary or None, "
                        f"not {type(postproc_results).__name__}. The value "
                        "is ignored, this will raise an error in version "
                        "0.13.",
                        FutureWarning, stacklevel=2
                    )
                    postproc_results = {}
                duplicates = [k for k in postproc_results if k in result_row]
                if duplicates:
                    raise ValueError(
                        "The postproc_func returned names that are already "
                        "used by a parameter or result column: "
                        f"{', '.join(map(str, duplicates))}. Rename them."
                    )
                result_row.update(postproc_results)
            result_rows.append(result_row)

        results = pd.DataFrame(result_rows)
        results["_idx"] = order
        return results.sort_values(by="_idx").drop(columns="_idx").reset_index(drop=True)

    # Method for checking the parameter lengths
    def _check_parameter_lengths(self, param_dict=None):
        lengths = [len(v) for v in param_dict.values()]
        if len(set(lengths)) != 1:
            raise ValueError(
                "All parameters in the sensitivity dictionary must have "
                "the same number of values."
            )

    # Method for ordering function -
    @staticmethod
    def _order_min_change(points: np.ndarray, start_idx: int = 0) -> np.ndarray:
        """Greedy heuristic: always go to the nearest unvisited point."""
        n = len(points)
        dist = cdist(points, points)
        order = [start_idx]
        visited = set(order)
        while len(order) < n:
            last = order[-1]
            # pick nearest unvisited
            candidates = [(i, dist[last, i]) for i in range(n) if i not in visited]
            next_idx = min(candidates, key=lambda x: x[1])[0]
            order.append(next_idx)
            visited.add(next_idx)
        return order

    # Method for handling large step changes
    # def _intermediate_simulations(self, start: dict, end: dict) -> None:

    #     """Run simulation at intermediate design points for more stability."""
    #     n=0
    #     num_steps= 2
    #     max_n=10
    #     while n< max_n:
    #         intermediate_points = {
    #             param: np.linspace(start[param], end[param], num_steps).tolist()
    #             for param in range(len(start))
    #             }
    #         for step in range(num_steps-1):
    #             try:
    #                 self.solve_model_design(
    #                     {key: value[step] for key, value in intermediate_points.items()}
    #                     )

    #             except Exception as e:
    #                 print(f"Error solving model at intermediate point {step}: {e}")
    #                 for param, value in enumerate(end):
    #                     start[param]= intermediate_points[param][step]
    #                     num_steps*=2
    #                     n+=1
    #                 continue
    #             else:
    #                 continue

    #     else:
    #         raise Exception("Simulation failed. Max iteration reached for intermediate simulation step increase.")

    def solve_model(self, **kwargs) -> None:
        """Solve the model in an optimization, to be implemented by the
        subclass.

        Parameters
        ----------
        **kwargs :
            Values by parameter name, see :py:meth:`set_parameters`.
        """
        msg = (
            "For the usage of the optimization please implement a concrete "
            "method called 'solve_model' in your class. For example, you "
            "could directly wire to the 'solve_model_design' method."
        )
        raise NotImplementedError(msg)

    def get_objectives(self, objective_list: list) -> list:
        """Get the values of the objectives of an optimization.

        Parameters
        ----------
        objective_list : list
            Names of the parameters as defined in the parameter lookup.

        Returns
        -------
        list
            Values of the parameters.
        """
        return [self.get_parameter(obj) for obj in objective_list]

    def optimize(self, algorithm, termination, variables: dict, constraints: dict = None, objective: list = None, minimize_flags: list = None, kpi: list = None, seed: int = None) -> tuple:
        """Run a pymoo optimization and return the full evaluation log and the pymoo result.

        Parameters
        ----------
        algorithm :
            A pymoo algorithm instance, e.g. :code:`PSO(pop_size=20)`.
        termination :
            Pymoo termination criterion, e.g. :code:`("n_gen", 50)`.
        variables : dict
            Decision variables mapping parameter name to :code:`{"min": ..., "max": ...}`.
        constraints : dict, optional
            Inequality constraints mapping parameter name to
            :code:`{"min": ..., "max": ...}` with one or both bounds. A bound
            is a number or the name of another parameter, e.g.
            :code:`{"p_extraction_1": {"min": "p_extraction_2"}}` enforces
            :code:`p_extraction_1 >= p_extraction_2`.
        objective : list, optional
            Names of model parameters to use as objectives.
        minimize_flags : list, optional
            One :code:`bool` per objective; :code:`True` minimizes,
            :code:`False` maximizes. Defaults to minimization for all.
        kpi : list, optional
            Additional parameter names to record in the log alongside the
            objectives.
        seed : int, optional
            Seed of the random numbers of the algorithm, for a reproducible
            optimization.

        Returns
        -------
        tuple
            A :code:`(log, result)` tuple where :code:`log` is a
            :code:`pandas.DataFrame` of every evaluated individual (including
            infeasible ones) and :code:`result` is the pymoo result object.
            When constraints are active, filter :code:`log` for feasibility
            before selecting the optimum. :code:`result.X` and
            :code:`result.F` already contain only feasible solutions.
        """
        from pymoo.optimize import minimize as pymoo_minimize

        problem = OptimizationProblem(
            self,
            variables=variables,
            constraints=constraints,
            objective=objective,
            minimize=minimize_flags,
            kpi=kpi,
        )

        result = pymoo_minimize(
            problem=problem,
            algorithm=algorithm,
            termination=termination,
            seed=seed,
        )
        return pd.DataFrame(problem.log), result
