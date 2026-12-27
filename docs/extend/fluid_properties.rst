.. _fluid_properties_label:

Fluid properties
================
The default fluid property engine `CoolProp <https://coolprop.org/>`_. All
available fluids can be found on their homepage. Also see :cite:`Bell2014`.
Since version 0.7 of TESPy it is possible to use other engines. TESPy supports
one additional predefined engine, which can be used to fit functions to simple
custom fluid property data, the :code:`IncompressibleFluidWrapper`. See
:ref:`this section <incompressible_wrapper_label>` for more information.

TESPy also includes a wrapper for
`thermopack <https://github.com/thermotools/thermopack>`__, which provides
cubic and SAFT type equations of state with fast and robust mixture flash
routines. See :ref:`this section <thermopack_wrapper_label>` for more
information. The performance of the different engines is compared in this
:ref:`notebook <fluid_property_backends_label>`.

On top, there are two additional predefined engines, which are untested but may
serve as an inspiration for you to create your own one, i.e.

- the `iapws <https://github.com/jjgomera/iapws/>`_ library and
- the `pyromat <https://github.com/chmarti1/PYroMat/>`_ library.

For each fluid you can specify, which library should be used, and you can easily
implement your own engine, for example, if your fluid is not available through
the predefined engines, or you need a different implementation of the fluid
properties of a specific fluid. Further below on this page we have added an
example implementation of the KKH polynomial formulation to illustrate, how you
can integrate your own engine into TESPy.

CoolProp
--------
CoolProp is the default fluid property back end of TESPy. It provides different
back ends for different applications and allows calling mixture functions.

Available back ends
^^^^^^^^^^^^^^^^^^^
CoolProp provides multiple back ends for fluid property calculation. The
back ends vary in calculation speed and calculation accuracy. It is possible
to choose from the following back ends:

- :code:`HEOS`: Helmhotz Equation Of State with highest accuracy and lowest
  calculation speed. **This is the default back end!**
- :code:`REFPROP`: Highest accuracy and highest convergence stability.
  **This back end is not free**, a separate
  `REFPROP <https://www.nist.gov/srd/refprop>`__ license is required.
- :code:`BICUBIC`: Tabular back end with high accuracy and very high
  calculation speed.
- :code:`TTSE`: Tabular back end with lowest accuracy and very high calculation
  speed.
- :code:`INCOMP`: Back end for incompressible fluids.
- :code:`IF97`: Back end for the IAPWS-IF97 of water, very accurate and much
  higher calculation speed than :code:`HEOS`. Due to a bug in the CoolProp
  back end this option is instable, for more information see the
  `CoolProp issue #1918 <https://github.com/CoolProp/CoolProp/issues/1918/>`_.

For more information on the back ends please visit the CoolProp online
documentation.

Pure and pseudo-pure fluids
^^^^^^^^^^^^^^^^^^^^^^^^^^^
CoolProp covers the most important fluids such as water, air as a pseudo-pure
fluid as well as its components, several fuels and refrigerants etc.. Look for
the aliases in the list of
`fluids <https://coolprop.org/fluid_properties/PurePseudoPure.html>`__.
All fluids provided in this list cover liquid and gaseous state and the
two-phase region.

Incompressible fluids
^^^^^^^^^^^^^^^^^^^^^
If you are looking for heat transfer fluids, the list of incompressible
`fluids <https://coolprop.org/fluid_properties/Incompressibles.html>`__
might be interesting for you. In contrast to the pure fluids, the properties
cover liquid state only.

Binary incompressible mixtures (such as aqueous propylene glycol, :code:`MPG`
and :code:`APG`) follow the pattern:

.. code-block:: text

    INCOMP::<FLUID>[<x>]|<fraction_type>

Here :code:`<x>` is the fraction of the secondary component (for example,
propylene glycol) listed in CoolProp's incompressible fluids documentation, and
:code:`<fraction_type>` must match that fluid's native basis (:code:`mass` or
:code:`volume`), for example :code:`INCOMP::MPG[0.5]|mass` or
:code:`INCOMP::APG[0.38]|volume`.

.. note::

    TESPy calls CoolProp's low-level :code:`AbstractState` interface
    (:code:`set_mass_fractions`, :code:`set_mole_fractions`, and
    :code:`set_volu_fractions`). CoolProp's high-level :code:`PropsSI` function
    parses concentration strings directly. Because of this API difference,
    :code:`PropsSI` shorthand such as :code:`INCOMP::APG-38%` and untyped
    fractions such as :code:`INCOMP::APG[0.38]` raise a :code:`ValueError` in
    TESPy. Passing a basis that differs from the fluid's native definition (for
    example :code:`INCOMP::APG[0.38]|mass`) also raises a :code:`ValueError`,
    because CoolProp does not implement composition conversion for
    incompressible mixtures.

    Conversely, :code:`PropsSI` rejects TESPy's :code:`|<fraction_type>`
    suffix. When sharing an incompressible binary mixture identifier between
    TESPy and :code:`PropsSI`, store the TESPy string and strip the suffix
    before calling :code:`PropsSI`:

    .. code-block:: python

        >>> from CoolProp.CoolProp import PropsSI
        >>> from tespy.tools.fluid_properties import CoolPropWrapper
        >>> tespy_fluid = "INCOMP::APG[0.38]|volume"
        >>> backend, fluid = tespy_fluid.split("::")
        >>> propssi_fluid = tespy_fluid.split("|")[0]
        >>> h_tespy = CoolPropWrapper(fluid, backend).h_pT(1e5, 263.15)
        >>> h_propssi = PropsSI("H", "P", 1e5, "T", 263.15, propssi_fluid)
        >>> round(h_tespy - h_propssi, 6)
        0.0

If you have measurement data or data from manufacturer data sheets and want to
use these in your TESPy model, TESPy can create fitting functions for these
with the :code:`IncompressibleFluidWrapper`. See
:ref:`this section <incompressible_wrapper_label>` for more information.

Fluid mixtures
^^^^^^^^^^^^^^
TESPy provides support for the following built-in mixture rules:

- :code:`ideal-cond`: gaseous mixtures **with flash calculations for water** (default).
- :code:`ideal`: gaseous mixtures **without flash calculations**.
- :code:`incompressible`: mass-weighted mixtures of CoolProp incompressible fluids.
- :code:`humidair`: humid-air mixtures via CoolProp's :code:`HAPropsSI`.
- :code:`forced-gas`: like :code:`ideal`, but forces the gas phase for water at saturation.

These mixtures are handled externally by TESPy by using the pure fluid
properties of CoolProp and then applying the respective mixing rules, read more
about it :ref:`here <mixture_routines_label>`.  Custom mixing rules can also be
registered at runtime - see the same section for details.

More accurate formulations are available directly through CoolProp, which
provides mixture models for its :code:`HEOS` and :code:`REFPROP` back ends.

CoolProp/REFPROP mixtures (zeotropic fluids)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Zeotropic mixtures such as refrigerant blends (e.g. isobutane/isopentane for
ORC applications, R410A, R404A) can be used via the CoolProp/REFPROP backend.
The fluid name follows the pattern:

.. code-block:: text

    <BACKEND>::<FLUID1>[<x1>]&<FLUID2>[<x2>]|<fraction_type>

where :code:`<BACKEND>` is :code:`REFPROP` or :code:`HEOS`, the fraction
values :code:`x1`, :code:`x2`, ... sum to 1, and :code:`<fraction_type>` is
either :code:`mass` (mass fractions) or :code:`molar` (mole fractions).
The :code:`|<fraction_type>` suffix is required because TESPy passes the
fractions to CoolProp's low-level :code:`AbstractState` interface
(:code:`set_mass_fractions` or :code:`set_mole_fractions`). CoolProp's
high-level :code:`PropsSI` function rejects the :code:`|<fraction_type>`
suffix and interprets untyped :code:`HEOS` mixture fractions on a molar basis,
so convert mass fractions to mole fractions before stripping the suffix for
:code:`PropsSI`.
The CoolProp fluid names and their aliases work with both back ends. With the
:code:`REFPROP` back end the REFPROP fluid file names (e.g. :code:`ISOBUTAN`)
are accepted as well, for example:

.. code-block:: text

    REFPROP::Isobutane[0.5]&Isopentane[0.5]|mass

To use this in a connection, specify the full name as the fluid key:

.. code-block:: python

    c.set_attr(fluid={"REFPROP::Isobutane[0.5]&Isopentane[0.5]|mass": 1})

You can also use the free :code:`HEOS` back end:

.. code-block:: python

    c.set_attr(fluid={"HEOS::Isobutane[0.5]&Isopentane[0.5]|mass": 1})

.. note::

    When using mixtures with the :code:`HEOS` back end we recommend CoolProp
    version 8.1 or higher. Earlier versions are much slower and their mixture
    flash routines fail frequently. Compared to REFPROP there are few
    limitations:

    - Models solve several times slower than with REFPROP.
    - Individual flash calculations can still fail, especially for near
      azeotropic blends and at pressures towards the critical point.
    - Interaction parameters are not available for every pair of fluids,
      e.g. ammonia and water cannot be combined.

A complete heat pump example with a zeotropic mixture is available as a
:ref:`how-to guide <zeotropic_heat_pump_label>`, a comparison of the engines
for mixtures in :ref:`this notebook <fluid_property_backends_label>`.

.. _incompressible_wrapper_label:

IncompressibleFluidWrapper
--------------------------
You can use the :code:`IncompressibleFluidWrapper` engine of TESPy to model a
fluid based on your own data. To do this, you need tabular data as function of
temperature:

- Mass density
- Mass specific heat capacity
- Dynamic viscosity

The :code:`IncompressibleFluidWrapper` will automatically fit functions to your
data:

- density and heat capacity through linear interpolation:
  :math:`f\left(T\right) = A + B \cdot T`
- viscosity through an exponential polynomial equation
  :math:`\eta\left(T\right) = e ^ {\frac{A}{T ^ 3} + \frac{B}{T ^ 2} + \frac{C}{T} + D}`

Enthalpy and entropy are derived from heat capacity and density consistent
with the Gibbs relation :math:`dh = T \cdot ds + v \cdot dp`.

We can make use of the engine as shown in the example below. First, we set up
a very simple system, just a flow of fluid through a heat exchanger.

.. code-block:: python

    >>> from tespy.components import Sink
    >>> from tespy.components import Source
    >>> from tespy.components import SimpleHeatExchanger
    >>> from tespy.connections import Connection
    >>> from tespy.networks import Network
    >>> from tespy.tools.fluid_properties import IncompressibleFluidWrapper
    >>> import numpy as np
    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(
    ...     temperature="°C",
    ...     pressure="bar",
    ...     pressure_difference="bar",
    ...     heat="kW"
    ... )

    >>> heatexchanger = SimpleHeatExchanger("heat exchanger")

    >>> so = Source("source")
    >>> si = Sink("sink")

    >>> c1 = Connection(so, "out1", heatexchanger, "in1", label="c1")
    >>> c2 = Connection(heatexchanger, "out1", si, "in1", label="c2")

    >>> nw.add_conns(c1, c2)

Next, we have to prepare our data to be utilized by TESPy. The information
required needs to be passed in SI units and must be gridded with the same
spacing of temperature for all measurements.

The example uses an excerpt of the data of a heat transfer oil from the
ISTpure Data Sheet - Standard Heat Transfer Oil, page 3,
https://de.scribd.com/document/553659821/ISTpure-Data-Sheet-Standard-Heat-Transfer-Oil.
Note that fitting the viscosity requires at least 4 datapoints.

.. code-block:: python

    >>> fluid_kwargs = {
    ...     "temperature_data": np.array(
    ...         [0, 50, 100, 150, 200, 250, 300]
    ...     ) + 273.15,  # K
    ...     "density_data": np.array(
    ...         [890, 857, 823, 789, 756, 722, 689]
    ...     ),  # kg/m3
    ...     "heat_capacity_data": np.array(
    ...         [1894, 2076, 2259, 2442, 2625, 2807, 2990]
    ...     ),  # J/kgK
    ...     "viscosity_data": np.array(
    ...         [160, 11.0, 3.40, 1.70, 1.00, 0.64, 0.45]
    ...     ) * 1e-3,  # Pa*s
    ...     "conductivity_data": np.array(
    ...         [0.1361, 0.1325, 0.1287, 0.1248, 0.1208, 0.1165, 0.1123]
    ...     )  # W/m/K
    ... }

.. attention::

    The keys of the dictionary must be named :code:`temperature_data`,
    :code:`density_data`, :code:`heat_capacity_data` and
    :code:`viscosity_data`!

Then, we can specify the fluid on one of our connections by providing two
additional keywords:

- :code:`fluid_engines` indicating which fluid uses which wrapper class.
- :code:`fluid_wrapper_kwargs` providing for each fluid (if applicable) the
  required data.

.. code-block:: python

    >>> c1.set_attr(
    ...     fluid={"f": 1},
    ...     fluid_engines={"f": IncompressibleFluidWrapper},
    ...     fluid_wrapper_kwargs={"f": fluid_kwargs},
    ... )

We can specify missing boundary conditions and solve the problem.

.. code-block:: python

    >>> c1.set_attr(v=2, p=1, T=30)
    >>> c2.set_attr(p=0.9)
    >>> heatexchanger.set_attr(Q=10)

    >>> nw.solve("design")
    >>> nw.assert_convergence()

.. _thermopack_wrapper_label:

ThermopackWrapper
-----------------
The :code:`ThermopackWrapper` class let's you use TESPy with
`thermopack <https://github.com/thermotools/thermopack>`__. It is not installed
with TESPy by default, you can install it with :code:`uv add thermopack` or
:code:`pip install thermopack`.

Thermopack provides a variety of equations of state, which can be selected
through the back end specification of the fluid:

- the cubic equations of state :code:`PR` (default), :code:`SRK`,
  :code:`VdW`, :code:`RK`, :code:`SW` and :code:`PT`
- the SAFT variants :code:`PC-SAFT`, :code:`sPC-SAFT`, :code:`PCP-SAFT` and
  :code:`SAFT-VR-MIE`
- the CPA variants :code:`CPA-SRK` and :code:`CPA-PR`
- Lee-Kesler :code:`LK`
- the multiparameter back ends :code:`NIST_MEOS`, :code:`MBWR32` and
  :code:`MBWR19`

The fluid names must match thermopack's identifiers, e.g. :code:`C3` for
propane. Mixtures follow the same convention as the CoolProp/REFPROP mixtures
shown above, e.g. :code:`PR::C1[0.9]&C2[0.1]|molar`. The thermopack flash
routines are fast and converge robustly. Compared to the CoolProp HEOS mixture
back end models solve much faster, at the price of the lower accuracy of the
cubic equations of state. For a complete zeotropic heat pump example comparing
thermopack with REFPROP see :ref:`this notebook <zeotropic_heat_pump_label>`.

.. code-block:: python

    >>> from tespy.components import Sink
    >>> from tespy.components import Source
    >>> from tespy.components import Compressor
    >>> from tespy.connections import Connection
    >>> from tespy.networks import Network
    >>> from tespy.tools.fluid_properties.wrappers import ThermopackWrapper

    >>> nwk = Network(iterinfo=False)
    >>> nwk.units.set_defaults(temperature="degC", pressure="bar")

    >>> so = Source("Source")
    >>> cp = Compressor("Compressor")
    >>> si = Sink("Sink")

    >>> c1 = Connection(so, "out1", cp, "in1", label="1")
    >>> c2 = Connection(cp, "out1", si, "in1", label="2")

    >>> nwk.add_conns(c1, c2)

    >>> cp.set_attr(eta_s=0.85)
    >>> c1.set_attr(
    ...     m=1, p=30, T=20,
    ...     fluid={"PR::CO2": 1}, fluid_engines={"CO2": ThermopackWrapper}
    ... )
    >>> c2.set_attr(p=60)

    >>> nwk.solve("design")
    >>> nwk.assert_convergence()
    >>> float(round(c2.T.val, 1))
    81.4

.. attention::

    Thermopack does not implement transport properties, therefore viscosity and
    thermal conductivity are not available. For mixtures, intermediate vapor
    qualities in saturation based lookups are linear interpolations between the
    bubble and dew state.

Using other engines
-------------------
To use any of the other fluid property engines, you can do the following, e.g.
to use the `iapws` back end:

.. code-block:: python

    >>> from tespy.components import Sink
    >>> from tespy.components import Source
    >>> from tespy.components import Turbine
    >>> from tespy.connections import Connection
    >>> from tespy.networks import Network
    >>> from tespy.tools.fluid_properties.wrappers import IAPWSWrapper

    >>> nwk = Network(iterinfo=False)

    >>> so = Source("Source")
    >>> tu = Turbine("Turbine")
    >>> si = Sink("Sink")

    >>> c1 = Connection(so, "out1", tu, "in1", label="1")
    >>> c2 = Connection(tu, "out1", si, "in1", label="2")

    >>> nwk.add_conns(c1, c2)

    >>> tu.set_attr(eta_s=0.9)

    >>> c1.set_attr(
    ...     v=1, p=1e5, T=500,
    ...     fluid={"IF97::H2O": 1}, fluid_engines={"H2O": IAPWSWrapper}
    ... )
    >>> c2.set_attr(p=1e4)

    >>> nwk.solve("design")
    >>> float(round(c2.x.val, 3))
    0.99

    >>> tu.set_attr(eta_s=None)
    >>> c2.set_attr(x=1)

    >>> nwk.solve("design")
    >>> float(round(tu.eta_s.val, 3))
    0.841


Implementing a custom engine
----------------------------
The fluid property calls to different engines have to be masqueraded with
respective wrappers. The implementation of the wrappers for `CoolProp`,
`thermopack`, `iapws` and `pyromat` can be found in the
:py:mod:`fluid_properties.wrappers <tespy.tools.fluid_properties.wrappers>`
module, and serve as example implementations for your own wrappers:

The wrapper for your own engine (or an engine from a different library) has to
inherit from the
:py:class:`FluidPropertyWrapper <tespy.tools.fluid_properties.wrappers.base.FluidPropertyWrapper>`
class. Below we will use the polynomial formulation for **gaseous water** from
:cite:`Knacke1991` as an example. First we import the necessary dependencies.

.. code-block:: python

    >>> import numpy as np
    >>> from tespy.tools.fluid_properties.wrappers import FluidPropertyWrapper
    >>> from tespy.tools.global_vars import GAS_CONSTANT_UNI

Then we set up a new class and implement the methods to calculate enthalpy and
entropy from (pressure and) temperature. The structure and names of the
functions have to match the pattern from the `FluidPropertyWrapper`, in this
case `h_pT`. On top of that, we add a backwards function `T_ph` and a function
to analytically calculate the heat capacity `_cp_pT`, the derivative of the
enthalpy to the temperature. Lastly, to make the calculation of isentropic
efficiencies possible, we can add the equation for change in enthalpy on
isentropic change of pressure for an ideal gas.

.. tip::

    You can also inject :code:`kwargs` from the connection specification to
    your concrete wrapper instance, see the section on
    :ref:`incompressible fluids <incompressible_wrapper_label>`.

.. code-block:: python

    # coefficients       H+       S+       a      b       c    d        M
    >>> COEF = {
    ...    "H2O": [-253.871, -11.750, 34.376, 7.841, -0.423, 0.0, 18.0152],
    ... }

    >>> class KKHWrapper(FluidPropertyWrapper):
    ...
    ...     def __init__(self, fluid, back_end=None, reference_temperature=298.15, **kwargs) -> None:
    ...         super().__init__(fluid, back_end)
    ...
    ...         if self.fluid not in COEF:
    ...             msg = "Fluid not available in KKH database"
    ...             raise KeyError(msg)
    ...
    ...         self.coefficients = COEF[fluid]
    ...         self.h_ref = self._h_pT(None, reference_temperature)
    ...         self.s_ref = self._s_pT(None, reference_temperature)
    ...         self._molar_mass = self.coefficients[-1] * 1e-3
    ...         self._T_min = 100
    ...         self._T_max = 2000
    ...         self._p_min = 1000
    ...         self._p_max = 10000000
    ...         self._T_crit = 647.096
    ...         self._p_crit = 2206400
    ...
    ...     def cp_pT(self, p, T):
    ...         y = T * 1e-3
    ...         return 1e3 * (
    ...             self.coefficients[2]
    ...             + self.coefficients[3] * y
    ...             + self.coefficients[4] / (y ** 2)
    ...             + self.coefficients[5] * y ** 2
    ...         ) / self.coefficients[6]
    ...
    ...     def h_pT(self, p, T):
    ...         return self._h_pT(p, T) - self.h_ref
    ...
    ...     def _h_pT(self, p, T):
    ...         y = T * 1e-3
    ...         return 1e6 * (
    ...             self.coefficients[0]
    ...             + self.coefficients[2] * y
    ...             + self.coefficients[3] / 2 * y ** 2
    ...             - self.coefficients[4] / y
    ...             + self.coefficients[5] / 3 * y ** 3
    ...         ) / self.coefficients[6]
    ...
    ...     def _s_pT(self, p, T):
    ...         y = T * 1e-3
    ...         return 1e3 * (
    ...             self.coefficients[1]
    ...             + self.coefficients[2] * np.log(y)
    ...             + self.coefficients[3] * y
    ...             - self.coefficients[4] / (2 * y ** 2)
    ...             + self.coefficients[5] / 2 * y ** 2
    ...         ) / self.coefficients[6]
    ...
    ...     def s_pT(self, p, T):
    ...         return self._s_pT(p, T) - self.s_ref
    ...
    ...     def T_ph(self, p, h):
    ...         return newton(self.h_pT, self.cp_pT, h, p)
    ...
    ...     def T_ps(self, p, s):
    ...         return newton(self.s_pT, lambda p, T: self.cp_pT(p, T) / T, s, p)
    ...
    ...     def s_ph(self, p, h):
    ...         return self.s_pT(p, self.T_ph(p, h))
    ...
    ...     def h_ps(self, p, s):
    ...         return self.h_pT(p, self.T_ps(p, s))
    ...
    ...     def isentropic(self, p_1, h_1, p_2):
    ...         T_1 = self.T_ph(p_1, h_1)
    ...         cp = self.cp_pT(p_1, T_1)
    ...         kappa = cp / (cp - GAS_CONSTANT_UNI / self._molar_mass)
    ...         T_2 = T_1 * (p_2 / p_1) ** ((kappa - 1) / kappa)
    ...         return self.h_pT(p_2, T_2)

We can add a newton for the backwards function:

.. code-block:: python

    >>> def newton(func, deriv, h, p):
    ...     # default valaues
    ...     T = 300
    ...     valmin = 70
    ...     valmax = 3000
    ...     max_iter = 10
    ...     tol_rel = 1e-6
    ...
    ...     # start newton loop
    ...     expr = True
    ...     i = 0
    ...     while expr:
    ...         # calculate function residual and new value
    ...         res = h - func(p, T)
    ...         T += res / deriv(p, T)
    ...
    ...         # check for value ranges
    ...         if T < valmin:
    ...             T = valmin
    ...         if T > valmax:
    ...             T = valmax
    ...         i += 1
    ...
    ...         if i > max_iter:
    ...             break
    ...
    ...         expr = abs(res / h) >= tol_rel
    ...
    ...     return T

And then we can test a call to the interface and check our results, also compare
them to CoolProp.

.. code-block:: python

    >>> kkh_water = KKHWrapper("H2O", reference_temperature=298.15)  # same as in CoolProp
    >>> h = kkh_water.h_pT(1e5, 400)
    >>> T = kkh_water.T_ph(1e5, h)
    >>> round(T, 1)
    400.0
    >>> round(h)
    189769
    >>> s = kkh_water.s_pT(1e5, 400)
    >>> T = kkh_water.T_ps(1e5, s)
    >>> float(round(T, 1))
    400.0
    >>> round(float(s))
    546

    >>> from tespy.tools.fluid_properties import CoolPropWrapper

    >>> coolprop_water = CoolPropWrapper("H2O")
    >>> h_cp = coolprop_water.h_pT(1e5, 400)
    >>> T_cp = coolprop_water.T_ph(1e5, h_cp)
    >>> round(T_cp, 1)
    400.0
    >>> round(h)
    189769

To use this wrapper in a simple TESPy model, we can then proceed as we have in
the previous section:

.. code-block:: python

    >>> from tespy.components import Sink
    >>> from tespy.components import Source
    >>> from tespy.components import Turbine
    >>> from tespy.connections import Connection
    >>> from tespy.networks import Network

    >>> nwk = Network(iterinfo=False)
    >>> nwk.units.set_defaults(
    ...     temperature="degC", pressure="MPa", pressure_difference="MPa"
    ... )

    >>> so = Source("Source")
    >>> tu = Turbine("Turbine")
    >>> si = Sink("Sink")

    >>> c1 = Connection(so, "out1", tu, "in1", label="1")
    >>> c2 = Connection(tu, "out1", si, "in1", label="2")

    >>> nwk.add_conns(c1, c2)

    >>> c1.set_attr(
    ...     m=1, p=10, T=600,
    ...     fluid={"H2O": 1}, fluid_engines={"H2O": KKHWrapper}
    ... )
    >>> c2.set_attr(p=1, T=400)

    >>> nwk.solve("design")

    >>> tu.set_attr(eta_s=0.9)
    >>> c2.set_attr(T=None)
    >>> nwk.solve("design")
    >>> round(c2.T.val, 1)
    306.3

.. _mixture_routines_label:

Mixture routines in TESPy
-------------------------
Mixing rules define how pure-fluid properties are combined into mixture
properties. You select one per subnetwork via the :code:`mixing_rule` argument.
:code:`ideal-cond` is the default. The built-in rules are listed in the
:ref:`Fluid Mixtures <fluid_properties_label>` section above; the underlying
equations are documented in the
:py:mod:`fluid_properties.mixtures <tespy.tools.fluid_properties.mixtures>`
module.

Custom mixing rules
^^^^^^^^^^^^^^^^^^^
New mixing rules can be registered at runtime through the
:py:obj:`MIXING_RULES <tespy.tools.fluid_properties.MIXING_RULES>` registry.
Each property function must accept :code:`(p, T, fluid_data, **kwargs)` and
return a scalar value in SI units.

.. code-block:: python

    >>> from tespy.tools.fluid_properties import MIXING_RULES

    >>> def my_h_pT(p, T, fluid_data, **kwargs):
    ...     h = 0
    ...     for data in fluid_data.values():
    ...         h += data["wrapper"].h_pT(p, T) * data["mass_fraction"]
    ...     return h

    >>> def my_s_pT(p, T, fluid_data, **kwargs):
    ...     s = 0
    ...     for data in fluid_data.values():
    ...         s += data["wrapper"].s_pT(p, T) * data["mass_fraction"]
    ...     return s

    >>> MIXING_RULES.register(
    ...     "my-rule",
    ...     h_pT=my_h_pT,
    ...     s_pT=my_s_pT,
    ... )

The :code:`T_ph_inversion` and :code:`T_ps_inversion` keyword arguments
(both default to :code:`True`) control whether the registered :code:`h_pT`
and :code:`s_pT` functions are also used as Newton residuals for the
:code:`T(p, h)` and :code:`T(p, s)` inversions.
