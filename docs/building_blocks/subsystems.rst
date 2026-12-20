.. _modules_subsystems_label:

Subsystems: Reusable Component Groups
=====================================

Subsystems are an easy way to add frequently used component groups such as a
drum with evaporator or a preheater with desuperheater to your system. In this
section you will learn how to create a subsystem and implement it in your work.
The subsystems are highly customizable and thus a very powerful tool, if you
require using specific component groups frequently. We provide an example, of
how to create a simple subsystem and use it in a simulation.

Custom subsystems
-----------------

Create a :code:`.py` file in your working-directory. This file contains the
class definition of your subsystem and at minimum one method:

- :code:`create_network`: Method to create the network of your subsystem.

On top of that you need to add attributes to define the available interfaces of
your subsystem to the remaining network. Set the following attributes before
calling :code:`super().__init__()` in your :code:`__init__` method:

- :code:`num_in` / :code:`num_out` - number of fluid inlet and outlet ports
- :code:`num_power_in` / :code:`num_power_out` - number of
  :py:class:`~tespy.connections.powerconnection.PowerConnection` inlet and
  outlet ports (default: 0)
- :code:`num_heat_in` / :code:`num_heat_out` - number of
  :py:class:`~tespy.connections.heatconnection.HeatConnection` inlet and
  outlet ports (default: 0)

Fluid ports follow the pattern :code:`in{n}`/:code:`out{n}`. Power ports use
:code:`power_in{n}`/:code:`power_out{n}` and heat ports use
:code:`heat_in{n}`/:code:`heat_out{n}`. All of these are accessible on
:code:`self.inlet` and :code:`self.outlet` respectively inside
:code:`create_network`, and on the subsystem instance when connecting to the
external network. For every power or heat port pair the
:py:class:`~tespy.components.basics.subsystem_interface.SubsystemInterface`
enforces :math:`\dot E_\text{in} = \dot E_\text{out}`, so energy passes
through unchanged - exactly as fluid properties do on the fluid ports.

All other functionalities are inherited by the parent class of the
:py:class:`subsystem <tespy.components.subsystem.Subsystem>` object.

Example
-------

Create the subsystem
^^^^^^^^^^^^^^^^^^^^

We create a subsystem for the usage of a waste heat steam generator. The
subsystem is built up of a superheater, an evaporator, a drum and an economizer
as seen in the figure below.

.. figure:: /_static/images/modules/subsystem_waste_heat_generator.svg
    :align: center
    :alt: Topology of the waste heat steam generator
    :figclass: only-light

    Figure: Topology of the waste heat steam generator

.. figure:: /_static/images/modules/subsystem_waste_heat_generator_darkmode.svg
    :align: center
    :alt: Topology of the waste heat steam generator
    :figclass: only-dark

    Figure: Topology of the waste heat steam generator

Create a file, e.g. :code:`mysubsystems.py` and add the following lines:

- Imports of the necessary classes from tespy.
- Class definition of the subsystem (inheriting from subsystem class).
- Methods for component and connection creation. Both, components and
  connections, are stored in a dictionary for easy access by their respective
  label.

.. code-block:: python

    >>> from tespy.components import Subsystem, HeatExchanger, Drum
    >>> from tespy.connections import Connection

    >>> class WasteHeatSteamGenerator(Subsystem):
    ...     """Class documentation"""
    ...     def __init__(self, label):
    ...         self.num_in = 2
    ...         self.num_out = 2
    ...         super().__init__(label)
    ...
    ...     def create_network(self):
    ...         """Define the subsystem's connections."""
    ...         eco = HeatExchanger('economizer')
    ...         eva = HeatExchanger('evaporator')
    ...         sup = HeatExchanger('superheater')
    ...         drum = Drum('drum')
    ...
    ...         inlet_eco = Connection(self.inlet, 'out2', eco, 'in2', label='1')
    ...         eco_dr = Connection(eco, 'out2', drum, 'in1', label='2')
    ...         dr_eva = Connection(drum, 'out1', eva, 'in2', label='3')
    ...         eva_dr = Connection(eva, 'out2', drum, 'in2', label='4')
    ...         dr_sup = Connection(drum, 'out2', sup, 'in2', label='5')
    ...         sup_outlet = Connection(sup, 'out2', self.outlet, 'in2', label='6')
    ...
    ...         self.add_conns(inlet_eco, eco_dr, dr_eva, eva_dr, dr_sup, sup_outlet)
    ...
    ...         inlet_sup = Connection(self.inlet, 'out1', sup, 'in1', label='11')
    ...         sup_eva = Connection(sup, 'out1', eva, 'in1', label='12')
    ...         eva_eco = Connection(eva, 'out1', eco, 'in1', label='13')
    ...         eco_outlet = Connection(eco, 'out1', self.outlet, 'in1', label='14')
    ...
    ...         self.add_conns(inlet_sup, sup_eva, eva_eco, eco_outlet)

Make use of your subsystem
^^^^^^^^^^^^^^^^^^^^^^^^^^

We create a network and use the subsystem we just created along with the
different tespy classes required.

.. code-block:: python

    >>> from tespy.networks import Network
    >>> from tespy.components import Source, Sink
    >>> from tespy.connections import Connection
    >>> import numpy as np

    >>> # %% network definition
    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(
    ...     temperature="degC", pressure="bar", pressure_difference="bar"
    ... )

    >>> # %% component definition
    >>> feed_water = Source('feed water inlet')
    >>> steam = Sink('live steam outlet')
    >>> waste_heat = Source('waste heat inlet')
    >>> chimney = Sink('waste heat chimney')

    >>> sg = WasteHeatSteamGenerator('waste heat steam generator')

    >>> # %% connection definition
    >>> fw_sg = Connection(feed_water, 'out1', sg, 'in2')
    >>> sg_ls = Connection(sg, 'out2', steam, 'in1')
    >>> fg_sg = Connection(waste_heat, 'out1', sg, 'in1')
    >>> sg_ch = Connection(sg, 'out1', chimney, 'in1')

    >>> nw.add_conns(fw_sg, sg_ls, fg_sg, sg_ch)
    >>> nw.add_subsystems(sg)

    >>> # %% connection parameters
    >>> fw_sg.set_attr(fluid={'water': 1}, T=25, m0=15)
    >>> fg_sg.set_attr(fluid={'air': 1}, T=650, m=100)
    >>> sg_ls.set_attr(p=130, T=600, design=['T'])
    >>> sg_ch.set_attr(p=1)

    >>> sg.get_conn('4').set_attr(x=0.6)

    >>> # %% component parameters
    >>> sg.get_comp('economizer').set_attr(
    ...     pr1=0.999,  pr2=0.97, design=['pr1', 'pr2'],
    ...     offdesign=['zeta1_d4', 'zeta2_d4', 'UA_char']
    ... )

    >>> sg.get_comp('evaporator').set_attr(
    ...     pr1=0.999, ttd_l=20, design=['pr1', 'ttd_l'],
    ...     offdesign=['zeta1_d4', 'UA_char']
    ... )

    >>> sg.get_comp('superheater').set_attr(
    ...     pr1=0.999,  pr2=0.99, design=['pr1', 'pr2'],
    ...     offdesign=['zeta1_d4', 'zeta2_d4', 'UA_char']
    ... )

    >>> sg.get_conn('2').set_attr(td_bubble=5, design=['td_bubble'])

    >>> # %% solve
    >>> # solve design case
    >>> nw.solve('design')
    >>> nw.assert_convergence()
    >>> nw.save('tmp.json')

    >>> # offdesign test
    >>> nw.solve('offdesign', design_path='tmp.json')
    >>> nw.assert_convergence()

Example: compressor subsystem with a power inlet
------------------------------------------------

This example shows how to expose a
:py:class:`~tespy.connections.powerconnection.PowerConnection` port on a
subsystem. The subsystem wraps a
:py:class:`~tespy.components.turbomachinery.compressor.Compressor`. Component
parameters that vary between use cases are left unset inside
:code:`create_network` and configured from the outside via
:py:meth:`~tespy.components.subsystem.Subsystem.get_comp`.

.. code-block:: python

    >>> from tespy.components import Compressor, PowerSource, Sink, Source, Subsystem
    >>> from tespy.connections import Connection, PowerConnection
    >>> from tespy.networks import Network

    >>> class CompressorSubsystem(Subsystem):
    ...     def __init__(self, label):
    ...         self.num_in = 1
    ...         self.num_out = 1
    ...         self.num_power_in = 1
    ...         super().__init__(label)
    ...
    ...     def create_network(self):
    ...         comp = Compressor("compressor")
    ...         c1 = Connection(self.inlet, "out1", comp, "in1", label="c1")
    ...         c2 = Connection(comp, "out1", self.outlet, "in1", label="c2")
    ...         p1 = PowerConnection(
    ...             self.inlet, "power_out1", comp, "power", label="p1"
    ...         )
    ...         self.add_conns(c1, c2, p1)

    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(temperature="degC", pressure="bar", power="kW")

    >>> source = Source("source")
    >>> sink = Sink("sink")
    >>> ps = PowerSource("grid")
    >>> sub = CompressorSubsystem("sub")

    >>> c_in = Connection(source, "out1", sub.inlet, "in1", label="c_in")
    >>> c_out = Connection(sub.outlet, "out1", sink, "in1", label="c_out")
    >>> p_in = PowerConnection(ps, "power", sub.inlet, "power_in1", label="p_in")

    >>> nw.add_conns(c_in, c_out, p_in)
    >>> nw.add_subsystems(sub)

    >>> c_in.set_attr(fluid={"air": 1}, T=20, p=1, m=1)
    >>> c_out.set_attr(p=5)
    >>> sub.get_comp("compressor").set_attr(eta_s=0.8)

    >>> nw.solve("design")
    >>> nw.assert_convergence()

    >>> # E is identical on both sides of the power interface
    >>> sub.inlet.power_inl[0].E.val_SI == sub.inlet.power_outl[0].E.val_SI
    True

The same pattern applies for heat ports: set :code:`num_heat_in` or
:code:`num_heat_out` and use a
:py:class:`~tespy.connections.heatconnection.HeatConnection` with port names
:code:`heat_in{n}` and :code:`heat_out{n}`.

.. _subsystems_from_network_label:

Create a subsystem from a network
---------------------------------

You can convert any existing network to subsystem as well using
:py:meth:`~tespy.components.subsystem.Subsystem.from_network`. See the
docstring for all specification options possible. Components bounding the
network (i.e. :code:`Source`, :code:`Sink`, :code:`PowerSource`, etc.) are
replaced by the subsystem inlets and outlets so you can integrate your
subsystem into a network. The :code:`interface_map` attribute indicates which
which port replaces which of those components.

The example shows a two-stage compressor with intermediate cooling injection:

.. code-block:: python

    >>> from tespy.components import Compressor, Merge, Sink, Source, Subsystem
    >>> from tespy.connections import Connection
    >>> from tespy.networks import Network

    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(
    ...     temperature="degC", pressure="bar", pressure_difference="bar"
    ... )
    >>> so = Source("air inlet")
    >>> inj = Source("injection")
    >>> cp1 = Compressor("compressor 1")
    >>> me = Merge("merge")
    >>> cp2 = Compressor("compressor 2")
    >>> si = Sink("air outlet")

    >>> c1 = Connection(so, "out1", cp1, "in1", label="1")
    >>> c2 = Connection(cp1, "out1", me, "in1", label="2")
    >>> c3 = Connection(inj, "out1", me, "in2", label="3")
    >>> c4 = Connection(me, "out1", cp2, "in1", label="4")
    >>> c5 = Connection(cp2, "out1", si, "in1", label="5")
    >>> nw.add_conns(c1, c2, c3, c4, c5)

    >>> sub = Subsystem.from_network("compression", nw)
    >>> sub.interface_map
    {'in1': 'air inlet', 'in2': 'injection', 'out1': 'air outlet'}

The subsystem can be integrated into another network now.

.. code-block:: python

    >>> nw2 = Network(iterinfo=False)
    >>> nw2.units.set_defaults(temperature="degC", pressure="bar")
    >>> so = Source("main air")
    >>> inj = Source("cold gas")
    >>> si = Sink("discharge")

    >>> c_in = Connection(so, "out1", sub.inlet, "in1", label="main")
    >>> c_inj = Connection(inj, "out1", sub.inlet, "in2", label="cold")
    >>> c_out = Connection(sub.outlet, "out1", si, "in1", label="discharge")
    >>> nw2.add_conns(c_in, c_inj, c_out)
    >>> nw2.add_subsystems(sub)

    >>> c_in.set_attr(fluid={"air": 1}, T=25, p=1, m=1)
    >>> c_inj.set_attr(fluid={"air": 1}, T=15, m=0.1)
    >>> sub.get_comp("compressor 1").set_attr(eta_s=0.8, pr=3)
    >>> sub.get_comp("compressor 2").set_attr(eta_s=0.8, pr=3)

    >>> nw2.solve("design")
    >>> nw2.assert_convergence()

    >>> sub.get_conn("4").T.val < sub.get_conn("2").T.val
    True

.. _subsystems_nesting_label:

Nested subsystems
-----------------

A subsystem can contain other subsystems. Connect to the interfaces of the
inner subsystem inside of :code:`create_network` and it is added as a child
automatically, or add it explicitly with
:py:meth:`~tespy.components.subsystem.Subsystem.add_subsystems`. The labels of
all members are prefixed with the labels of the subsystems on their path, and
nested subsystems are found by their path, with :code:`/` separating the
levels. For this reason the label of a subsystem must not contain :code:`/`.

.. code-block:: python

    >>> from tespy.components import Pipe, Pump, Sink, Source, Subsystem
    >>> from tespy.connections import Connection
    >>> from tespy.networks import Network

    >>> class PumpStage(Subsystem):
    ...     def __init__(self, label):
    ...         self.num_in = 1
    ...         self.num_out = 1
    ...         super().__init__(label)
    ...
    ...     def create_network(self):
    ...         pump = Pump("pump")
    ...         self.add_conns(
    ...             Connection(self.inlet, "out1", pump, "in1", label="suction"),
    ...             Connection(pump, "out1", self.outlet, "in1", label="discharge"),
    ...         )

    >>> class Station(Subsystem):
    ...     def __init__(self, label):
    ...         self.num_in = 1
    ...         self.num_out = 1
    ...         super().__init__(label)
    ...
    ...     def create_network(self):
    ...         stage = PumpStage("stage")
    ...         pipe = Pipe("pipe")
    ...         self.add_conns(
    ...             Connection(self.inlet, "out1", stage, "in1", label="feed"),
    ...             Connection(stage, "out1", pipe, "in1", label="pressurized"),
    ...             Connection(pipe, "out1", self.outlet, "in1", label="product"),
    ...         )

    >>> station = Station("station")
    >>> nw = Network(iterinfo=False)
    >>> nw.units.set_defaults(
    ...     temperature="degC", pressure="bar", pressure_difference="bar"
    ... )
    >>> c1 = Connection(Source("feed"), "out1", station, "in1", label="1")
    >>> c2 = Connection(station, "out1", Sink("product"), "in1", label="2")
    >>> nw.add_subsystems(station)
    >>> nw.add_conns(c1, c2)

    >>> stage = nw.get_subsystem("station/stage")
    >>> stage.get_comp("pump").label
    'station_stage_pump'

The network knows which subsystem every object belongs to. A connection
belongs to the deepest subsystem that contains the components at both of its
ends, and it is a boundary connection of every subsystem that contains only
one of them.

.. code-block:: python

    >>> nw.subsystem_of(nw.get_comp("station_stage_pump")).path
    'station/stage'
    >>> nw.subsystem_of(nw.get_conn("station_feed")).path
    'station'
    >>> sorted(c.label for c in stage.boundary_connections)
    ['station_feed', 'station_pressurized']
    >>> len(station.get_components(recursive=True))
    6

Groups
------

A group adds a level to the structure of a network without changing it. It is
made from components and subsystems that are in the network already, with
:py:meth:`~tespy.networks.network.Network.group`. The members keep their
labels and the group has no interface components, so a connection through its
border stays a single connection. Ports make a group connectable by name, see
:py:meth:`~tespy.components.subsystem.Subsystem.add_port`.

.. code-block:: python

    >>> supply = nw.group("supply", nw.get_comp("feed"), station)
    >>> nw.get_subsystem("supply/station/stage").path
    'supply/station/stage'
    >>> nw.subsystem_of(c1).path
    'supply'
    >>> nw.get_comp("station_stage_pump").label
    'station_stage_pump'
    >>> nw.ungroup(supply)

Results per subsystem
---------------------

The results tables have a column :code:`subsystem` with the path of the
innermost subsystem of every object. Use
:py:meth:`~tespy.networks.network.Network.get_results` to get the results of
the objects of a subsystem only, or pass the subsystem to
:py:meth:`~tespy.networks.network.Network.print_results`.

.. code-block:: python

    >>> c1.set_attr(fluid={"water": 1}, T=20, p=1, m=1)
    >>> c2.set_attr(p=4)
    >>> stage.get_comp("pump").set_attr(eta_s=0.8)
    >>> station.get_comp("pipe").set_attr(dp=0.5, Q=0)
    >>> nw.solve("design")
    >>> nw.assert_convergence()
    >>> nw.results["Connection"].loc["station_stage_suction", "subsystem"]
    'station/stage'
    >>> list(nw.get_results(stage)["Connection"].index)
    ['station_stage_discharge', 'station_stage_suction']

Saving and loading
------------------

:py:meth:`~tespy.networks.network.Network.export` writes the subsystem tree
into the section :code:`Subsystem`, and
:py:meth:`~tespy.networks.network.Network.from_json` rebuilds it as
:code:`Subsystem` objects. :code:`create_network` is not run again, the class
name is kept for information only. Every entry lists the components, the
ports and the nested subsystems, a group is marked with :code:`"group": true`.
The connections are not listed, they belong to the deepest subsystem that
contains the components at both of their ends.

.. code-block:: python

    >>> data = nw.export()
    >>> data["Subsystem"]["station"]["class"]
    'Station'
    >>> "station_stage_pump" in data["Subsystem"]["station"]["subsystems"]["stage"]["components"]
    True
    >>> loaded = Network.from_dict(data)
    >>> loaded.get_subsystem("station/stage").get_comp("pump").label
    'station_stage_pump'

:py:meth:`~tespy.components.subsystem.Subsystem.from_network` keeps the
subsystems of the network, so a network containing subsystems can be turned
into a subsystem and placed several times.
