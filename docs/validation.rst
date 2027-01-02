.. _benchmarks_label:

#########################
Validation and Benchmarks
#########################

To ensure credibility as well as reproducibility for the software, models built
with TESPy are compared with published results and with industry software.
Furthermore, the code is tested automatically on every change in a continuous
integration pipeline.

Literature benchmark
====================
The `TESPy literature benchmark <https://fwitte.github.io/tespy-literature-benchmark/>`__
rebuilds published models of thermal plants with TESPy. Each model gets the
inputs given in its publication and the results are compared with the published
ones. Every difference that is larger than the rounding of the publication is
listed together with its reason, as far as it is known.

.. card:: TESPy literature benchmark
    :link: https://fwitte.github.io/tespy-literature-benchmark/

    .. image:: /_static/images/thumbnails/validation/literature_benchmark.svg
        :class: only-light
        :alt: Flowsheets of models of the literature benchmark

    .. image:: /_static/images/thumbnails/validation/literature_benchmark_darkmode.svg
        :class: only-dark
        :alt: Flowsheets of models of the literature benchmark

    A large variety of models with their flowsheets, inputs, some of the
    figures and their outcomes

The benchmark covers different model classes:

- **Heat pumps**: ammonia heat pump networks, some with oil-cooled screw
  compressors, zeotropic mixtures, transcritical CO2 for process steam and
  reversed Brayton heat pumps
- **ORC and Kalina cycles**: a model based on an ORC test rig, the double-stage
  ORC Kirchstockach, the Kalina cycle Unterhaching, double pressure Kalina
  cycles and a geothermal trigeneration plant with absorption chiller
- **Gas turbines, combined cycles and steam power**: a combined cycle with
  triple-pressure reheat HRSG, a combined cycle with district heating, the gas
  turbine LM2500+, the CGAM cogeneration plant, the SEGS power block and a
  geothermal chp plant
- **sCO2 cycles**: simple, recompression and waste heat recovery configurations
- **Oxy-fuel cycles and energy storage**: the Graz Cycle and a Brayton pumped
  thermal energy storage

The code of the models is available in the
`GitHub repository <https://github.com/fwitte/tespy-literature-benchmark/>`__
and can be used as a starting point for your own work. If you are looking for
models that are explained step by step, see the
:ref:`model library <model_library_label>`.

Further model validation
========================
The following model validations were part of peer reviewed journal
publications.

TESPy has been used to model several research and engineering applications. In
the paper on integration of generic exergy analysis in TESPy
:cite:`Witte2022` three models have been built from literature sources: A
solar thermal power plant, a supercritical CO2 Brayton cycle as well as a
refrigeration machine using air as working fluid.

For the solar thermal power plant we have created a full model of the plant
using a standard industry software in parallel. **The comparison showed**
**identical results**. For the other two applications we have compared the
results of the TESPy model with the data published in the respective research
paper and found very well matching results. Differences can be explained by
different implementations of the fluid property back end.

Finally, in the extension of the exergy analysis to chemical exergy
:cite:`Hofmann2022` we have also compared results of the CGAM process
:cite:`Valero1994` modeled in TESPy with a full model using industry software
and with the data provided from literature as well :cite:`Bejan1996`.

The code for the full models is accessible open source on GitHub:

- `So called "Solar Energy Generating System" <https://github.com/fwitte/SEGS_exergy>`__
- `Supercritical CO2 power cycle <https://github.com/fwitte/sCO2_exergy>`__
- `Air refrigeration machine <https://github.com/fwitte/refrigeration_cycle_exergy>`__
- `CGAM process <https://github.com/KarimHShawky/Chemical-Exergy-in-TESPy>`__

More validations have been carried out in context of the implementation of
the `exerpy library <https://github.com/oemof/exerpy>`__. Here TESPy has been
benchmarked with EBSILON and ASPEN models. The results are available in the
`github repository <https://github.com/oemof/exerpy>`__.

Automated testing
=================
On top of the full model validation, single features of the software are
covered by unit tests: the result of a feature is compared with the result of
modeling it manually, for example the isentropic efficiency specification of a
turbine. These tests and full model tests run in a
`Continuous Integration <https://en.wikipedia.org/wiki/Continuous_integration>`__
pipeline whenever the source code changes, so that changes do not break
existing features or invalidate the results of existing models.

For more information on how to run the tests please see the
:ref:`how to develop <development_how_label>` section.
