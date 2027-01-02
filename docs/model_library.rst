.. _model_library_label:

#############
Model Library
#############

On this page complete simulation models are available.

If you are looking for how to do something specific see the
:ref:`how-to guides <how_to_guides_label>` instead.

.. grid:: 1 2 3 3
    :gutter: 1

    .. grid-item-card::  Heat pump design and part load
        :link: model_heat_pump_partload_label
        :link-type: ref

        .. image:: /_static/images/thumbnails/model_library/heat_pump_partload.svg
            :class: only-light

        .. image:: /_static/images/thumbnails/model_library/heat_pump_partload_darkmode.svg
            :class: only-dark

        Water-to-water heat pump with internal heat exchanger, EN 12900
        compressor maps and offdesign evaluation

    .. grid-item-card::  CO2 booster refrigeration machine
        :link: tutorial_co2_refrigeration_label
        :link-type: ref

        .. image:: /_static/images/thumbnails/model_library/co2_cycle.svg
            :class: only-light

        .. image:: /_static/images/thumbnails/model_library/co2_cycle_darkmode.svg
            :class: only-dark

        Transcritical supermarket refrigeration system including heat recovery,
        sensitivity analysis and optimization

    .. grid-item-card::  Ground-coupled heat pump exergy analysis
        :link: tutorial_heat_pump_exergy_label
        :link-type: ref

        .. image:: /_static/images/thumbnails/model_library/heat_pump_exergy.svg
            :class: only-light

        .. image:: /_static/images/thumbnails/model_library/heat_pump_exergy_darkmode.svg
            :class: only-dark

        Exergy analysis of a geothermal heat pump with parameter variations of
        the ambient and heat source conditions


    .. grid-item-card::  Supercritical CO2 recompression cycle
        :link: model_sco2_label
        :link-type: ref

        .. image:: /_static/images/tutorials/sco2/flowsheet.svg
            :class: only-light

        .. image:: /_static/images/tutorials/sco2/flowsheet_darkmode.svg
            :class: only-dark

        100 MW Brayton cycle with recompression validated against published
        data

    .. grid-item-card::  Combined cycle power plant
        :link: model_ccpp_label
        :link-type: ref

        .. image:: /_static/images/tutorials/ccpp/flowsheet.svg
            :class: only-light

        .. image:: /_static/images/tutorials/ccpp/flowsheet_darkmode.svg
            :class: only-dark

        300 MW combined cycle with district heating

More models
===========

Apart from the above models which document code and explain it, many more
complete models have been built based on publications by other authors. These
show the large variety of applications that can be implemented with the help of
TESPy and a are available in a separate repository.

.. card:: TESPy literature benchmark
    :link: https://fwitte.github.io/tespy-literature-benchmark/

    .. image:: /_static/images/thumbnails/validation/literature_benchmark.svg
        :class: only-light
        :alt: Flowsheets of models of the literature benchmark

    .. image:: /_static/images/thumbnails/validation/literature_benchmark_darkmode.svg
        :class: only-dark
        :alt: Flowsheets of models of the literature benchmark

    Heat pumps, ORC and Kalina cycles, gas turbines, steam power plants, sCO2
    and oxy-fuel cycles and energy storage

..  toctree::
    :maxdepth: 1
    :hidden:

    model_library/heat_pump_partload
    model_library/co2_cycle
    model_library/heat_pump_exergy
    model_library/sco2
    model_library/ccpp
