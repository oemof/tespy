# -*- coding: utf-8 -*-
"""Write docs/api/data.rst with the default characteristics of tespy.data.

The figures it references are drawn in the TESPy styles by the figure job
:code:`data_characteristics`:

.. code-block:: bash

    PYTHONPATH=src python docs/scripts/generate_tespy_data_module.py
    PYTHONPATH=src python docs/scripts/update_figures.py data_characteristics
"""
import json
import os

import tespy

DOCS_DIR = os.path.join(os.path.dirname(__file__), "..")
API_DIR = os.path.join(DOCS_DIR, "api")


def get_char_data(filename):
    path = os.path.join(tespy.__datapath__, f'{filename}.json')

    with open(path) as f:
        data = json.load(f)

    return data


def generate_api_doc(component, parameter, name, char_type, ref):
    base = f'{component}_{parameter}_{name}'.replace(' ', '_')
    alt = f'Characteristic {char_type} "{name}" for parameter "{parameter}".'
    caption = f'    Reference: :cite:`{ref}`.\n\n' if ref else '    Reference: Generic data.\n\n'

    def figure(filename, extra_class):
        return (
            f'.. figure:: /api/_images/characteristics/{filename}.svg\n'
            f'    :alt: {alt}\n'
            f'    :align: center\n'
            f'    :figclass: {extra_class}\n\n'
            + caption
        )

    return figure(base, 'only-light') + figure(f'{base}_darkmode', 'only-dark')


rst = (
    '.. _data_label:\n\n'
    'tespy.data module\n'
    '=================\n\n'
)

rst += (
    'Module contents\n'
    '---------------\n\n'
    '.. automodule:: tespy.data\n'
    '    :members:\n'
    '    :undoc-members:\n'
    '    :show-inheritance:\n\n'
    'Default characteristics\n'
    '-----------------------\n\n'
)

rst += (
    'Characteristic lines\n'
    '^^^^^^^^^^^^^^^^^^^^\n'
)

for component, params in get_char_data('char_lines').items():
    rst += f'**{component}**\n\n'
    for param, lines in params.items():
        for line, data in lines.items():
            rst += generate_api_doc(component, param, line, 'line', data['ref'])

rst += (
    'Characteristic maps\n'
    '^^^^^^^^^^^^^^^^^^^\n\n'
)

for component, params in get_char_data('char_maps').items():
    rst += f'**{component}**\n\n'
    for param, chars in params.items():
        for char, data in chars.items():
            rst += generate_api_doc(component, param, char, 'map', data['ref'])

with open(os.path.join(API_DIR, 'data.rst'), 'w') as f:
    f.write(rst)
