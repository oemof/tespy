# -*- coding: utf-8 -*-

import os
import tempfile

import pandas as pd
from sphinx.ext import apidoc
from tabulate import tabulate

import tespy
from tespy.components import Source, Sink, PowerSource, PowerSink
from tespy.components.component import component_registry
from tespy.connections.connection import connection_registry
from tespy.tools.data_containers import ArrayParameter
from tespy.tools.data_containers import CharacteristicData
from tespy.tools.data_containers import ComponentParameter
from tespy.tools.data_containers import ConfigParameter
from tespy.tools.data_containers import ConnectionParameter
from tespy.tools.data_containers import FluidComposition
from tespy.tools.data_containers import OptionalEquation
from tespy.tools.data_containers import OptionalResult
from tespy.tools.data_containers import ParameterGroup
from tespy.tools.data_containers import ReferenceEquation
from tespy.tools.schema import _instantiate_component

DOCS_ROOT_PATH = os.path.join(os.path.dirname(__file__))
API_PATH = os.path.join(DOCS_ROOT_PATH, "api")
TESPY_PATH = os.path.join(DOCS_ROOT_PATH, "..",  "src", "tespy")


def _create_connection_instances() -> dict:
    instances = {}
    for cls_name, cls_ref in connection_registry.items.items():
        if cls_name == "Connection":
            instance = cls_ref(Source("source"), "out1", Sink("sink"), "in1")
        elif cls_name == "PowerConnection":
            instance = cls_ref(PowerSource("source"), "power", PowerSink("sink"), "power")
        elif cls_name == "HAConnection":
            instance = cls_ref(Source("source"), "out1", Sink("sink"), "in1")
        elif cls_name == "SolutionConnection":
            instance = cls_ref(
                Source("source"), "out1", Sink("sink"), "in1",
                mixing_rule="libr-water"
            )
        else:
            # do not add to the dict of not any of both classes
            continue

        instances[cls_name] = instance

    return instances


def _get_eq_reference(datacontainer):
    if not hasattr(datacontainer, "func") or datacontainer.func is None and datacontainer.structure_matrix is None:
        return

    elif datacontainer.func is None:
        basename = datacontainer.structure_matrix.__qualname__
        eq_reference = f"{datacontainer.structure_matrix.__module__}.{basename}"

    else:
        basename = datacontainer.func.__qualname__
        eq_reference = f"{datacontainer.func.__module__}.{basename}"

    return ":py:meth:`" + basename.split(".")[-1] + " <" + eq_reference + ">`"


def _collect_constraints(instance):
    """Return (unconditional, conditional) constraint dicts.

    Conditional constraints are those that only appear when an energy connector
    (power or heat) is attached.
    """
    instance.power_outl = []
    instance.power_inl = []
    instance.heat_outl = []
    instance.heat_inl = []
    base = instance.get_mandatory_constraints()

    # A single sentinel object is enough — get_mandatory_constraints() only
    # checks len(self.power_outl/inl) > 0, it never accesses list elements.
    _sentinel = [object()]
    instance.power_outl = _sentinel
    instance.power_inl = _sentinel
    instance.heat_outl = _sentinel
    instance.heat_inl = _sentinel
    with_power = instance.get_mandatory_constraints()

    # Restore to empty so the instance is left in a neutral state.
    instance.power_outl = []
    instance.power_inl = []
    instance.heat_outl = []
    instance.heat_inl = []

    unconditional = {}
    conditional = {}
    for key, value in with_power.items():
        eq_reference = _get_eq_reference(value)
        entry = {"eq_reference": eq_reference, "description": value.description}
        if key in base:
            unconditional[key] = entry
        else:
            conditional[key] = entry

    return unconditional, conditional


def collect_component_parameters(instance):
    grouped_parameters = {}
    parameters_with_equation = {}
    characteristic_lines_and_maps = {}
    array_properties = {}

    unconditional_constraints, conditional_constraints = _collect_constraints(instance)

    for key, value in instance.parameters.items():
        eq_reference = _get_eq_reference(value)

        if isinstance(value, ComponentParameter):
            if value._allows_var:
                key = key + " [1]_"
            parameters_with_equation[key] = {
                "eq_reference": eq_reference,
                "description": value.description,
                "quantity": value.quantity
            }
        elif isinstance(value, ConfigParameter):
            parameters_with_equation[key] = {
                "eq_reference": eq_reference,
                "description": value.description,
                "quantity":  None
            }
        elif isinstance(value, OptionalEquation) and not isinstance(value, ParameterGroup):
            parameters_with_equation[key] = {
                "eq_reference": eq_reference,
                "description": value.description,
                "quantity":  None
            }
        elif isinstance(value, CharacteristicData):
            characteristic_lines_and_maps[key] = {
                "eq_reference": eq_reference,
                "description": value.description
            }
        # gcp and gcc are equivalent
        elif isinstance(value, ParameterGroup):
            grouped_parameters[key] = {
                "eq_reference": eq_reference,
                "description": value.description,
                "elements": ", ".join([f":code:`{element}`" for element in value.elements])
            }
        elif isinstance(value, ArrayParameter):
            array_properties[key] = {
                "description": value.description,
                "quantity": value.quantity
            }

    return unconditional_constraints, conditional_constraints, parameters_with_equation, grouped_parameters, characteristic_lines_and_maps, array_properties


def _connection_parameter_role(instance, key, value):
    """Role of a connection parameter: solved for, set by the user, calculated
    after every solve or calculated on request only."""
    if isinstance(value, OptionalResult):
        return "optional result"
    if isinstance(value, FluidComposition) or key in instance.get_variables():
        return "variable"
    if isinstance(value, ConnectionParameter) and value.result_only:
        return "result"
    return "specification"


def collect_connection_parameters(instance):
    parameters = {}

    for key, value in instance.property_data.items():
        eq_reference = _get_eq_reference(value)
        role = _connection_parameter_role(instance, key, value)

        if isinstance(value, (ConnectionParameter, OptionalResult)):
            parameters[key] = {
                "eq_reference": eq_reference,
                "description": value.description,
                "quantity": value.quantity,
                "role": role
            }
        elif isinstance(value, FluidComposition):
            parameters[key] = {
                "eq_reference": eq_reference,
                "description": value.description,
                "quantity": value.quantity,
                "role": role
            }
        elif isinstance(value, ReferenceEquation):
            parameters[key] = {
                "eq_reference": eq_reference,
                "description": value.description,
                "quantity": value.quantity,
                "role": role
            }
        elif isinstance(value, (ConfigParameter, OptionalEquation)):
            parameters[key] = {
                "eq_reference": eq_reference,
                "description": value.description,
                "quantity":  None,
                "role": role
            }

    return parameters


def collect_component_constraints():
    return


def _indent_block(s: str, spaces: int) -> str:
    pad = " " * spaces
    return s.replace("\n", "\n" + pad)


def create_tabular_component_views():
    from tespy.components.component import Component

    path = os.path.join(DOCS_ROOT_PATH, "building_blocks", "_components_overview.rst")

    modules = {}

    for cls_name, cls_ref in component_registry.items.items():
        # _instantiate_component returns None for classes with a static
        # get_parameters(); in that case we still need a probe instance for
        # get_mandatory_constraints(), so we create one the same way.
        instance = _instantiate_component(cls_ref)
        if instance is None:
            instance = cls_ref.__new__(cls_ref)
            Component.__init__(instance, "_docs_probe_")

        cls_module = cls_ref.__module__
        parent_module = ".".join(cls_ref.__module__.split(".")[:-1])
        if parent_module not in modules:
            modules[parent_module] = {}

        constraints, conditional_constraints, parameters, parameter_groups, characteristic_lines, array_properties = collect_component_parameters(instance)

        modules[parent_module][cls_name] = _indent_block("\n", 4)
        modules[parent_module][cls_name] += _indent_block(f".. dropdown:: {cls_name}" + "\n" * 2, 8)
        modules[parent_module][cls_name] += _indent_block(
            f"**Class documentation and example:** :py:class:`{cls_name} <{cls_module}.{cls_name}>`", 8
        )

        outputs = {
            "Table of constraints": constraints,
            "Table of constraints (active when energy connector is attached)": conditional_constraints,
            "Table of parameters": parameters,
            "Table of parameter groups": parameter_groups,
            "Table of characteristic lines and maps": characteristic_lines,
            "Table of result array properties": array_properties,
        }
        headers = {
            "description": "Description",
            "quantity": "Quantity",
            "elements": "Required parameters",
            "eq_reference": "Method"
        }

        for key, value in outputs.items():
            df = pd.DataFrame.from_dict(value).T
            if not df.empty:
                df = df.fillna(":code:`None`")

                modules[parent_module][cls_name] += _indent_block("\n" * 2, 8)
                modules[parent_module][cls_name] += _indent_block(
                    key + "\n" * 2, 8
                )

                modules[parent_module][cls_name] += _indent_block(
                    tabulate(
                        df[[c for c in headers if c in df.columns]],
                        headers=["Parameter"] + [v for c, v in headers.items() if c in df.columns],
                        tablefmt="rst"
                    ), 8
                )

        modules[parent_module][cls_name] += ("\n" * 2)

    with open(path, "w", encoding="utf-8") as f:
        f.write(".. tab-set::\n\n")
        for module, data in modules.items():
            f.write(f"    .. tab-item:: {module.split('.')[-1]}" + "\n" * 2)
            f.write(f"        .. container:: accordion-group" + "\n")

            for cls_info in data.values():
                f.write(_indent_block(cls_info, 8))
                f.write("\n" * 2)

        f.write(
            ".. [1] This parameter can be made a variable, "
            ":ref:`get more info here <component_variables_label>`."
        )


def create_tabular_connection_views():
    instances = _create_connection_instances()
    path = os.path.join(DOCS_ROOT_PATH, "building_blocks", "_connections_overview.rst")

    classes = {}

    for cls_name, instance in instances.items():

        cls_ref = instance.__class__
        cls_module = cls_ref.__module__

        parameters = collect_connection_parameters(instance)

        classes[cls_name] = "\n"
        classes[cls_name] += (f"**Class documentation and example:** :py:class:`{cls_name} <{cls_module}.{cls_name}>`")

        outputs = {
            "Table of parameters": parameters
        }
        headers = {
            "description": "Description",
            "quantity": "Quantity",
            "role": "Role",
            "eq_reference": "Method"
        }

        for key, value in outputs.items():
            df = pd.DataFrame.from_dict(value).T
            if not df.empty:
                df = df.fillna(":code:`None`")

                classes[cls_name] += ("\n" * 2)
                classes[cls_name] += (key + "\n" * 2)
                classes[cls_name] += (
                    tabulate(
                        df[[c for c in headers if c in df.columns]],
                        headers=["Parameter"] + [v for c, v in headers.items() if c in df.columns],
                        tablefmt="rst"
                    )
                )

        classes[cls_name] += ("\n" * 2)

    with open(path, "w", encoding="utf-8") as f:
        f.write(".. tab-set::\n\n")
        for cls_name, cls_info in classes.items():
            f.write(f"    .. tab-item:: {cls_name.split('.')[-1]}\n")
            f.write(_indent_block(cls_info, 8))
            f.write("\n" * 2)


def _remove_subpackages_list_and_submodules_header(file):

    with open(file, "r") as f:
        lines = f.readlines()

    new_lines = []
    in_subpackages_section = False
    submodules_line = -2  # start somewhere guaranteed outside of range
    has_submodules = False
    for i, line in enumerate(lines):

        if line.strip() == "Subpackages":
            in_subpackages_section = True
            continue

        elif line.strip() == "Submodules":
            in_subpackages_section = False
            submodules_line = i
            has_submodules = True
            continue

        if not in_subpackages_section and i != submodules_line + 1:
            new_lines.append(line)

    if not has_submodules and "data.rst" not in file:
        os.remove(file)
    else:
        with open(file, "w") as f:
            f.write("".join(new_lines))


def update_api_docs():
    apidoc.main(["-f", "-M", "-d", "1", "-o", API_PATH, TESPY_PATH])

    source_files = [file for file in os.listdir(API_PATH) if file.endswith(".rst")]
    for file in source_files:
        _remove_subpackages_list_and_submodules_header(os.path.join(API_PATH, file))


# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
# -- General configuration ------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    'myst_nb',
    'notfound.extension',
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    'sphinx.ext.coverage',
    'sphinx.ext.doctest',
    'sphinx.ext.extlinks',
    'sphinx.ext.ifconfig',
    'sphinx.ext.napoleon',
    'sphinx.ext.todo',
    'sphinx.ext.viewcode',
    'sphinx_copybutton',
    'sphinx_design',
    'sphinx_reredirects',
    'sphinxcontrib.bibtex',
]


def generate_all_sources(app):
    update_api_docs()
    create_tabular_component_views()
    create_tabular_connection_views()

def setup(app):
    app.connect("builder-inited", generate_all_sources)



# Redirects for the pages moved in the documentation restructure. Rendered as
# meta-refresh stubs at the old paths, so external deep links keep working.
# ReadTheDocs redirects should mirror these to serve real 301s for search
# engines; see docs/scripts/redirects.md
redirects = {
    "advanced_tutorials": "how_to_guides.html",
    "advanced_tutorials/co2_cycle": "../model_library/co2_cycle.html",
    "advanced_tutorials/heat_pump_exergy": "../model_library/heat_pump_exergy.html",
    "advanced_tutorials/heat_pump_steps": "../how_to_guides/heat_pump_steps.html",
    "advanced_tutorials/starting_values": "../how_to_guides/starting_values.html",
    "advanced_tutorials/debugging": "../how_to_guides/debugging.html",
    "advanced_tutorials/advanced_debugging": "../how_to_guides/advanced_debugging.html",
    "advanced_tutorials/heat_exchangers": "../how_to_guides/heat_exchangers.html",
    "advanced_tutorials/humid_air": "../how_to_guides/humid_air.html",
    "advanced_tutorials/powerconnections": "../how_to_guides/powerconnections.html",
    "advanced_tutorials/develop_components": "../extend/develop_components.html",
    "advanced_features": "extend.html",
    "advanced_features/ude": "../extend/ude.html",
    "advanced_features/custom_components": "../extend/custom_components.html",
    "advanced_features/fluid_properties": "../extend/fluid_properties.html",
    "advanced_features/characteristics": "../extend/characteristics.html",
    "advanced_features/exergy": "../integrate/exergy.html",
    "advanced/optimization": "../integrate/optimization.html",
    "integration": "integrate.html",
    "integration/workflows": "../integrate/workflows.html",
    "integration/optimization": "../integrate/optimization.html",
    "examples_benchmarks": "in_use.html",
    "examples/applications": "../in_use/example_publications.html",
    "examples/benchmarks": "../validation.html",
    "in_use/validation": "../validation.html",
    "knowledge_center": "community.html",
    "knowledge_center/faq": "../how_to_guides/faq.html",
    "knowledge_center/educational_resources": "../community/educational_resources.html",
    "zliterature": "in_use/literature.html",
    "documentation": "api.html",
}

# a redirect whose target resolves back to its own path overwrites the real page
# with a self-referencing stub; fail the build instead
def _check_redirects():
    import posixpath
    for _old, _tgt in redirects.items():
        if posixpath.normpath(posixpath.join(posixpath.dirname(_old), _tgt)) == _old + ".html":
            raise ValueError(f"self-referencing redirect: {_old} -> {_tgt}")


_check_redirects()


# landing page
# master_doc = 'contents'
# names, years, etc
project = 'TESPy'
year = '2026'
author = 'Francesco Witte'
copyright = '{0}, {1}'.format(year, author)

# The short X.Y version.
version = tespy.__version__.split(' - ')[0]
# The full version, including alpha/beta/rc tags.
release = tespy.__version__

# The suffix of source filenames.
source_suffix = '.rst'
# folder for templates
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
exclude_patterns = ['_build', 'jupyter_execute', 'scripts', '.jupyter_cache']

# The name of the Pygments (syntax highlighting) style to use.
# pygments_style = "some"
# pygments_dark_style = "someother"

# show all class members
# numpydoc_show_class_members = False

# place for bibtex references
bibtex_bibfiles = ['references.bib']


# the list of publications using tespy reads newest first, which needs a
# sorting style: sphinxcontrib-bibtex orders entries through pybtex
from pybtex.plugin import register_plugin  # noqa: E402
from pybtex.style.formatting.unsrt import Style as UnsrtStyle  # noqa: E402
from pybtex.style.sorting import BaseSortingStyle  # noqa: E402


class YearDescSorting(BaseSortingStyle):

    def sorting_key(self, entry):
        year = entry.fields.get("year", "")
        digits = "".join(c for c in year if c.isdigit())
        return (-int(digits) if digits else 0,
                entry.fields.get("title", "").lower())


class YearDescStyle(UnsrtStyle):
    default_sorting_style = "year_desc"


register_plugin("pybtex.style.sorting", "year_desc", YearDescSorting)
register_plugin("pybtex.style.formatting", "year_desc", YearDescStyle)

# links to github
github_repo_url = "https://github.com/oemof/tespy/"
extlinks = {
    "issue": (f"{github_repo_url}/issues/%s", "#%s"),  # noqa: WPS323
    "pr": (f"{github_repo_url}/pull/%s", "PR #%s"),  # noqa: WPS323
    "commit": (f"{github_repo_url}/commit/%s", "%s"),  # noqa: WPS323
}

# -- Options for HTML output ----------------------------------------------

# The theme to use for HTML and HTML Help pages.
html_theme = 'furo'

html_title = f"{project} v{version}"

# Some more stuff
html_use_smartypants = True
html_last_updated_fmt = '%b %d, %Y'
html_split_index = False

# The name of an image file (within the static path) to use as favicon of the
# docs.  This file should be a Windows icon file (.ico) being 16x16 or 32x32
# pixels large.
#html_favicon = None

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['_static']
html_css_files = [
    'css/custom.css',
]
# html_additional_pages = {
#     "index": "index.html"
# }

html_sidebars = {
    '**': [
        'sidebar/brand.html',
        'sidebar/search.html',
        'sidebar/scroll-start.html',
        'sidebar/navigation.html',
        'sidebar/ethical-ads.html',
        'sidebar/scroll-end.html',
        'sidebar/variant-selector.html',
    ],
}

html_theme_options = {
    "light_logo": "./images/logo_tespy_mid_dr_ing.svg",
    "dark_logo": "./images/logo_tespy_mid_darkmode_dr_ing.svg",
    "announcement": """
    <div oemof-announcement=\"https://raw.githubusercontent.com/oemof/tespy/announcements/announcement.html\"></div>
    """,
    "light_css_variables": {
        "color-link": "#1f567d",
        "color-sidebar-link-text--top-level": "#1f567d",
    },
    "dark_css_variables": {
        "color-link": "#4a7ca3",
        "color-sidebar-link-text--top-level": "#4a7ca3",
    }
}

html_js_files = [
    'js/custom.js',
]

notfound_context = {
    "title": "Page not found",
    "body": """
        <h1>This page does not exist under this address.</h1>
        <p>We have restructured the documentation, your page might still exist but in a different location.</p>
        <p><a href="/">Find what you are searching for here</a></p>
    """,
}

html_favicon = './_static/images/logo_tespy_small.svg'

napoleon_use_ivar = True
napoleon_use_rtype = False
napoleon_use_param = False

# copybutton configuration
copybutton_prompt_text = r'>>> |\.\.\. '
copybutton_prompt_is_regexp = True

# Output file base name for HTML help builder.
htmlhelp_basename = 'tespy_doc'

# -- Options for linkcheck ----------------------------------------------

linkcheck_ignore = [    # DOIs always redirect, we believe they will always work.
    r"https://doi.org/*",
    r"https://github\.com/oemof/tespy/.*",
    r"https://coolprop\.org/*",
    r"^https://.*\.svg$",
    "https://product-selection.grundfos.com/",
    "https://docutils.sourceforge.io/rst.html",
    r"https://github\.com/tub-hofmann",
    "https://github.com/fwitte/KCORC_summer_school/tree/main/tespy#tespy-workshop-at-the-kcorc-summer-school-2026",
]

# the publication list is curated by hand and the repository hosts it links to
# routinely block crawlers
linkcheck_exclude_documents = [r"^in_use/literature$"]

# dollarmath in notebooks
myst_enable_extensions = ["dollarmath"]

# Notebook execution
# "cache" re-uses stored outputs while a notebook's content hash is unchanged,
# so an unmodified notebook is not re-executed on the next build. NOTE: the
# hash covers the notebook only - changes to the tespy source do NOT invalidate
# it. Use `-D nb_execution_mode=force` (or delete docs/.jupyter_cache) after
# changing library code that the notebooks exercise.
nb_execution_mode = "cache"
nb_execution_cache_path = os.path.join(DOCS_ROOT_PATH, ".jupyter_cache")
nb_execution_allow_errors = True
nb_execution_in_temp = True
nb_execution_timeout = 300
# notebooks check this to shorten expensive cells; the kernel spawned by
# myst-nb inherits the environment of the sphinx process
os.environ["TESPY_DOCS_BUILD"] = "true"
# matplotlib figures of the notebooks as SVG, custom.css scales them to the
# text column. The kernel reads its settings from the profile in IPYTHONDIR,
# a directory that is removed when the build ends
_ipython = tempfile.TemporaryDirectory(prefix="tespy-docs-ipython-")
os.makedirs(os.path.join(_ipython.name, "profile_default"))
with open(os.path.join(_ipython.name, "profile_default", "ipython_kernel_config.py"), "w") as f:
    f.write('c.InlineBackend.figure_formats = {"svg"}\n')
os.environ["IPYTHONDIR"] = _ipython.name
