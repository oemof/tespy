# -*- coding: utf-8

"""User configuration of units, plotting, logging and output.

A configuration is plain data. It is loaded from a TOML file or a dictionary
and has no effect until it is applied explicitly. Plotting, logging and
output apply to the session and change only what comes afterwards: the next
plots use the applied style, networks created later the applied iterinfo.
Units are set on each network explicitly. Nothing is read or applied
implicitly.

Example
-------
>>> from tespy import config
>>> from tespy.networks import Network
>>> project = config.from_dict({
...     "units": {"temperature": "degC", "pressure": "bar"},
...     "output": {"iterinfo": False},
... })
>>> config.apply_config(project)
>>> nw = Network()
>>> nw.iterinfo, nw.units.default["temperature"]
(False, 'kelvin')
>>> nw.units.set_defaults(**project.units)
>>> nw.units.default["temperature"]
'degC'
>>> config.reset()

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/config.py

SPDX-License-Identifier: MIT
"""
import json
import os
import tomllib
from copy import deepcopy
from pathlib import Path

#: Keys of the sections of a configuration, :code:`None` for any key.
SECTIONS = {
    "units": None,
    "plotting": ("default_style", "logo", "logo_location", "styles"),
    "logging": ("screen_level", "file_level", "file"),
    "output": ("iterinfo", "display_mode"),
}

# what an applied configuration added beyond the settings the plotting module
# and the display mode keep themselves
_state = {"styles": {}, "logging": {}, "iterinfo": True}
_handlers = []


class Configuration:
    """Settings of the sections units, plotting, logging and output.

    Create it with :py:func:`from_file` or :py:func:`from_dict`, apply it
    with :py:func:`apply_config` or the functions of the single sections.
    Relative paths (log file, logo files of own styles) refer to the folder
    of the file the configuration was read from.
    """

    def __init__(self, data, source=None, base=None):
        self.source = source
        for section, content in data.items():
            if section not in SECTIONS:
                msg = (
                    f"Unknown section {section} in {source or 'the configuration'}, "
                    f"use one of {', '.join(SECTIONS)}."
                )
                raise ValueError(msg)
            if not isinstance(content, dict):
                msg = (
                    f"Section {section} in {source or 'the configuration'} must "
                    f"be a table (dict), not {type(content).__name__}."
                )
                raise ValueError(msg)
            keys = SECTIONS[section]
            unknown = [key for key in content if keys is not None and key not in keys]
            if unknown:
                msg = (
                    f"Unknown key {', '.join(unknown)} of section {section} in "
                    f"{source or 'the configuration'}, use one of {', '.join(keys)}."
                )
                raise ValueError(msg)
        logging = data.get("logging", {})
        if "file_level" in logging and "file" not in logging:
            msg = (
                f"The logging section of {source or 'the configuration'} has a "
                "file_level but no file, add the file to log to."
            )
            raise ValueError(msg)
        self._data = _resolve_paths(deepcopy(data), base)

    def __getattr__(self, section):
        if section in SECTIONS:
            return self._data.get(section, {})
        raise AttributeError(section)

    def to_dict(self):
        """The configuration as dictionary of its sections."""
        return deepcopy(self._data)

    def export(self, path=None):
        """Write the configuration as TOML file.

        Parameters
        ----------
        path : str, pathlib.Path, optional
            File to write. Paths inside the configuration are written
            relative to its folder where possible. Without a path the TOML
            text is returned.
        """
        data = self.to_dict()
        if path is not None:
            data = _relative_paths(data, Path(path).resolve().parent)
        text = _toml(data)
        if path is None:
            return text
        Path(path).write_text(text, encoding="utf-8")


def from_dict(data):
    """Create a configuration from a dictionary of sections."""
    return Configuration(data)


def from_file(path):
    """Create a configuration from a TOML file."""
    path = Path(path).resolve()
    with open(path, "rb") as f:
        data = tomllib.load(f)
    return Configuration(data, source=str(path), base=path.parent)


def _configuration(configuration):
    if isinstance(configuration, Configuration):
        return configuration
    if isinstance(configuration, dict):
        return from_dict(configuration)
    return from_file(configuration)


def apply_style(configuration):
    """Register the own styles and apply the plotting defaults."""
    from tespy.plotting import Style
    from tespy.plotting import get_defaults
    from tespy.plotting import register_style
    from tespy.plotting import set_defaults
    from tespy.plotting import style

    plotting = _configuration(configuration).plotting
    if not plotting:
        return
    styles = plotting.get("styles", {})
    shipped = [name for name in styles if name in style.SHIPPED_STYLES]
    if shipped:
        msg = (
            f"The style {', '.join(shipped)} ships with TESPy and cannot be "
            "replaced, give your style another name."
        )
        raise ValueError(msg)
    registered = dict(style._REGISTRY)
    defaults = get_defaults()
    try:
        # in order, a style may be based on one defined before it
        for name, data in styles.items():
            register_style(Style.from_dict({**data, "name": name}), overwrite=True)
        set_defaults(
            style=plotting.get("default_style"), logo=plotting.get("logo"),
            logo_location=plotting.get("logo_location")
        )
    except Exception:
        style._REGISTRY.clear()
        style._REGISTRY.update(registered)
        set_defaults(**defaults)
        raise
    _state["styles"].update(deepcopy(styles))


def apply_logging(configuration):
    """Set up the TESPy console and file logging.

    The handlers of a configuration applied before are replaced.
    """
    from tespy.tools import logger

    settings = _configuration(configuration).logging
    if not settings:
        return
    tespy_logger = logger.get_logger()
    before = list(tespy_logger.handlers)
    try:
        if "screen_level" in settings:
            logger.add_console_logging(
                loglevel=settings["screen_level"], log_the_version=False
            )
        if "file" in settings:
            path = Path(settings["file"])
            logger.add_file_logging(
                logpath=str(path.parent), logfile=path.name,
                loglevel=settings.get("file_level", "DEBUG"),
                log_the_version=False, log_the_path=False
            )
    except Exception:
        _remove_handlers([h for h in tespy_logger.handlers if h not in before])
        raise
    new = [h for h in tespy_logger.handlers if h not in before]
    _remove_handlers(_handlers)
    _handlers.extend(new)
    _state["logging"] = dict(settings)


def apply_output(configuration):
    """Apply the iterinfo of networks created from now on and the display
    mode of objects."""
    from tespy.tools.global_vars import set_display_mode

    output = _configuration(configuration).output
    if "display_mode" in output:
        set_display_mode(output["display_mode"])
    if "iterinfo" in output:
        _state["iterinfo"] = output["iterinfo"]


def apply_config(configuration):
    """Apply plotting, logging and output of a configuration, a path or a
    dictionary.

    Sections missing in the configuration leave the current settings
    untouched. Units are set per network, e.g.
    :code:`nw.units.set_defaults(**configuration.units)`.
    """
    configuration = _configuration(configuration)
    apply_style(configuration)
    apply_logging(configuration)
    apply_output(configuration)


def current():
    """The session settings in effect, built-in defaults included, as
    configuration.

    Export it to share the settings of a session or to keep them with the
    results. Units belong to the networks and are not part of it.
    """
    from tespy.plotting import get_defaults
    from tespy.tools.global_vars import get_display_mode

    plotting = get_defaults()
    plotting["default_style"] = plotting.pop("style")
    if _state["styles"]:
        plotting["styles"] = deepcopy(_state["styles"])
    output = {"iterinfo": _state["iterinfo"], "display_mode": get_display_mode()}
    data = {"plotting": plotting, "output": output}
    if _state["logging"]:
        data["logging"] = dict(_state["logging"])
    return Configuration(data)


def reset():
    """Return to the built-in defaults and remove the logging handlers of
    applied configurations."""
    from tespy.plotting import reset_defaults
    from tespy.tools.global_vars import set_display_mode

    _state["styles"].clear()
    _state["logging"].clear()
    _state["iterinfo"] = True
    _remove_handlers(_handlers)
    reset_defaults()
    set_display_mode("compact")


def _iterinfo(value):
    """An explicit value, else the applied one."""
    return _state["iterinfo"] if value is None else value


def _remove_handlers(handlers):
    from tespy.tools.logger import get_logger

    tespy_logger = get_logger()
    for handler in handlers:
        tespy_logger.removeHandler(handler)
        handler.close()
    handlers.clear()


def _paths(data):
    """Places of paths in the configuration as (section dict, key)."""
    if "file" in data.get("logging", {}):
        yield data["logging"], "file"
    for style in data.get("plotting", {}).get("styles", {}).values():
        if style.get("logo") not in (None, "light", "dark"):
            yield style, "logo"


def _resolve_paths(data, base):
    if base is not None:
        for container, key in _paths(data):
            container[key] = str(Path(base) / container[key])
    return data


def _relative_paths(data, folder):
    for container, key in _paths(data):
        try:
            container[key] = Path(os.path.relpath(container[key], folder)).as_posix()
        except ValueError:
            # another drive on Windows, kept absolute
            pass
    return data


def _toml_key(key):
    bare = key.isascii() and key.replace("-", "").replace("_", "").isalnum()
    return key if bare else json.dumps(key)


def _toml_value(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return repr(value)
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(_toml_value(v) for v in value) + "]"
    return json.dumps(str(value), ensure_ascii=False)


def _toml(data, prefix=()):
    """TOML text of nested dictionaries, tables after the plain values.

    TOML has no null, keys with the value :code:`None` are left out.
    """
    data = {k: v for k, v in data.items() if v is not None}
    lines = []
    values = {k: v for k, v in data.items() if not isinstance(v, dict)}
    tables = {k: v for k, v in data.items() if isinstance(v, dict)}
    if prefix and (values or not tables):
        lines.append(f"[{'.'.join(_toml_key(k) for k in prefix)}]")
    lines += [f"{_toml_key(k)} = {_toml_value(v)}" for k, v in values.items()]
    for key, table in tables.items():
        if lines:
            lines.append("")
        lines += _toml(table, prefix + (key,)).rstrip("\n").split("\n")
    return "\n".join(lines) + "\n"
