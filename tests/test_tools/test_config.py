import logging
import tomllib

import pytest

from tespy import config
from tespy.components import Sink
from tespy.components import Source
from tespy.connections import Connection
from tespy.networks import Network
from tespy.plotting import available_styles
from tespy.plotting import get_defaults
from tespy.plotting import get_style
from tespy.plotting import style
from tespy.tools.global_vars import get_display_mode
from tespy.tools.logger import get_logger

DATA = {
    "units": {"temperature": "degC", "pressure": "bar"},
    "plotting": {
        "default_style": "company",
        "logo": False,
        "logo_location": "upper left",
        "styles": {"company": {"based_on": "tespy", "categorical": ["#00395b", "#ec6707"]}},
    },
    "logging": {"screen_level": "WARNING"},
    "output": {"iterinfo": False, "display_mode": "extensive"},
}


@pytest.fixture(autouse=True)
def _reset():
    registered = dict(style._REGISTRY)
    config.reset()
    yield
    config.reset()
    style._REGISTRY.clear()
    style._REGISTRY.update(registered)


def _solved_network():
    nw = Network()
    a = Connection(Source("in"), "out1", Sink("out"), "in1", label="a")
    nw.add_conns(a)
    a.set_attr(fluid={"water": 1}, m=1, p=1e5, T=300)
    return nw


def test_dict_round_trip():
    assert config.from_dict(DATA).to_dict() == DATA


def test_file_round_trip(tmp_path):
    path = tmp_path / "project.toml"
    config.from_dict(DATA).export(path)
    assert config.from_file(path).to_dict() == DATA
    assert tomllib.loads(path.read_text())["units"]["temperature"] == "degC"


def test_loading_has_no_effect(tmp_path):
    path = tmp_path / "project.toml"
    config.from_dict(DATA).export(path)
    config.from_file(path)
    assert Network().units.default["temperature"] == "kelvin"
    assert get_defaults()["style"] == "tespy"


def test_units_are_set_per_network():
    project = config.from_dict(DATA)
    config.apply_config(project)
    assert Network().units.default["temperature"] == "kelvin"
    nw = Network()
    nw.units.set_defaults(**project.units)
    assert nw.units.default["temperature"] == "degC"
    assert nw.units.default["pressure"] == "bar"


def test_partial_application_keeps_other_sections():
    config.apply_style(config.from_dict(DATA))
    assert Network().units.default["temperature"] == "kelvin"
    assert get_defaults()["style"] == "company"
    assert "company" in available_styles()
    assert get_style("company").categorical[:2] == ("#00395b", "#ec6707")
    assert get_defaults()["logo"] is False


def test_apply_config_takes_a_path(tmp_path):
    path = tmp_path / "project.toml"
    config.from_dict(DATA).export(path)
    config.apply_config(path)
    assert get_display_mode() == "extensive"


def test_missing_section_leaves_settings_untouched():
    config.apply_style(config.from_dict(DATA))
    config.apply_config(config.from_dict({"output": {"iterinfo": False}}))
    assert get_defaults()["style"] == "company"


def test_output_defaults_and_explicit_arguments():
    config.apply_output(config.from_dict(DATA))
    assert Network().iterinfo is False
    assert Network(iterinfo=True).iterinfo is True


def test_solve_uses_the_applied_iterinfo(capsys):
    config.apply_output(config.from_dict({"output": {"iterinfo": False}}))
    nw = _solved_network()
    nw.solve("design", print_results=False)
    assert capsys.readouterr().out == ""


def test_unknown_section_and_key_raise_with_the_file(tmp_path):
    path = tmp_path / "typo.toml"
    path.write_text('[outputs]\niterinfo = false\n')
    with pytest.raises(ValueError, match="outputs.*typo.toml"):
        config.from_file(path)
    with pytest.raises(ValueError, match="iteronfo"):
        config.from_dict({"output": {"iteronfo": False}})


def test_relative_paths_resolve_against_the_file(tmp_path):
    folder = tmp_path / "project"
    folder.mkdir()
    path = folder / "project.toml"
    path.write_text(
        '[plotting.styles.company]\nbased_on = "tespy"\nlogo = "logos/company.png"\n'
        '[logging]\nfile = "logs/tespy.log"\n'
    )
    configuration = config.from_file(path)
    assert configuration.plotting["styles"]["company"]["logo"] == str(folder / "logos" / "company.png")
    assert configuration.logging["file"] == str(folder / "logs" / "tespy.log")
    # written relative to the target file again
    configuration.export(path)
    assert tomllib.loads(path.read_text())["logging"]["file"] == "logs/tespy.log"


def test_logging_is_replaced_not_added(tmp_path):
    logger = get_logger()
    before = list(logger.handlers)
    data = {"logging": {"screen_level": "ERROR", "file": str(tmp_path / "tespy.log"), "file_level": "DEBUG"}}
    config.apply_logging(config.from_dict(data))
    config.apply_logging(config.from_dict(data))
    added = [h for h in logger.handlers if h not in before]
    assert len(added) == 2
    assert {h.level for h in added} == {logging.ERROR, logging.DEBUG}
    config.reset()
    assert logger.handlers == before


def test_current_holds_all_effective_values():
    current = config.current().to_dict()
    assert "units" not in current
    assert current["output"] == {"iterinfo": True, "display_mode": "compact"}
    assert current["plotting"]["default_style"] == "tespy"
    config.apply_config(config.from_dict(DATA))
    current = config.current().to_dict()
    assert "units" not in current
    assert current["plotting"]["styles"]["company"]["based_on"] == "tespy"
    # the settings in effect can be written and read again
    assert config.from_dict(tomllib.loads(config.current().export())).to_dict() == current


def test_reset_restores_the_built_in_defaults():
    config.apply_config(config.from_dict(DATA))
    config.reset()
    assert Network().iterinfo is True
    assert get_defaults()["style"] == "tespy"
    assert get_display_mode() == "compact"


def test_export_without_path_returns_toml_text():
    text = config.from_dict(DATA).export()
    assert tomllib.loads(text) == DATA


def test_export_leaves_out_none_values():
    style = get_style("tespy-paper").to_dict()
    del style["name"]
    exported = config.from_dict({"plotting": {"styles": {"mine": style}}}).export()
    assert "isolines" not in tomllib.loads(exported)["plotting"]["styles"]["mine"]
    config.apply_style(tomllib.loads(exported))
    assert get_style("mine").isolines is None


def test_shipped_styles_cannot_be_replaced():
    data = {"plotting": {"styles": {"tespy": {"based_on": "tespy", "categorical": ["#000000"]}}}}
    with pytest.raises(ValueError, match="tespy"):
        config.apply_style(data)
    assert get_style("tespy").categorical[0] == "#1f567d"


def test_file_level_needs_a_file(tmp_path):
    path = tmp_path / "project.toml"
    path.write_text('[logging]\nfile_level = "DEBUG"\n')
    with pytest.raises(ValueError, match="file.*project.toml"):
        config.from_file(path)


def test_failed_apply_style_changes_nothing():
    data = {"plotting": {"default_style": "nope", "styles": {"b": {"based_on": "tespy"}}}}
    with pytest.raises(KeyError):
        config.apply_style(data)
    assert "b" not in available_styles()
    assert get_defaults()["style"] == "tespy"


def test_failed_apply_logging_keeps_the_handlers(tmp_path):
    logger = get_logger()
    config.apply_logging({"logging": {"screen_level": "ERROR"}})
    handlers = list(logger.handlers)
    blocked = tmp_path / "blocked"
    blocked.write_text("")
    with pytest.raises(OSError):
        config.apply_logging({"logging": {"screen_level": "DEBUG", "file": str(blocked / "tespy.log")}})
    assert logger.handlers == handlers
    assert config.current().logging == {"screen_level": "ERROR"}


def test_section_must_be_a_table():
    with pytest.raises(ValueError, match="output.*table"):
        config.from_dict({"output": True})
