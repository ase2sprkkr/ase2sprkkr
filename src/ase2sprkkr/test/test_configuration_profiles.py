import configparser
from types import SimpleNamespace
import warnings

import pytest

from ase2sprkkr.configuration import definition
from ase2sprkkr.profiles import ProfilesConfigurationContainer


@pytest.fixture(autouse=True)
def no_host_ase_profile(monkeypatch):
    """Keep profile tests independent of the developer machine's ASE config."""
    monkeypatch.setattr(
        ProfilesConfigurationContainer,
        "_ase_config",
        staticmethod(lambda: None),
    )


def fresh_config():
    return definition.create_object()


def ase_config(command="kkrscf", **values):
    parser = configparser.ConfigParser()
    section = {"command": command}
    section.update({name: str(value) for name, value in values.items()})
    parser["sprkkr"] = section
    return SimpleNamespace(parser=parser)


def test_legacy_profile_is_created_backed_and_removed_on_clear(tmp_path, monkeypatch):
    monkeypatch.setenv("SPRKKR_EXECUTABLE_SUFFIX", "_mpi")
    from ase2sprkkr.configuration_yaml import save_configuration_yaml, load_configuration_yaml, load_yaml_document
    config = fresh_config()

    assert config.running.mpi() == "auto"
    assert config.running.mpi_warning() is True
    assert config.executables.suffix() == "_mpi"
    assert "legacy" not in config.profiles

    source = ("config.running.mpi.set(8)\n"
              "assert config.profiles['legacy'].mpi() == 8\n"
              "assert config.profiles['legacy'].mpi_warning() is True\n"
              "config.running.mpi_warning.set(False)\n"
              "config.executables.dir.set('/opt/sprkkr')\n"
              "config.executables.suffix.set('_v')\n")
    config_file = tmp_path / "legacy_config.py"
    config_file.write_text(source)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", FutureWarning)
        exec(compile(source, str(config_file), "exec"), {"config": config})
    assert len(caught) == 1
    assert caught[0].filename == str(config_file) and caught[0].lineno == 1
    for fragment in ("config.executables.dir is deprecated", "config.running.mpi_warning",
                     "ase2sprkkr config --migrate", "[sprkkr]", "command = /opt/sprkkr/kkrscf_v8",
                     "mpi = 8", "ase2sprkkr config --set profiles.local",
                     "ase2sprkkr config --set default_profile local"):
        assert fragment in str(caught[0].message)
    assert "legacy" in list(config.profiles)

    assert config.profiles.legacy_value("mpi") == 8
    assert config.profiles.legacy_value("mpi_warning") is False
    assert config.profiles.legacy_value("executable_dir") == "/opt/sprkkr"
    assert config.profiles["legacy"].as_dict() == {
        "mpi": 8,
        "mpi_warning": False,
        "executable_dir": "/opt/sprkkr",
        "executable_suffix": "_v",
    }

    legacy = config.profiles["legacy"]
    with pytest.raises(TypeError, match="read-only"):
        legacy.mpi.set(4)
    with pytest.raises(TypeError, match="read-only"):
        legacy.set({"mpi": 4})
    with pytest.raises(KeyError):
        config.find("profiles.legacy.mpi")
    with pytest.raises(KeyError):
        config.profiles.get_member("legacy.mpi", unknown="fail")
    config.profiles.add("old").mpi.set(2)
    config.profiles.set({"new": {"mpi": 3}}, unknown="fail")
    assert list(config.profiles) == ["new", "legacy"]
    assert config.profiles["new"].mpi() == 3 and config.profiles["legacy"].mpi() == 8
    config.profiles.remove("new")
    assert config.as_dict(only_changed="explicit")["profiles"]["legacy"]["mpi"] == 8

    path = tmp_path / "config.yaml"
    save_configuration_yaml(config, path)
    data = load_yaml_document(path)

    assert data["profiles"]["legacy"] == {
        "mpi": 8,
        "mpi_warning": False,
        "executable_dir": "/opt/sprkkr",
        "executable_suffix": "_v",
    }
    assert "running" not in data or "mpi" not in data["running"]
    assert "running" not in data or "mpi_warning" not in data["running"]
    assert "executables" not in data or "dir" not in data["executables"]

    loaded = fresh_config()
    load_configuration_yaml(loaded, path)
    assert loaded.running.mpi() == 8
    assert loaded.running.mpi_warning() is False
    assert loaded.executables.dir() == "/opt/sprkkr"
    assert loaded.executables.suffix() == "_v"
    with pytest.raises(TypeError, match="read-only"):
        loaded.profiles["legacy"].mpi.set(2)
    config.executables.suffix.set(None)
    config.running.mpi.set(None)
    config.running.mpi_warning.set(None)
    config.executables.dir.set(None)
    assert "legacy" not in config.profiles
    assert "legacy" not in list(config.profiles)
    assert config.executables.suffix() == "_mpi"
    config.executables.suffix.set("_custom")
    assert config.profiles["legacy"].executable_suffix() == "_custom"

def test_ase_profile_uses_common_profile_schema(monkeypatch):
    external = ase_config(
        "/opt/sprkkr/kkrscf.mpi",
        mpi=8,
        mpi_warning=False,
        executor="ssh",
        host="user@cluster",
        input_sync="always",
    )
    monkeypatch.setattr(
        ProfilesConfigurationContainer,
        "_ase_config",
        staticmethod(lambda: external),
    )

    config = fresh_config()
    complete = dict(external.parser["sprkkr"])
    external.parser["sprkkr"] = {"other": "value"}
    assert "ase" not in config.profiles
    assert config.profiles["ase"].command() is None
    external.parser["sprkkr"] = complete
    profile = config.profiles["ase"]

    assert profile.command() == "/opt/sprkkr/kkrscf.mpi"
    assert profile.executable_dir() == "/opt/sprkkr"
    assert profile.executable_suffix() == ".mpi"
    assert profile.mpi() == 8
    assert profile.mpi_warning() is False
    assert profile.executor() == "ssh"
    assert profile.host() == "user@cluster"
    assert profile.input_sync() == "always"

    external.parser["sprkkr"]["mpi"] = "4"
    assert profile.mpi() == 4

    # ASE's profile is editable through its owning config.ini file; the
    # generic repeated-section interface still cannot persist it to YAML.
    assert profile.read_only is False

    assert "ase" not in (config.as_dict().get("profiles") or {})
    external.parser["sprkkr"]["executor"] = "not-an-executor"
    with pytest.raises(ValueError):
        profile.executor()


@pytest.mark.parametrize(
    "command",
    (
        "mpirun -n 8 /opt/sprkkr/kkrscf",
        "srun /opt/sprkkr/kkrscf",
        "/opt/sprkkr/kkrspec",
        "/opt/sprkkr/{}.mpi",
    ),
)
def test_ase_profile_rejects_noncanonical_command(monkeypatch, command):
    external = ase_config(command)
    monkeypatch.setattr(
        ProfilesConfigurationContainer,
        "_ase_config",
        staticmethod(lambda: external),
    )
    config = fresh_config()

    with pytest.raises(ValueError, match="kkrscf|prefixes|wrappers"):
        config.profiles["ase"].configuration_profile()


def test_profile_resolution_precedence_and_removal(monkeypatch):
    external = ase_config("kkrscf")
    monkeypatch.setattr(ProfilesConfigurationContainer, "_ase_config",
                        staticmethod(lambda: external))
    config = fresh_config()
    with pytest.warns(FutureWarning):
        config.running.mpi.set(8)
    config.profiles.set({"cluster": {"mpi": 8}, "local": {"mpi": 4}}, unknown="fail")
    local = config.profiles["local"]
    assert config.profiles.resolve_name() == "ase"
    assert config.profiles.resolve("legacy").source == "legacy"
    assert config.profiles["default"].name == "ase"
    names = list(config.profiles)
    items = dict(config.profiles.items())
    assert set(names) == {"cluster", "local", "legacy", "ase"}
    assert list(items) == names and len(config.profiles) == len(names)
    assert [profile.name for profile in config.profiles.values()] == names
    assert items["local"] is local and not local.read_only
    assert items["legacy"].read_only and not items["ase"].read_only
    assert items["ase"].source == "ase"

    for name in ("legacy", "ase", "default"):
        with pytest.raises(ValueError, match="reserved profile"):
            config.profiles.add(name)
    for name in ("legacy", "ase"):
        with pytest.raises(ValueError, match="read-only"):
            config.profiles.set({name: {"mpi": 8}}, unknown="fail", merge=True)
        with pytest.raises(ValueError, match="read-only"):
            config.set({"profiles": {name: {"mpi": 8}}}, unknown="fail")
    with pytest.raises(ValueError, match="reserved profile name"):
        config.profiles.remove("legacy")
    config.default_profile.set("cluster")
    with pytest.raises(ValueError, match="default execution profile"):
        config.profiles.remove("cluster")
    assert config.profiles["cluster"].mpi() == 8

    config.default_profile.set("local")
    assert config.profiles.resolve() is local
    config.profiles.remove("cluster")
    assert "cluster" not in config.profiles
    assert config.profiles["local"] is local and local.mpi() == 4
    assert config.profiles["legacy"].mpi() == 8
    with pytest.raises(KeyError):
        config.profiles.remove("missing")
    config.default_profile.set("missing")
    with pytest.raises(KeyError, match="Unknown execution profile"):
        config.profiles.resolve()
