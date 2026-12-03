import pytest

import ase2sprkkr.configuration as configuration
from ase2sprkkr.configuration import definition
from ase2sprkkr.configuration_yaml import (
    YamlConfigurationWarning,
    dump_yaml_document,
    load_configuration_yaml,
    load_yaml_document,
    save_configuration_yaml,
)


def fresh_config():
    return definition.create_object()


def test_yaml_atomic_save_preserves_target_and_permissions(tmp_path, monkeypatch):
    import os
    import stat
    from ase2sprkkr import configuration_yaml

    target = tmp_path / "actual.yaml"
    target.write_text("old: true\n")
    target.chmod(0o640)
    path = tmp_path / "config.yaml"
    path.symlink_to(target)
    dump_yaml_document(path, {"new": True})
    assert path.is_symlink()
    assert load_yaml_document(target) == {"new": True}
    original = target.read_bytes()

    class BrokenYaml:
        def dump(self, data, stream):
            stream.write("partial")
            raise OSError("injected failure")

    def fail_replace(*args):
        raise OSError("injected failure")

    for module, name, failure in (
        (configuration_yaml, "_yaml", BrokenYaml),
        (configuration_yaml.os, "replace", fail_replace),
    ):
        with monkeypatch.context() as patch:
            patch.setattr(module, name, failure)
            with pytest.raises(OSError, match="injected failure"):
                dump_yaml_document(target, {"new": False})
        assert target.read_bytes() == original
        assert path.is_symlink()
        assert set(tmp_path.iterdir()) == {path, target}
        if os.name != "nt":
            assert stat.S_IMODE(target.stat().st_mode) == 0o640


def test_yaml_round_trip_named_profiles(tmp_path, monkeypatch):
    import configparser
    from types import SimpleNamespace
    from ase2sprkkr.profiles import ProfilesConfigurationContainer

    parser = configparser.ConfigParser()
    parser["sprkkr"] = {"command": "sprkkr"}
    monkeypatch.setattr(ProfilesConfigurationContainer, "_ase_config",
                        staticmethod(lambda: SimpleNamespace(parser=parser)))
    path = tmp_path / "config.yaml"
    config = fresh_config()
    profile = config.profiles.add("local")
    assert config.as_dict(only_changed="explicit", generated=False)["profiles"] == {"local": {}}
    assert profile.mpi() == "auto" and profile.mpi_warning() is True
    save_configuration_yaml(config, path)
    document = load_yaml_document(path)
    assert "ase" in config.profiles
    assert "ase" not in (document.get("profiles") or {})
    stored = (document.get("profiles") or {}).get("local", {})
    assert "mpi" not in stored and "mpi_warning" not in stored
    profile.mpi_warning.set(False)
    assert config.as_dict(only_changed="explicit", generated=False)["profiles"]["local"] == {"mpi_warning": False}
    profile.mpi.set(4)
    profile.executable_dir.set("/opt/sprkkr")
    config.default_profile.set("local")
    assert config.profiles["local"] is profile
    assert config.as_dict()["profiles"]["local"]["mpi"] == 4

    save_configuration_yaml(config, path)

    loaded = fresh_config()
    load_configuration_yaml(loaded, path)

    assert loaded.default_profile() == "local"
    assert loaded.profiles["local"].mpi() == 4
    assert loaded.profiles["local"].mpi_warning() is False
    assert loaded.profiles["local"].executable_dir() == "/opt/sprkkr"


def test_set_permanent_writes_typed_yaml(tmp_path, monkeypatch):
    path = tmp_path / "config.yaml"
    monkeypatch.setattr(configuration, "user_preferences_file", lambda: str(path))
    path.write_text("# keep me\nnomad:\n  token: old  # token comment\n", encoding="utf8")
    config = fresh_config()
    load_configuration_yaml(config, path)

    with pytest.warns(FutureWarning, match="config.executables.dir is deprecated"):
        config.running.mpi.set_permanent(6)
    config.nomad.token.set_permanent("secret")
    assert "# keep me" in path.read_text() and "# token comment" in path.read_text()

    data = load_yaml_document(path)
    assert data["profiles"]["legacy"]["mpi"] == 6
    assert isinstance(data["profiles"]["legacy"]["mpi"], int)
    assert data["nomad"]["token"] == "secret"


def test_legacy_python_generated_options_load_into_legacy_profile(tmp_path, monkeypatch):
    yaml_path = tmp_path / "config.yaml"
    legacy_path = tmp_path / "__init__.py"
    legacy_path.write_text(
        "from ase2sprkkr.configuration import config\n"
        "config.default_profile = 'legacy'\n"
        "config.profiles.add('legacy-name')\n"
        "config.executables.suffix = '_legacy'\n"
        "config.executables.dir = '/opt/sprkkr'\n"
        "config.running.mpi = 4\n",
        encoding="utf8",
    )

    config = fresh_config()
    monkeypatch.setattr(configuration, "config", config)
    monkeypatch.setattr(configuration, "user_preferences_file", lambda: str(yaml_path))
    monkeypatch.setattr(configuration, "legacy_user_preferences_file", lambda: str(legacy_path))

    with pytest.warns(FutureWarning, match="config.executables.dir is deprecated"):
        configuration.load_user_preferences()

    assert config.default_profile() == "legacy"
    assert "legacy-name" in config.profiles
    assert config.profiles["legacy"].as_dict() == {
        "mpi": 4, "mpi_warning": True,
        "executable_dir": "/opt/sprkkr", "executable_suffix": "_legacy",
    }

    yaml_path.write_text("default_profile: yaml\nprofiles:\n  yaml: {}\n", encoding="utf8")
    config = fresh_config()
    monkeypatch.setattr(configuration, "config", config)
    with pytest.warns(FutureWarning, match="config.executables.dir is deprecated"):
        configuration.load_user_preferences()
    assert "legacy-name" in config.profiles and "yaml" in config.profiles
    assert config.default_profile() == "yaml"
    assert config.running.mpi() == 4
