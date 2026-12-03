import configparser
from types import SimpleNamespace
import warnings

import pytest

from ase2sprkkr.configuration import definition
from ase2sprkkr.configuration_migration import migrate_legacy_configuration
from ase2sprkkr.configuration_yaml import load_configuration_yaml, load_yaml_document
from ase2sprkkr.profiles import ProfilesConfigurationContainer


@pytest.mark.parametrize("ase, existing, assignments, expected, default", [
    pytest.param(False, False, {"mpi": 4, "mpi_warning": False, "executable_suffix": "_v8"},
                 {"mpi": 4, "mpi_warning": False, "executable_suffix": "_v8"}, "local", id="legacy"),
    pytest.param(True, False, {"mpi": 8}, {"mpi": 8}, None, id="ase-precedence"),
    pytest.param(False, True, {"mpi": 8}, {"mpi": 8}, "local-2", id="name-collision"),
    pytest.param(False, False, {"mpi": "auto", "mpi_warning": True}, {}, "local", id="implicit-defaults"),
    pytest.param(False, False, {"mpi_warning": False}, {"mpi_warning": False}, "local", id="explicit-warning"),
])
def test_migration_preserves_profile_identity_and_explicit_settings(
    tmp_path, monkeypatch, ase, existing, assignments, expected, default,
):
    parser = configparser.ConfigParser()
    parser["sprkkr"] = {"command": "/opt/ase/kkrscf", "mpi": "2"}
    external = SimpleNamespace(parser=parser) if ase else None
    monkeypatch.setattr(ProfilesConfigurationContainer, "_ase_config", staticmethod(lambda: external))
    source, destination = tmp_path / "__init__.py", tmp_path / "config.yaml"
    directory = "/opt/legacy" if ase or existing else "/opt/sprkkr"
    body = "from ase2sprkkr.configuration import config\n"
    if existing:
        body += "config.profiles.add('local').mpi.set(2)\n"
    body += f"config.executables.dir = {directory!r}\n"
    for name, value in assignments.items():
        field = "executables.suffix" if name == "executable_suffix" else f"running.{name}"
        body += f"config.{field} = {value!r}\n"
    via_cli = not ase and not existing and assignments.get("executable_suffix") == "_v8"
    if via_cli:
        body += "custom_python_hook = 42\n"
    source.write_text(body, encoding="utf8")

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", FutureWarning)
        if via_cli:
            from ase2sprkkr_cli.commands.config import _migrate
            _migrate(SimpleNamespace(keep_init=False, clean_init=False, delete_init=False),
                     str(source), str(destination))
            migrated = definition.create_object()
            load_configuration_yaml(migrated, destination)
        else:
            migrated = migrate_legacy_configuration(source, destination, definition)
    assert caught == []
    assert migrated.default_profile() == default
    assert migrated.profiles.resolve_name() == ("ase" if ase else default)
    assert "legacy" not in migrated.profiles
    name = "local-2" if existing else "local"
    profile = migrated.profiles[name]
    assert profile.mpi() == assignments.get("mpi", "auto")
    assert profile.mpi_warning() is assignments.get("mpi_warning", True)
    assert profile.executable_dir() == directory
    if "executable_suffix" in assignments:
        assert profile.executable_suffix() == assignments["executable_suffix"]
    if existing:
        assert migrated.profiles["local"].mpi() == 2

    data = load_yaml_document(destination)
    assert data.get("default_profile") == default
    assert "legacy" not in data["profiles"]
    assert data["profiles"][name] == {"executable_dir": directory, **expected}
    assert source.read_text(encoding="utf8").strip() == ("custom_python_hook = 42" if via_cli else body.strip())
    assert source.with_suffix(".py.bak").read_text(encoding="utf8") == body
