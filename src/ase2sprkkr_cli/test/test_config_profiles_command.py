import argparse
from functools import cache
from types import SimpleNamespace

import pytest

from ase2sprkkr.configuration import definition
from ase2sprkkr_cli.commands import config as config_command


@cache
def _parser():
    parser = argparse.ArgumentParser()
    config_command.parser(parser)
    return parser


def _args(*argv):
    return _parser().parse_args(argv)


def _run_with_config(monkeypatch, config, *argv):
    import ase2sprkkr.configuration as configuration

    saved = []
    monkeypatch.setattr(configuration, "config", config)
    monkeypatch.setattr(
        type(config),
        "save_user_preferences",
        lambda self: saved.append(
            self.as_dict(only_changed="explicit", generated=False)
        ),
    )
    monkeypatch.setattr(configuration, "user_preferences_file", lambda: "/tmp/unused-config.yaml")
    monkeypatch.setattr(configuration, "legacy_user_preferences_file", lambda: "/tmp/unused-init.py")

    config_command.run(_args(*argv), SimpleNamespace())
    return saved


def test_config_profile_lifecycle_and_atomicity(monkeypatch, capsys):
    config = definition.create_object()
    saved = _run_with_config(monkeypatch, config, "--set", "profiles.cluster.mpi_warning", "false")
    profile = config.profiles["cluster"]
    assert profile.mpi() == "auto" and profile.mpi_warning() is False
    assert saved == [{"profiles": {"cluster": {"mpi_warning": False}}}]

    saved = _run_with_config(monkeypatch, config, "--set", "profiles.cluster.mpi", "8")
    profile = config.profiles["cluster"]
    assert profile.mpi() == 8 and len(saved) == 1
    profile.executable_suffix.set(".x")
    saved = _run_with_config(monkeypatch, config, "--set", "profiles.cluster",
                             "{mpi: 4, executable_dir: /opt/sprkkr}")
    profile = config.profiles["cluster"]
    assert profile.mpi() == 4 and profile.executable_dir() == "/opt/sprkkr"
    assert profile.executable_suffix() == ".x" and profile.mpi_warning() is False
    assert len(saved) == 1

    saved = _run_with_config(monkeypatch, config, "--set", "profiles.other",
                             "{mpi: 8, executable_dir: /blablabla}")
    assert config.profiles["other"].mpi() == 8
    assert config.profiles["other"].executable_dir() == "/blablabla"
    assert len(saved) == 1

    for name in ("bad", "cluster"):
        assert not _run_with_config(monkeypatch, config, "--set", f"profiles.{name}",
                                    "{mpi: 7, executble_dir: /typo}")
        assert "Invalid configuration value" in capsys.readouterr().out
    assert "bad" not in config.profiles and config.profiles["cluster"].mpi() == 4
    assert not _run_with_config(monkeypatch, config, "--system", "--set", "profiles.invalid.mpi", "4")
    assert "invalid" not in config.profiles
    assert "--system is only valid for ASE" in capsys.readouterr().out
    for field, value in (("profiles.legacy.mpi", "8"), ("profiles.legacy", "{mpi: 8}")):
        assert _run_with_config(monkeypatch, config, "--set", field, value) == []
        assert "reserved profile name" in capsys.readouterr().out

    config.default_profile.set("cluster")
    saved = _run_with_config(monkeypatch, config, "--set", "profiles.default.executable_suffix", "_v8")
    assert config.default_profile() == "cluster"
    assert config.profiles["cluster"].executable_suffix() == "_v8"
    assert len(saved) == 1 and "default" not in saved[0]["profiles"]
    _run_with_config(monkeypatch, config, "--unset", "profiles.cluster.executable_suffix")

    assert _run_with_config(monkeypatch, config, "--list-profiles") == []
    output = capsys.readouterr().out.splitlines()
    assert "cluster (default)" in output
    assert "other" in output

    assert _run_with_config(monkeypatch, config, "--unset", "profiles.cluster") == []
    assert "default execution profile" in capsys.readouterr().out
    assert "cluster" in config.profiles
    assert config.default_profile() == "cluster"

    saved = _run_with_config(monkeypatch, config, "--unset", "profiles.cluster.mpi")
    assert config.profiles["cluster"].mpi() == "auto"
    assert saved == [{"default_profile": "cluster", "profiles": {
        "cluster": {"executable_dir": "/opt/sprkkr", "mpi_warning": False},
        "other": {"mpi": 8, "executable_dir": "/blablabla"}}}]

    saved = _run_with_config(monkeypatch, config, "--unset", "default_profile")
    assert len(saved) == 1
    assert config.default_profile() is None
    saved = _run_with_config(monkeypatch, config, "--unset", "profiles.cluster")
    assert "cluster" not in config.profiles
    assert config.profiles["other"].mpi() == 8
    assert saved == [{"profiles": {"other": {"mpi": 8, "executable_dir": "/blablabla"}}}]


@pytest.mark.parametrize("system", [False, True])
def test_ase_profile_cli_modifies_existing_config_and_not_yaml(tmp_path, monkeypatch, capsys, system):
    import configparser
    import stat
    from ase2sprkkr import ase_profile_storage as storage
    from ase2sprkkr.profiles import ProfilesConfigurationContainer

    path = tmp_path / "ase.ini"
    path.write_text("# my ASE settings\n[espresso]\ncommand = pw.x\n"
                    "\n[sprkkr]\n# user comment\ncommand = /old/kkrscf_v7\nmpi = 4\n"
                    "\n[abinit]\ncommand = abinit\n")
    path.chmod(0o640)
    link = tmp_path / "config.ini"
    link.symlink_to(path)
    monkeypatch.setenv("ASE_CONFIG_PATH", str(link))
    if system:
        monkeypatch.setattr(storage.sys, "platform", "linux")
        monkeypatch.setattr(storage, "_SYSTEM_CONFIG_DIRECTORY", tmp_path)
    parser = configparser.ConfigParser()
    parser.read(path)
    external = SimpleNamespace(parser=parser)
    monkeypatch.setattr(
        ProfilesConfigurationContainer, "_ase_config",
        staticmethod(lambda: external),
    )
    config = definition.create_object()
    assert config.profiles.resolve_name() == "ase"

    if system:
        original = path.read_text()
        assert not _run_with_config(monkeypatch, config, "--set", "profiles.ase.executable_dir", "/unsafe")
        assert path.read_text() == original
        assert not _run_with_config(monkeypatch, config, "--system", "--set",
                                    "profiles.ase.executable_dir", "/new")
        assert "command = /new/kkrscf_v7" in path.read_text()
        return

    saved = _run_with_config(
        monkeypatch, config, "--set", "profiles.default.executable_dir", "/new"
    )
    assert saved == []
    assert config.default_profile() is None
    assert config.profiles["ase"].executable_dir() == "/new"
    assert config.profiles["ase"].executable_suffix() == "_v7"
    assert "command = /new/kkrscf_v7" in path.read_text()
    assert "[espresso]\ncommand = pw.x" in path.read_text()

    saved = _run_with_config(
        monkeypatch, config, "--set", "profiles.ase.executable_suffix", "_v8"
    )
    assert saved == []
    assert config.profiles["ase"].command() == "/new/kkrscf_v8"
    assert "command = /new/kkrscf_v8" in path.read_text()

    original = path.read_text()
    assert _run_with_config(monkeypatch, config, "--set", "profiles.ase.not_an_option", "4") == []
    assert path.read_text() == original
    assert "Invalid configuration value" in capsys.readouterr().out

    assert not _run_with_config(monkeypatch, config, "--set", "profiles.ase.mpi", "false")
    assert config.profiles["ase"].mpi() is False
    assert "mpi = false" in path.read_text()
    assert not _run_with_config(monkeypatch, config, "--unset", "profiles.default.mpi")
    assert "mpi =" not in path.read_text()
    assert config.profiles["ase"].mpi() == "auto"
    assert not _run_with_config(monkeypatch, config, "--unset", "profiles.ase")
    assert "virtual profile" in capsys.readouterr().out

    assert link.is_symlink()
    data = path.read_text()
    assert "# user comment" in data and "# my ASE settings" in data
    assert "[espresso]\ncommand = pw.x" in data
    assert "[abinit]\ncommand = abinit" in data
    assert stat.S_IMODE(path.stat().st_mode) == 0o640
    monkeypatch.setenv("ASE_CONFIG_PATH", str(path))

    def fail_replace(*args):
        raise OSError("simulated rename failure")

    with monkeypatch.context() as patch:
        patch.setattr(storage.os, "replace", fail_replace)
        with pytest.raises(OSError, match="simulated"):
            storage.write_ase_sprkkr({"command": "kkrscf_v9"})
    assert path.read_text() == data
    assert set(tmp_path.iterdir()) == {path, link}
    invalid = "[sprkkr\ncommand = invalid\n"
    path.write_text(invalid)
    with pytest.raises(Exception):
        storage.write_ase_sprkkr({"command": "kkrscf"})
    assert path.read_text() == invalid



def test_edit_existing_sprkkr_profile_in_precedence_order(tmp_path, monkeypatch):
    import os
    import configparser
    from ase2sprkkr import ase_profile_storage as storage
    from ase2sprkkr.profiles import ProfilesConfigurationContainer

    first, second, third = (tmp_path / "first.ini", tmp_path / "second.ini",
                            tmp_path / "config" / "third.ini")
    monkeypatch.setenv("ASE_CONFIG_PATH", os.pathsep.join(map(str, (first, second, third))))
    assert storage.ase_config_target() == third
    first.write_text("[abinit]\ncommand = abinit\n")
    second.write_text("[espresso]\ncommand = pw.x\n")
    assert storage.ase_config_target() == third
    external = SimpleNamespace(parser=configparser.ConfigParser())
    monkeypatch.setattr(ProfilesConfigurationContainer, "_ase_config", staticmethod(lambda: external))
    config = definition.create_object()
    assert _run_with_config(monkeypatch, config, "--set", "profiles.default.executable_dir", "/new") == []
    assert config.default_profile() is None and config.profiles.resolve_name() == "ase"
    assert third.read_text() == "[sprkkr]\ncommand = /new/kkrscf\n"
    assert first.read_text() == "[abinit]\ncommand = abinit\n"
    assert second.read_text() == "[espresso]\ncommand = pw.x\n"
    first.write_text("[sprkkr]\ncommand = /first/kkrscf\nmpi = 2\n")
    third.write_text("[other]\nsetting = value\n")

    # The highest-priority file exists but does not define [sprkkr].
    assert storage.ase_config_target() == first
    storage.write_ase_sprkkr({"command": "/updated/kkrscf"})
    assert "command = /updated/kkrscf" in first.read_text()
    assert second.read_text() == "[espresso]\ncommand = pw.x\n"
    assert third.read_text() == "[other]\nsetting = value\n"

    # Another [sprkkr] section at a higher priority wins, even when it
    # supplies only one setting and inherits command from the first file.
    second.write_text("[sprkkr]\nmpi = 4\n")
    parser = configparser.ConfigParser()
    parser.read([first, second, third])
    assert parser["sprkkr"]["command"] == "/updated/kkrscf"
    assert parser["sprkkr"]["mpi"] == "4"
    assert storage.ase_config_target() == second
    storage.write_ase_sprkkr({"command": "/second/kkrscf"})
    assert "command = /second/kkrscf" in second.read_text()
    assert "command = /updated/kkrscf" in first.read_text()
    assert third.read_text() == "[other]\nsetting = value\n"
    parser.read([first, second, third])
    assert parser["sprkkr"]["command"] == "/second/kkrscf"
    assert parser["sprkkr"]["mpi"] == "4"


def test_cli_rejects_undocumented_system_wide_alias():
    with pytest.raises(SystemExit):
        _args("--system-wide", "--set", "profiles.ase.mpi", "4")
