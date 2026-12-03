"""ASE config.ini selection and atomic updates, independent of SPR-KKR binaries."""

import os
from pathlib import Path

import pytest

from ase2sprkkr import ase_profile_storage as storage


def _system_and_user_paths(tmp_path, monkeypatch):
    """Simulate Linux system and user config roots without writing to /etc."""
    system_dir = tmp_path / "etc"
    user_dir = tmp_path / "home" / "user"
    system_dir.mkdir(parents=True)
    user_dir.mkdir(parents=True)
    monkeypatch.setattr(storage.sys, "platform", "linux")
    monkeypatch.setattr(storage, "_SYSTEM_CONFIG_DIRECTORY", system_dir)
    system_file = system_dir / "ase.ini"
    user_file = user_dir / "ase.ini"
    monkeypatch.setenv("ASE_CONFIG_PATH", f"{system_file}:{user_file}")
    return system_file, user_file


def test_linux_system_config_opt_in(tmp_path, monkeypatch):
    system_file, user_file = _system_and_user_paths(tmp_path, monkeypatch)
    original = "[sprkkr]\ncommand = /system/kkrscf\n"
    system_file.write_text(original)
    monkeypatch.setenv("ASE_CONFIG_PATH", str(system_file))
    with pytest.raises(PermissionError, match="system=True"):
        storage.ase_config_target()
    with pytest.raises(PermissionError, match="system=True"):
        storage.write_ase_sprkkr({"command": "/unsafe/kkrscf"})
    assert system_file.read_text() == original
    assert storage.ase_config_target(system=True) == system_file
    storage.write_ase_sprkkr({"command": "/updated/kkrscf"}, system=True)
    updated = system_file.read_text()
    assert "command = /updated/kkrscf" in updated
    assert not user_file.exists()

    monkeypatch.setenv("ASE_CONFIG_PATH", f"{system_file}:{user_file}")
    assert storage.ase_config_target() == user_file
    storage.write_ase_sprkkr({"command": "/user/kkrscf"})
    assert system_file.read_text() == updated
    assert storage.ase_config_target(system=True) == system_file
    storage.write_ase_sprkkr({"command": "/system-again/kkrscf"}, system=True)
    updated = system_file.read_text()
    assert "command = /system-again/kkrscf" in updated
    assert user_file.read_text() == "[sprkkr]\ncommand = /user/kkrscf\n"
    monkeypatch.setenv("ASE_CONFIG_PATH", f"{user_file}:{system_file}")
    with pytest.raises(PermissionError, match="higher-priority system"):
        storage.ase_config_target()
    assert storage.ase_config_target(system=True) == system_file
    user_file.unlink()
    user_file.symlink_to(system_file)
    monkeypatch.setenv("ASE_CONFIG_PATH", f"{system_file}:{user_file}")
    with pytest.raises(PermissionError, match="system=True"):
        storage.ase_config_target()
    assert system_file.read_text() == updated


def test_windows_programdata_is_system_config_but_user_home_is_not(monkeypatch):
    monkeypatch.setattr(storage.sys, "platform", "win32")
    assert storage._is_system_config_path(Path(r"C:\\ProgramData\\ASE\\config.ini"))
    assert storage._is_system_config_path(Path(r"C:\\Users\\Default\\config.ini"))
    assert not storage._is_system_config_path(Path(r"C:\\Users\\Alice\\.config\\ase.ini"))


@pytest.mark.parametrize("system", [False, True])
@pytest.mark.parametrize("method", ["option", "root"])
def test_staged_ase_options_require_explicit_persistence(tmp_path, monkeypatch, system, method):
    import configparser
    from types import SimpleNamespace
    import ase2sprkkr.configuration as configuration
    import ase2sprkkr.configuration_yaml as yaml
    from ase2sprkkr.profiles import ProfilesConfigurationContainer

    target = _system_and_user_paths(tmp_path, monkeypatch)[0] if system else tmp_path / "ase.ini"
    original = "[sprkkr]\ncommand = /old/kkrscf\n"
    target.write_text(original)
    monkeypatch.setenv("ASE_CONFIG_PATH", str(target))
    parser = configparser.ConfigParser()
    parser.read(target)
    monkeypatch.setattr(ProfilesConfigurationContainer, "_ase_config",
                        staticmethod(lambda: SimpleNamespace(parser=parser)))
    config = configuration.definition.create_object()
    monkeypatch.setattr(configuration, "user_preferences_file", lambda: str(tmp_path / "user.yaml"))
    calls = []
    monkeypatch.setattr(yaml, "save_configuration_yaml", lambda *_: calls.append(True))

    profile = config.profiles.ase
    profile.executable_dir.set("/new")
    profile.executable_suffix.set("_v9")
    profile.mpi.set(4)
    assert profile.executable_dir() == "/new" and profile.mpi() == 4
    assert target.read_text() == original
    if method == "root":
        if system:
            with pytest.raises(PermissionError, match="system=True"):
                config.save_user_preferences()
            assert target.read_text() == original and not calls
        config.save_user_preferences(system=system)
        assert calls == [True]
    elif system:
        profile.mpi.set_permanent(4, system=True)
    else:
        profile.mpi.store_permanent()
        profile.mpi.set_permanent(8)

    assert "command = /new/kkrscf_v9" in target.read_text()
    assert f"mpi = {8 if method == 'option' and not system else 4}" in target.read_text()


def test_no_configured_path_does_not_write_somewhere_else(monkeypatch):
    monkeypatch.setenv("ASE_CONFIG_PATH", "")
    with pytest.raises(ValueError, match="empty"):
        storage.ase_config_target()


def test_append_missing_option_after_unterminated_line():
    original = "[sprkkr]\ncommand = kkrscf"
    updated = storage._rewrite_section(original, {"mpi": "4"})
    assert "command = kkrscf\nmpi = 4" in updated
