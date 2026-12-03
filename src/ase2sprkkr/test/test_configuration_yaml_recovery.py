import pytest

from ase2sprkkr.configuration import definition
from ase2sprkkr.configuration_yaml import (
    YamlConfigurationWarning,
    load_configuration_yaml,
    load_yaml_document,
    save_configuration_yaml,
)


def fresh_config():
    return definition.create_object()


@pytest.mark.parametrize("name, body, default, expected_warning", [
    ("broken", "    mpi: {nonsense: true}\n    executable_dir: /opt/broken\n", None, True),
    ("broken", "    mpi: 8\n    executble_dir: /typo\n", None, True),
    ("ase", "    mpi: 8\n", None, True),
    ("missing", "", "missing", False),
    ("broken", "    mpi: {nonsense: true}\n", "broken", True),
])
def test_invalid_profile_and_default_do_not_disable_valid_profiles(
    tmp_path, name, body, default, expected_warning,
):
    path = tmp_path / "config.yaml"
    text = f"default_profile: {default}\n" if default else ""
    text += "profiles:\n  local:\n    mpi: 4\n    executable_dir: /opt/local\n"
    if body:
        text += f"  {name}:\n" + body
    path.write_text(text, encoding="utf8")
    config = fresh_config()
    with pytest.warns(YamlConfigurationWarning) as caught:
        document = load_configuration_yaml(config, path)
    messages = "\n".join(str(item.message) for item in caught)
    if expected_warning:
        assert f"profile '{name}'" in messages
    if default:
        assert "default_profile" in messages
        assert document["default_profile"] == default
    assert config.default_profile() is None
    assert name not in config.profiles._values
    if name != "ase":
        assert name not in config.profiles
    assert config.profiles["local"].mpi() == 4
    assert config.profiles["local"].executable_dir() == "/opt/local"


@pytest.mark.filterwarnings("ignore:^config.executables.dir is deprecated:FutureWarning")
def test_invalid_section_option_does_not_disable_siblings(tmp_path):
    path = tmp_path / "config.yaml"
    path.write_text(
        "running:\n"
        "  print_output: 42\n"
        "  mpi_warning: false\n"
        "nomad:\n"
        "  token: valid-token\n",
        encoding="utf8",
    )

    config = fresh_config()
    initial_print_output = config.running.print_output()
    with pytest.warns(YamlConfigurationWarning, match="running.print_output"):
        load_configuration_yaml(config, path)

    assert config.running.mpi_warning() is False
    assert config.nomad.token() == "valid-token"
    assert config.running.print_output() == initial_print_output


@pytest.mark.filterwarnings("ignore:^config.executables.dir is deprecated:FutureWarning")
@pytest.mark.parametrize("local_preexisting", (True, False), ids=("existing-local", "added-local"))
def test_save_preserves_invalid_and_unknown_raw_yaml(tmp_path, local_preexisting):
    path = tmp_path / "config.yaml"
    path.write_text(
        "# keep document comment\n"
        "profiles:\n"
        + ("  local:\n    mpi: 4\n    # executable installation\n    executable_dir: /old/path\n" if local_preexisting else "")
        + "  broken:\n"
        "    # keep broken profile\n"
        "    mpi:\n"
        "      nonsense: true\n"
        "unknown_future_option:\n"
        "  value: 17\n"
        "default_profile: missing  # keep invalid value\n"
        "running:\n"
        "  print_output: 42\n"
        "nomad:\n"
        "  token: old\n",
        encoding="utf8",
    )

    document = load_yaml_document(path)
    config = fresh_config()
    with pytest.warns(YamlConfigurationWarning):
        load_configuration_yaml(config, path)

    if local_preexisting:
        assert config.profiles["local"].mpi() == 4
    else:
        config.profiles.add("local").mpi.set(4)
    config.profiles["local"].executable_dir.set("/new/path")
    config.nomad.token.set("new")
    config.running.mpi_warning.set(False)
    save_configuration_yaml(config, path, document)

    data = load_yaml_document(path)
    text = path.read_text(encoding="utf8")
    assert data["profiles"]["broken"]["mpi"] == {"nonsense": True}
    assert data["profiles"]["local"]["mpi"] == 4
    assert data["unknown_future_option"] == {"value": 17}
    assert data["nomad"]["token"] == "new"
    assert "# keep document comment" in text
    assert "# keep broken profile" in text
    assert data["default_profile"] == "missing"
    assert "# keep invalid value" in text
    assert data["running"]["print_output"] == 42
    assert "mpi_warning" not in data["running"]
    assert data["profiles"]["legacy"]["mpi_warning"] is False
    assert data["profiles"]["local"]["executable_dir"] == "/new/path"
    if local_preexisting:
        assert "# executable installation" in text


def test_explicit_valid_profile_replaces_invalid_raw_profile(tmp_path):
    path = tmp_path / "config.yaml"
    path.write_text(
        "profiles:\n"
        "  cluster:\n"
        "    mpi:\n"
        "      nonsense: true\n"
        "    obsolete_garbage: keep-me\n",
        encoding="utf8",
    )

    document = load_yaml_document(path)
    config = fresh_config()
    with pytest.warns(YamlConfigurationWarning):
        load_configuration_yaml(config, path)

    profile = config.profiles.add("cluster")
    profile.mpi.set(6)
    profile.executable_dir.set("/opt/sprkkr")
    save_configuration_yaml(config, path, document)

    data = load_yaml_document(path)
    assert data["profiles"]["cluster"] == {
        "mpi": 6,
        "executable_dir": "/opt/sprkkr",
    }
