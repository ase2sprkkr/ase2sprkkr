"""Named profiles compose KKRunner transport, backend, and per-run staging."""

from dataclasses import replace
from types import SimpleNamespace

import pytest

from ase2sprkkr.configuration import definition
from ase2sprkkr.configuration_yaml import load_configuration_yaml, load_yaml_document, save_configuration_yaml
from ase2sprkkr.profiles import ProfilesConfigurationContainer
from ase2sprkkr.sprkkr.profile import (
    LaunchParameters, SPRKKRProfile, resolve_sprkkr_profile,
)
from kkrunner import FileSpec
from kkrunner.execution import MpiSpec
from kkrunner.targets import LocalTarget, SshTarget


def fresh_config(monkeypatch):
    monkeypatch.setattr(
        ProfilesConfigurationContainer, "_ase_config", staticmethod(lambda: None),
    )
    return definition.create_object()


def test_named_ssh_profile_resolves_client_and_staging(monkeypatch, tmp_path):
    configuration = fresh_config(monkeypatch)
    configuration.profiles.set({
        "cluster": {
            "executor": "ssh", "host": "user@cluster",
            "backend": "psij", "psij_backend": "slurm", "psij_url": "ssh://scheduler",
            "executable_dir": "/opt/sprkkr", "executable_suffix": "_v8",
            "local_root": "/home/user/work",
            "remote_root": "/scratch/user/work",
            "ssh_options": ["-p", "2222", "-i", "/tmp/key file"], "ssh_zstd": True,
            "remote_python": ["python3"], "detached": True,
            "input_sync": "missing", "output_sync": "always", "mpi": ["srun", "-n", "8"],
        },
    })
    configuration.profiles.add("single").mpi.set(["srun"])
    path = tmp_path / "config.yaml"
    save_configuration_yaml(configuration, path)
    data = load_yaml_document(path)["profiles"]["cluster"]
    assert data["mpi"] == "srun -n 8"
    assert data["ssh_options"] == "-p 2222 -i '/tmp/key file'"
    assert data["remote_python"] == ["python3"]
    loaded = fresh_config(monkeypatch)
    load_configuration_yaml(loaded, path)
    profile = resolve_sprkkr_profile("cluster", configuration=loaded)
    assert profile.name == "cluster" and profile.detached
    assert profile.target == SshTarget(
        "user@cluster", options=("-p", "2222", "-i", "/tmp/key file"), compression="zstd",
        python_command=("python3",),
    )
    assert profile.backend_config.name == "psij"
    assert dict(profile.backend_config.options) == {"executor_name": "slurm", "url": "ssh://scheduler"}
    # Runtime shell-string inputs must resolve identically to YAML lists.
    runtime = resolve_sprkkr_profile(replace(profile,
        mpi="mpirun -np 4 --bind-to 'core list'",
        ssh_options="-o 'ProxyCommand=ssh jump nc %h %p' -p 2222"))
    assert runtime.mpi == ("mpirun", "-np", "4", "--bind-to", "core list")
    assert runtime.ssh_options == ("-o", "ProxyCommand=ssh jump nc %h %p", "-p", "2222")
    assert profile.launch_parameters == LaunchParameters(
        executable_dir="/opt/sprkkr", executable_suffix="_v8", mpi=("srun", "-n", "8"),
        local_root="/home/user/work", remote_root="/scratch/user/work",
        input_sync="missing", output_sync="always",
    )
    direct = replace(profile, backend="direct")
    assert direct.target == profile.target and direct.backend_config.name == "direct"
    spec = profile.create_execution(
        "kkrscf", SimpleNamespace(name="/home/user/work/test.inp"),
        "/home/user/work/out", "/home/user/work", mpi_supported=True,
    )
    assert spec.mapping.local_root == "/home/user/work"
    assert spec.mapping.remote_root == "/scratch/user/work"
    assert spec.files.input_sync == "missing"
    assert spec.files.output_sync == "always"
    assert spec.argv == ("/opt/sprkkr/kkrscf_v8",)
    other = replace(profile, local_root="/another/local", remote_root="/another/remote",
                    input_sync="always", mpi=64)
    assert other.target == profile.target
    assert other.backend_config == profile.backend_config

    configured = loaded.profiles["cluster"]
    configured.backend.set("direct")
    configured.shared_filesystem.set(True)
    save_configuration_yaml(loaded, path)
    load_configuration_yaml(configuration, path)
    shared = resolve_sprkkr_profile("cluster", configuration=configuration)
    default = SPRKKRProfile()
    assert not default.detached and not default.shared_filesystem
    assert shared.shared_filesystem and shared.launch_parameters.shared_filesystem
    assert shared.backend_config == direct.backend_config
    spec = shared.create_execution("kkrscf", "/home/user/work/test.inp",
                                   "/home/user/work/out", "/home/user/work")
    assert spec.mapping.shared_filesystem
    assert spec.files.input_sync == "missing"
    assert spec.files.output_sync == "always"
    assert resolve_sprkkr_profile("single", configuration=configuration).mpi == ("srun",)
    configuration.default_profile.set("cluster")
    assert resolve_sprkkr_profile(configuration=configuration).with_overrides(mpi=2).name == "cluster"


@pytest.mark.parametrize("kwargs,message", [
    ({"executor": "ssh"}, "requires 'host'"),
    ({"executor": "ssh", "host": "cluster", "remote_command": ("custom-agent",)}, "remote_command"),
    ({"executor": "custom"}, "Unknown execution location"),
])
def test_invalid_execution_target(kwargs, message):
    with pytest.raises(ValueError, match=message):
        SPRKKRProfile(**kwargs).target


@pytest.mark.parametrize(("executor", "url"), [("local", None), ("psij", None), ("psij", "local://scheduler")])
def test_local_target_uses_selected_backend(executor, url):
    profile = SPRKKRProfile(executor=executor, psij_backend="slurm", psij_url=url)
    assert isinstance(profile.target, LocalTarget)
    assert profile.backend_config.name == ("direct" if executor == "local" else "psij")
    if executor == "psij":
        assert dict(profile.backend_config.options) == {"executor_name": "slurm", "url": url}


@pytest.mark.smoke
@pytest.mark.parametrize("mpi,supported,expected", [
    (None, True, MpiSpec.from_value("auto")),
    ("auto", True, MpiSpec.from_value("auto")),
    (8, True, MpiSpec.from_value(8)),
    (8, False, MpiSpec()),
    (False, True, MpiSpec()),
    (["mpirun", "-np", "4"], True, MpiSpec(required=True, launcher=("mpirun", "-np", "4"))),
])
def test_execution_declares_serial_and_mpi_commands(tmp_path, mpi, supported, expected):
    input_file = SimpleNamespace(name=str(tmp_path / "Fe.inp"))
    output_file = SimpleNamespace(name=str(tmp_path / "Fe.out"))
    profile = resolve_sprkkr_profile(SPRKKRProfile(
        executable_dir="/opt/sprkkr", executable_suffix="_v97", **({} if mpi is None else {"mpi": mpi})
    ))
    if mpi in (None, "auto"):
        assert profile.mpi == profile.launch_parameters.mpi == "auto"
        assert profile.mpi_warning and profile.launch_parameters.mpi_warning
    spec = profile.create_execution(
        "kkrscf", input_file, output_file, tmp_path,
        input_files=(input_file, str(tmp_path / "Fe.pot")),
        output_files=(str(tmp_path / "Fe_DOS.dos"),), mpi_supported=supported,
    )
    assert spec.argv == ("/opt/sprkkr/kkrscf_v97",)
    assert spec.mpi == expected
    assert spec.mpi_argv == (None if expected == MpiSpec() else ("/opt/sprkkr/kkrscf_v97MPI", "Fe.inp"))
    assert spec.mpi_uses_stdin == (spec.mpi_argv is None)
    assert spec.stdin is input_file and spec.stdout is output_file
    assert spec.files.input_path == input_file.name
    assert spec.files.stdin.local_path == input_file.name
    assert tuple(entry.local_path for entry in spec.files.inputs) == (input_file.name, str(tmp_path / "Fe.pot"))
    assert tuple(entry.local_path for entry in spec.files.outputs.entries) == (output_file.name, str(tmp_path / "Fe_DOS.dos"))


def test_mpi_command_uses_same_input_path_on_local_and_ssh_targets(tmp_path):
    path = tmp_path / "work" / "inputs" / "Fe.inp"
    local = SPRKKRProfile(mpi=2)
    remote = SPRKKRProfile(
        mpi=2, executor="ssh", host="cluster",
        local_root=str(tmp_path), remote_root="/scratch/calculations",
    )
    for profile, declaration in ((local, path), (local, str(path)), (local, FileSpec(path)), (remote, FileSpec(path))):
        spec = profile.create_execution("kkrscf", declaration, None, tmp_path / "work", mpi_supported=True)
        assert spec.mpi_argv == ("kkrscfMPI", "inputs/Fe.inp")
        assert spec.files.input_path == str(path)
        assert not spec.mpi_uses_stdin
