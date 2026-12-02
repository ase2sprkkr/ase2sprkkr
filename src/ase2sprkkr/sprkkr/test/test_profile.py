import shlex

import pytest

from ase2sprkkr.configuration import definition
from ase2sprkkr.configuration_yaml import (
    load_configuration_yaml,
    load_yaml_document,
    save_configuration_yaml,
)
from ase2sprkkr.sprkkr.profile import (
    LaunchParameters,
    SPRKKRProfile,
    profile_from_ase_command,
    resolve_sprkkr_profile,
)


def test_profile_shell_strings_round_trip_to_runtime_argv(tmp_path):
    path = tmp_path / "config.yaml"
    config = definition.create_object()
    configured = config.profiles.add("cluster")
    configured.mpi.set(["srun", "-n", "8"])
    configured.ssh_options.set(["-p", "2222", "-i", "/tmp/key file"])
    configured.executor.set("ssh")
    configured.host.set("cluster")
    configured.backend.set("direct")
    configured.detached.set(True)
    config.profiles.add("single").mpi.set(["srun"])

    save_configuration_yaml(config, path)
    data = load_yaml_document(path)
    assert data["profiles"]["cluster"]["mpi"] == "srun -n 8"
    assert data["profiles"]["cluster"]["ssh_options"] == (
        "-p 2222 -i '/tmp/key file'"
    )

    loaded = definition.create_object()
    load_configuration_yaml(loaded, path)
    profile = resolve_sprkkr_profile("cluster", configuration=loaded)

    assert profile.name == "cluster"
    assert profile.mpi == ("srun", "-n", "8")
    assert profile.ssh_options == ("-p", "2222", "-i", "/tmp/key file")
    assert profile.detached is True and SPRKKRProfile().detached is False
    assert profile.backend_config == SPRKKRProfile(backend="direct").backend_config
    assert resolve_sprkkr_profile("single", configuration=loaded).mpi == ("srun",)


def test_explicit_runtime_shell_strings_are_split():
    profile = resolve_sprkkr_profile(
        SPRKKRProfile(
            mpi="mpirun -np 4 --bind-to 'core list'",
            ssh_options="-o 'ProxyCommand=ssh jump nc %h %p' -p 2222",
        )
    )

    assert profile.mpi == tuple(shlex.split("mpirun -np 4 --bind-to 'core list'"))
    assert profile.ssh_options == tuple(
        shlex.split("-o 'ProxyCommand=ssh jump nc %h %p' -p 2222")
    )


@pytest.mark.parametrize("explicit", (False, True), ids=("default", "explicit-auto"))
def test_mpi_auto_keeps_symbolic_semantics(explicit):
    selected = SPRKKRProfile(mpi="auto") if explicit else SPRKKRProfile()
    profile = resolve_sprkkr_profile(selected)

    assert profile.mpi == "auto"
    assert profile.mpi_warning is True
    assert profile.launch_parameters.mpi == "auto"
    assert profile.launch_parameters.mpi_warning is True


def test_ase_command_locates_sprkkr_executable_family():
    profile = profile_from_ase_command("/opt/sprkkr/kkrscf_v8")

    assert profile.executable_dir == "/opt/sprkkr"
    assert profile.executable_suffix == "_v8"


def test_runtime_profile_splits_endpoint_from_launch_parameters():
    profile = SPRKKRProfile(
        executor="ssh",
        host="cluster.example",
        ssh_options=("-p", "2222"),
        remote_python=("python3",),
        backend="psij",
        psij_backend="slurm",
        psij_url="ssh://scheduler",
        executable_dir="/opt/sprkkr",
        executable_suffix="_v8",
        mpi=32,
        local_root="/home/me/project",
        remote_root="/scratch/me/project",
        input_sync="missing",
        output_sync="always",
    )

    from kkrunner.transports import SshTransport
    from kkrunner.backends.config import BackendConfig
    assert profile.transport == SshTransport(
        host="cluster.example", options=("-p", "2222"),
        python_command=("python3",),
    )
    assert profile.backend_config == BackendConfig(
        "psij", {"executor_name": "slurm", "url": "ssh://scheduler"},
    )
    assert profile.launch_parameters == LaunchParameters(
        executable_dir="/opt/sprkkr",
        executable_suffix="_v8",
        mpi=32,
        local_root="/home/me/project",
        remote_root="/scratch/me/project",
        input_sync="missing",
        output_sync="always",
    )


def test_named_kkrunner_backend_round_trips_through_user_config():
    from kkrunner.backends import SupervisedBackend

    config = definition.create_object()
    ssh = config.profiles.add("cluster")
    ssh.executor.set("ssh")
    ssh.host.set("cluster.example")
    ssh.backend.set("kkrunner")
    profile = resolve_sprkkr_profile("cluster", configuration=config)
    assert profile.backend == "kkrunner"
    assert isinstance(profile.backend_config.create(), SupervisedBackend)


def test_obsolete_process_backend_name_is_rejected():
    with pytest.raises(ValueError, match="Unknown KKRunner backend"):
        SPRKKRProfile(executor="ssh", backend="process").backend_config


def test_runtime_profile_preserves_optional_provenance_name():
    assert resolve_sprkkr_profile(SPRKKRProfile()).name is None
    profile = SPRKKRProfile(name="created-by-caller", mpi=2)
    assert resolve_sprkkr_profile(profile).name == "created-by-caller"
    assert profile.with_overrides(mpi=8).name == "created-by-caller"


def test_invalid_profile_object_is_not_silently_treated_as_local():
    import pytest
    from types import SimpleNamespace

    with pytest.raises(TypeError, match="Expected a profile"):
        resolve_sprkkr_profile(SimpleNamespace(executr="ssh"))
