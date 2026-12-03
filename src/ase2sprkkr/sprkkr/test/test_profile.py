import shlex

import pytest

from ase2sprkkr.configuration import definition
from ase2sprkkr.configuration_yaml import (
    load_configuration_yaml,
    load_yaml_document,
    save_configuration_yaml,
)
from ase2sprkkr.sprkkr.profile import (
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
    loaded.default_profile.set("cluster")
    assert resolve_sprkkr_profile(configuration=loaded).with_overrides(mpi=2).name == "cluster"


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


@pytest.mark.parametrize("explicit", [False, True])
def test_named_kkrunner_backend_round_trips_through_user_config(explicit):
    from kkrunner.backends import SupervisedBackend

    config = definition.create_object()
    ssh = config.profiles.add("cluster")
    ssh.executor.set("ssh")
    ssh.host.set("cluster.example")
    if explicit:
        ssh.backend.set("kkrunner")
    profile = resolve_sprkkr_profile("cluster", configuration=config)
    assert profile.backend_config.name == "kkrunner"
    assert profile.backend_config.implementation is SupervisedBackend


def test_obsolete_process_backend_name_is_rejected():
    with pytest.raises(ValueError, match="Unknown KKRunner backend"):
        SPRKKRProfile(executor="ssh", backend="process").backend_config


def test_runtime_profile_preserves_optional_provenance_name():
    assert resolve_sprkkr_profile(SPRKKRProfile()).name is None
    profile = SPRKKRProfile(name="created-by-caller", mpi=2)
    assert resolve_sprkkr_profile(profile).name == "created-by-caller"
    assert profile.with_overrides(mpi=8).name == "created-by-caller"
    unused = SPRKKRProfile(host="unused", ssh_options=("-p", "2222"),
                           ssh_zstd=True, psij_backend="unused", psij_url="unused")
    assert SPRKKRProfile().target == unused.target
    assert SPRKKRProfile().backend_config == unused.backend_config


def test_invalid_profile_object_is_not_silently_treated_as_local():
    import pytest
    from types import SimpleNamespace

    with pytest.raises(TypeError, match="Expected a profile"):
        resolve_sprkkr_profile(SimpleNamespace(executr="ssh"))


def test_shared_filesystem_profile_round_trip(tmp_path):
    path = tmp_path / "config.yaml"
    config = definition.create_object()
    config.profiles.set({"cluster": {
        "executor": "ssh", "host": "cluster", "shared_filesystem": True,
        "local_root": "/mnt/work", "remote_root": "/scratch/work",
        "input_sync": "always", "output_sync": "changed",
    }})
    save_configuration_yaml(config, path)
    restored = definition.create_object()
    load_configuration_yaml(restored, path)
    profile = resolve_sprkkr_profile("cluster", configuration=restored)
    assert not SPRKKRProfile().shared_filesystem
    assert profile.shared_filesystem and profile.launch_parameters.shared_filesystem
    spec = profile.create_execution("kkrscf", "/mnt/work/run.inp", "/mnt/work/run.out", "/mnt/work")
    assert spec.mapping.shared_filesystem
    assert spec.files.input_sync == spec.files.output_sync == "never"
