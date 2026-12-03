import pytest

from ase2sprkkr.configuration import definition
from ase2sprkkr.sprkkr.profile import (
    SPRKKRProfile,
    profile_from_ase_command,
    resolve_sprkkr_profile,
)


def test_ase_command_locates_sprkkr_executable_family():
    profile = profile_from_ase_command("/opt/sprkkr/kkrscf_v8")

    assert profile.executable_dir == "/opt/sprkkr"
    assert profile.executable_suffix == "_v8"


def test_named_kkrunner_backend_round_trips_through_user_config():
    from kkrunner.backends import SupervisedBackend

    config = definition.create_object()
    ssh = config.profiles.add("cluster")
    ssh.executor.set("ssh")
    ssh.host.set("cluster.example")
    default = resolve_sprkkr_profile("cluster", configuration=config)
    assert default.backend_config.name == "kkrunner"
    assert default.backend_config.implementation is SupervisedBackend
    ssh.backend.set("kkrunner")
    assert resolve_sprkkr_profile("cluster", configuration=config).backend_config == default.backend_config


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
