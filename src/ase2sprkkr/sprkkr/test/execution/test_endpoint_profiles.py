"""KKRunner wip2 execution profiles keep transport, backend, and staging distinct."""

from dataclasses import replace

import pytest

from kkrunner.client import EndpointClient
from kkrunner.transports import LocalTransport, SshTransport
from kkrunner.execution import MpiSpec

from ase2sprkkr.sprkkr.profile import (
    SPRKKRProfile,
    client_from_profile,
    create_client_from_profile,
)


def test_local_profile_uses_direct_backend_and_reuses_client():
    profile = SPRKKRProfile(mpi="auto")
    client = client_from_profile(profile)
    assert isinstance(client, EndpointClient)
    assert client.transport == LocalTransport()
    assert client.backend.name == "direct"
    unused = replace(profile, mpi=8, host="unused", ssh_options=("-p", "2222"),
                     ssh_zstd=True, psij_backend="unused", psij_url="unused")
    assert unused.transport == profile.transport and unused.backend_config == profile.backend_config
    assert client_from_profile(unused) is client


def test_backend_selection_is_independent_of_ssh_transport():
    profile = SPRKKRProfile(
        executor="ssh", host="example.org",
        backend="direct", ssh_options=("-p", "2222"),
        remote_python=("python3", "-I"),
        local_root="/local", remote_root="/remote",
    )
    client = create_client_from_profile(profile)
    assert isinstance(client.transport, SshTransport)
    assert client.transport.host == "example.org"
    assert client.transport.options == ("-p", "2222")
    assert client.transport.python_command == ("python3", "-I")
    assert client.backend.name == "direct"

    from kkrunner.backends import SupervisedBackend

    managed = create_client_from_profile(replace(profile, backend=None))
    assert isinstance(managed.backend, SupervisedBackend)
    assert managed.backend.name == "kkrunner"
    assert managed.transport == client.transport


def test_legacy_psij_profile_selects_slurm():
    psij = SPRKKRProfile(executor="psij")
    client = create_client_from_profile(psij)
    assert client.backend.name == "psij"
    assert client.backend.options == {"executor_name": "slurm", "url": None}


def test_staging_is_per_run_not_client_identity(tmp_path):
    a = SPRKKRProfile(
        executor="ssh", host="example.org",
        local_root=tmp_path, remote_root="/scratch/a", input_sync="missing",
    )
    b = replace(a, local_root=tmp_path / "different", remote_root="/scratch/b", input_sync="always", mpi=64)
    assert a.transport == b.transport and a.backend_config == b.backend_config
    assert a.launch_parameters != b.launch_parameters
    assert client_from_profile(a) is client_from_profile(b)
    with (tmp_path / "in.inp").open("w") as input_file:
        spec = a.create_execution("kkrscf", input_file, tmp_path / "out", tmp_path)
    assert spec.staging.local_root == str(tmp_path)
    assert spec.staging.remote_root == "/scratch/a"
    assert spec.staging.input_sync == "missing"


def test_mpi_spec_is_independent_of_backend(tmp_path):
    input_file = tmp_path / "case.inp"
    input_file.write_text("input")
    spec = SPRKKRProfile(mpi="auto").create_execution(
        "kkrscf", input_file, tmp_path / "output", tmp_path, mpi_supported=True,
    )
    assert spec.mpi == MpiSpec.from_value("auto")
    assert spec.argv == ("kkrscf",)
    assert spec.mpi_argv == ("kkrscfMPI", input_file.name)
    assert spec.mpi_uses_stdin is False

    serial = SPRKKRProfile(mpi=False).create_execution(
        "kkrscf", input_file, tmp_path / "output", tmp_path, mpi_supported=True,
    )
    assert serial.mpi == MpiSpec()
    assert serial.mpi_argv is None


def test_invalid_ssh_profile_rejected():
    with pytest.raises(ValueError, match="requires 'host'"):
        SPRKKRProfile(executor="ssh").transport
    with pytest.raises(ValueError, match="remote_command"):
        SPRKKRProfile(
            executor="ssh", host="example.org", remote_command=("custom-agent",)
        ).transport
