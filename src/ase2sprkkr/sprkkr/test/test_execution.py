"""SPR-KKR execution declarations."""

from types import SimpleNamespace

import pytest

from kkrunner.execution import MpiSpec

from ..profile import SPRKKRProfile


@pytest.mark.smoke
def test_profile_builds_serial_command():
    input_file = SimpleNamespace(name="/tmp/Fe.inp")
    output_file = object()
    profile = SPRKKRProfile(mpi=False)
    spec = profile.create_execution(
        "kkrscf", input_file, output_file, "/tmp",
        input_files=(input_file, "/tmp/Fe.pot"),
        output_files=(output_file, "/tmp/Fe_DOS.dos"),
        mpi_supported=True,
    )
    assert spec.argv == ("kkrscf",)
    assert spec.stdin is input_file
    assert spec.input_file is input_file
    assert spec.output_file is output_file
    assert spec.input_files == (input_file, "/tmp/Fe.pot")
    assert spec.output_files == (output_file, "/tmp/Fe_DOS.dos")


def test_profile_builds_portable_mpi_intent():
    input_file = SimpleNamespace(name="/tmp/Fe.inp")
    profile = SPRKKRProfile(
        executable_dir="/opt/sprkkr", executable_suffix="_v97",
        mpi=["mpirun", "-np", "4"],
    )
    spec = profile.create_execution(
        "kkrscf", input_file, object(), "/tmp", mpi_supported=True,
    )
    assert spec.argv == ("/opt/sprkkr/kkrscf_v97",)
    assert spec.mpi_argv == ("/opt/sprkkr/kkrscf_v97MPI", "/tmp/Fe.inp")
    assert spec.mpi == MpiSpec(required=True, launcher=("mpirun", "-np", "4"))
    assert spec.stdin is input_file


@pytest.mark.parametrize(("task", "binary"), [("SCF", "embscf"), ("DOS", "embgen")])
def test_embedded_tasks_use_native_serial_and_mpi_binary_names(task, binary):
    from ase2sprkkr import InputParameters
    from ..executables import executables

    parameters = InputParameters.create(task)
    parameters.CONTROL.CLUTYPE = "embedded"
    executable = executables.resolve(parameters.task_definition.executable, parameters)
    spec = SPRKKRProfile(executable_dir="/opt/sprkkr", mpi=2).create_execution(
        executable, SimpleNamespace(name="/tmp/cluster.inp"), object(), "/tmp",
        mpi_supported=True,
    )
    assert spec.argv == (f"/opt/sprkkr/{binary}",)
    assert spec.mpi_argv == (f"/opt/sprkkr/{binary}MPI", "/tmp/cluster.inp")


def test_non_mpi_task_ignores_profile_mpi():
    input_file = SimpleNamespace(name="/tmp/Fe.inp")
    spec = SPRKKRProfile(mpi=["mpirun", "-np", "4"]).create_execution(
        "kkrgen", input_file, object(), "/tmp", mpi_supported=False,
    )
    assert spec.argv == ("kkrgen",)
    assert spec.stdin is input_file
    assert spec.mpi == MpiSpec()
