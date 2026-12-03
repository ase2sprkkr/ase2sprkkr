"""SPR-KKR-specific execution declarations."""

from types import SimpleNamespace

import pytest

from kkrunner.execution import MpiSpec

from ..profile import SPRKKRProfile


@pytest.mark.smoke
def test_profile_builds_serial_command():
    input_file = SimpleNamespace(name="/tmp/Fe.inp")
    output_file = SimpleNamespace(name="/tmp/Fe.out")
    profile = SPRKKRProfile(mpi=False)
    spec = profile.create_execution(
        "kkrscf", input_file, output_file, "/tmp",
        input_files=(input_file, "/tmp/Fe.pot"),
        output_files=("/tmp/Fe_DOS.dos",),
        mpi_supported=True,
    )
    assert spec.argv == ("kkrscf",)
    assert spec.stdin is input_file
    assert spec.files.input_path == input_file.name
    assert spec.stdout is output_file
    assert tuple(entry.local_path for entry in spec.files.inputs) == (input_file.name, "/tmp/Fe.pot")
    assert tuple(entry.local_path for entry in spec.files.outputs.entries) == (output_file.name, "/tmp/Fe_DOS.dos")


def test_profile_builds_portable_mpi_intent():
    input_file = SimpleNamespace(name="/tmp/Fe.inp")
    profile = SPRKKRProfile(
        executable_dir="/opt/sprkkr", executable_suffix="_v97",
        mpi=["mpirun", "-np", "4"],
    )
    spec = profile.create_execution(
        "kkrscf", input_file, "/tmp/Fe.out", "/tmp", mpi_supported=True,
    )
    assert spec.argv == ("/opt/sprkkr/kkrscf_v97",)
    assert spec.mpi_argv == ("/opt/sprkkr/kkrscf_v97MPI", "Fe.inp")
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
        executable, SimpleNamespace(name="/tmp/cluster.inp"), "/tmp/Fe.out", "/tmp",
        mpi_supported=True,
    )
    assert spec.argv == (f"/opt/sprkkr/{binary}",)
    assert spec.mpi_argv == (f"/opt/sprkkr/{binary}MPI", "cluster.inp")


