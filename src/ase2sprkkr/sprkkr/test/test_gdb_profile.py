from types import SimpleNamespace

import pytest

from kkrunner.execution import MpiSpec
from ase2sprkkr.sprkkr.profile import SPRKKRProfile


@pytest.mark.parametrize("mpi, expected", [
    (False, MpiSpec(warning=False)),
    (4, MpiSpec(required=True, autodetect=True, process_count=4, warning=False)),
    ("auto", MpiSpec(autodetect=True, warning=False)),
])
def test_gdb_execution(tmp_path, mpi, expected):
    profile = SPRKKRProfile(mpi=mpi, mpi_warning=False)
    spec = profile.create_execution(
        "kkrscf", SimpleNamespace(name=str(tmp_path / "run.inp")),
        None, str(tmp_path), mpi_supported=True, gdb=True,
    )
    assert spec.argv == ("gdb", "kkrscf")
    assert spec.mpi_argv == (None if mpi is False else (
        "xterm", "-e", "gdb", "--args", "kkrscfMPI", "run.inp"))
    assert spec.mpi == expected
    assert spec.files.input_sync == spec.files.output_sync == "changed"
    assert spec.stdin is None
