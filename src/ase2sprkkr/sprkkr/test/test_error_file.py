"""Stderr routes are declarations, not opened application handles."""

from pathlib import Path

from ase.build import bulk
import pytest

from ..calculator import SPRKKR
from ..profile import SPRKKRProfile


@pytest.mark.parametrize("selection", [None, True, "logs/stderr.txt", False])
def test_error_file_routing(tmp_path, selection):
    calculator = SPRKKR(atoms=bulk("Fe"), directory=tmp_path, empty_spheres=False,
                        profile=SPRKKRProfile(mpi=False))
    runner = calculator.create_run(output_file="case.out", error_file=selection, create_subdirs=True)
    outputs = runner.spec.files.outputs
    error = Path(outputs.stderr.local_path)
    output = tmp_path / "case.out"
    try:
        assert outputs.stdout.local_path == str(output)
        if selection is True:
            assert error == output
            assert sum(entry.local_path == str(output) for entry in outputs.entries) == 1
        elif selection is None:
            assert error == tmp_path / "case.out.err"
        elif selection is False:
            assert error != output and error.parent == tmp_path
        else:
            assert error == tmp_path / selection
        assert not error.exists()
    finally:
        runner.close()
    assert not error.exists()
