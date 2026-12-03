from pathlib import Path

from ase.build import bulk
import pytest

from ..calculator import SPRKKR


@pytest.fixture(scope="module")
def li_bulk():
    # These tests need independent calculator state, not six identical
    # constructions of the same pristine Li lattice.
    return bulk("Li")


def _calculator(tmp_path, atoms, *, output_file="default.out"):
    return SPRKKR(
        atoms=atoms.copy(),
        directory=tmp_path,
        output_file=output_file,
        empty_spheres=False,
        mpi=False,
    )


@pytest.mark.parametrize("per_run", (False, True))
def test_disabled_output_for_execution_and_save_input(tmp_path, li_bulk, per_run):
    calculator = _calculator(tmp_path, li_bulk, output_file="default.out" if per_run else False)
    defaults = calculator.input_parameters
    original_potfil = defaults.CONTROL.POTFIL.result
    options = {"output_file": False} if per_run else {}
    runner = calculator.create_run(**options)
    try:
        assert runner.spec.files.outputs.stdout is None
        assert not list(tmp_path.iterdir())
    finally:
        runner.close()

    parameters, input_file, potential_file, output_file = calculator.save_input(**options)
    assert parameters is not defaults
    assert defaults.CONTROL.POTFIL.result == original_potfil
    assert Path(input_file).is_file() and Path(potential_file).is_file()
    assert output_file is None and not (tmp_path / "default.out").exists()


@pytest.mark.parametrize(("kwargs", "message"), [
    ({"directory": False}, "persistent working directory"),
    ({"input_file": False, "potential_file": False, "output_file": False, "return_files": True}, "temporary POTFIL"),
])
def test_save_input_requires_persistent_paths(tmp_path, li_bulk, kwargs, message):
    with pytest.raises(ValueError, match=message):
        _calculator(tmp_path, li_bulk).save_input(**kwargs)
