from pathlib import Path

from ase.build import bulk
import pytest

from ...input_parameters.input_parameters import InputParameters
from ...potentials.potentials import Potential
from ..calculation import PreparedCalculation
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


@pytest.fixture
def lightweight_serialization(monkeypatch):
    """Preserve real file setup, avoiding unrelated POT/IPD serialization."""
    calls = []

    def save_potential(self, file, *args, **kwargs):
        calls.append("potential")
        file.write("# potential routing test\n")

    def save_parameters(self, file, *args, **kwargs):
        calls.append("input")
        file.write("# input routing test\n")

    monkeypatch.setattr(Potential, "save_to_file", save_potential)
    monkeypatch.setattr(InputParameters, "save_to_file", save_parameters)
    yield
    assert sorted(calls) == ["input", "potential"]


@pytest.mark.parametrize("configured", [False, True])
def test_create_run_preserves_explicitly_disabled_output(
    tmp_path, monkeypatch, li_bulk, lightweight_serialization, configured,
):
    calculator = _calculator(tmp_path, li_bulk, output_file=False if configured else "default.out")
    captured = {}
    runner = object()

    def create_run(prepared, **kwargs):
        captured["output_file"] = prepared.output_file
        prepared.close()
        return runner

    monkeypatch.setattr(PreparedCalculation, "create_run", create_run)

    options = {} if configured else {"output_file": False}
    assert calculator.create_run(**options) is runner

    assert captured["output_file"] is None
    assert not (tmp_path / "default.out").exists()


def test_relative_input_parameter_file_is_resolved_against_work_directory(tmp_path, li_bulk):
    source = _calculator(tmp_path, li_bulk)
    defaults = source.input_parameters
    original_potfil = defaults.CONTROL.POTFIL.result
    parameters, input_name, potential_name, output_name = source.save_input(
        input_file="source.inp",
        potential_file="source.pot",
        output_file=False,
    )

    assert parameters is not defaults
    assert defaults.CONTROL.POTFIL.result == original_potfil
    assert Path(input_name) == tmp_path / "source.inp" and Path(input_name).is_file()
    assert Path(potential_name) == tmp_path / "source.pot" and Path(potential_name).is_file()
    assert output_name is None
    assert not (tmp_path / "default.out").exists()

    calculator = SPRKKR(
        directory=tmp_path,
        potential=False,
        output_file=False,
        empty_spheres=False,
        mpi=False,
    )
    parameters, reused_input, reused_potential, output = calculator.save_input(
        input_parameters="source.inp",
        potential=False,
        output_file=False,
    )

    assert Path(reused_input) == tmp_path / "source.inp"
    assert Path(reused_potential) == tmp_path / parameters.CONTROL.POTFIL.result
    assert Path(reused_potential).is_file()
    assert output is None


def test_save_input_rejects_temporary_work_directory(tmp_path, li_bulk):
    calculator = _calculator(tmp_path, li_bulk)

    with pytest.raises(ValueError, match="persistent working directory"):
        calculator.save_input(directory=False)


def test_return_files_requires_persistent_potential_path(tmp_path, li_bulk):
    calculator = SPRKKR(atoms=li_bulk.copy(), directory=tmp_path, input_file=True,
                        potential_file=True, empty_spheres=False, mpi=False)

    with pytest.raises(ValueError, match="temporary POTFIL"):
        calculator.save_input(
            input_file=False,
            potential_file=False,
            output_file=False,
            return_files=True,
        )
