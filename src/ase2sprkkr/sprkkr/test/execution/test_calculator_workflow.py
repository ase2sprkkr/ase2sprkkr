from pathlib import Path
from shutil import copyfile

import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.calculator import CalculationFailed, PropertyNotImplementedError
from kkrunner.runs import RunState

from ase2sprkkr.outputs.task_result import TaskResult
from ase2sprkkr.outputs.readers.scf import ScfResult
from ase2sprkkr.sprkkr.calculator import SPRKKR


class _Runner:

    def __init__(self, result=None):
        self.result = result
        self.ran = False
        self.state = RunState.FINISHED

    def run(self):
        self.ran = True
        return self.result


@pytest.fixture
def scf_result(tmp_path):
    package = Path(__file__).resolve().parents[3]
    output = tmp_path / "scf.out"
    copyfile(package / "outputs/examples/scf.out", output)
    potential = tmp_path / "CoPt_mag001-bas.pot_new"
    copyfile(package / "potentials/examples/FePt.pot", potential)
    result = TaskResult.from_file(output)
    assert result.potential_filename == str(potential)
    assert isinstance(result, ScfResult)
    assert len(result.iterations) > 0
    return result


def test_calculate_runs_and_updates_state(monkeypatch, scf_result):
    calculator = SPRKKR(atoms=bulk("Al"), mpi=False, empty_spheres=False)
    original = calculator.potential
    for kwargs, expected_potential in (({"atoms": Atoms()}, original),
                                       ({"potential": False}, original),
                                       ({}, scf_result.potential)):
        runner = _Runner(scf_result)
        callback_state = []
        monkeypatch.setattr(calculator, "create_run", lambda **kw: runner)
        returned = calculator.calculate(
            callback=lambda out: callback_state.append((out, calculator.results["energy"], calculator.potential)),
            **kwargs,
        )
        assert returned is scf_result and runner.ran
        assert calculator.results["energy"] == scf_result.energy
        assert calculator.potential is expected_potential
        assert callback_state == [(scf_result, scf_result.energy, expected_potential)]


@pytest.mark.parametrize("task", ["SCF", "DOS"])
def test_calculate_without_completed_scf_iteration_has_no_energy(tmp_path, monkeypatch, task):
    calculator = SPRKKR(atoms=bulk("Al"), mpi=False, empty_spheres=False)
    result_class = ScfResult if task == "SCF" else TaskResult
    result = result_class(None, None, tmp_path, task_name=task)
    runner = _Runner(result)
    monkeypatch.setattr(calculator, "create_run", lambda **kwargs: runner)
    with pytest.raises(PropertyNotImplementedError, match="energy"):
        calculator.get_property("energy")
    assert runner.ran and "energy" not in calculator.results
    if task == "DOS":
        with pytest.raises(PropertyNotImplementedError, match="forces"):
            calculator.get_property("forces")


def test_calculate_reports_failed_process_without_updating_state(tmp_path):
    executable = tmp_path / 'kkrscf'
    executable.write_text('#!/bin/sh\nprintf "deliberate failure\\n" >&2\nexit 7\n')
    executable.chmod(0o755)
    calculator = SPRKKR(
        atoms=bulk('Al'), directory=tmp_path, mpi=False,
        empty_spheres=False, executable_dir=tmp_path, executable_suffix='',
    )
    calculator.results['energy'] = 1.25
    potential = calculator.potential
    callbacks = []

    with pytest.raises(CalculationFailed, match=r'failed.*return code 7'):
        calculator.calculate(callback=callbacks.append)

    assert calculator.results['energy'] == 1.25
    assert calculator.potential is potential
    assert callbacks == []
    assert 'deliberate failure' in next(tmp_path.glob('*.err')).read_text()
