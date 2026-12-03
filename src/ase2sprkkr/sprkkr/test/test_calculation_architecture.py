from pathlib import Path

from ase.build import bulk
import pytest

from ...input_parameters.input_parameters import InputParameters
from ...input_parameters.task_definition import TaskDefinition
from ...potentials.potentials import Potential
from .. import _preparation as preparation
from ..calculator import SPRKKR
from ..profile import SPRKKRProfile


@pytest.fixture(scope="module")
def fe_bulk():
    # Construct the same lattice once; each calculator receives its own copy.
    return bulk("Fe")


def _calculator(atoms, **kwargs):
    return SPRKKR(atoms=atoms.copy(), profile=SPRKKRProfile(mpi=False),
                  empty_spheres=False, **kwargs)


@pytest.mark.parametrize("explicit_task", (False, True))
def test_preparation_snapshots_parameters_and_effective_task(tmp_path, fe_bulk, explicit_task):
    calculator = _calculator(fe_bulk, directory=tmp_path)
    defaults = calculator.input_parameters
    parameters = defaults
    kwargs = {}
    if explicit_task:
        parameters = InputParameters.create("ARPES")
        parameters.change_task("SPLEED")
        kwargs["input_parameters"] = parameters
    original_potfil = parameters.CONTROL.POTFIL.result
    prepared = calculator.prepare(output_file=False, allow_temporary_files=True, **kwargs)
    try:
        snapshot = prepared.input_parameters
        assert snapshot is not parameters
        assert snapshot.CONTROL.POTFIL.result
        assert parameters.CONTROL.POTFIL.result == original_potfil
        task = "SPLEED" if explicit_task else "SCF"
        assert snapshot.requested_task_name == snapshot.task_name == snapshot.task_definition.name == task
        original_ne = snapshot.ENERGY.NE()
        parameters.ENERGY.NE = original_ne + 1
        assert snapshot.ENERGY.NE() == original_ne
        runner = prepared.create_run(result_context=calculator, profile=calculator.profile)
        assert runner.spec.directory == str(tmp_path)
        assert runner.spec.files.input_path == prepared.input_file.name
        assert runner.spec.argv == (snapshot.task_definition.executable,)
        runner.close()
        assert not prepared.closed and not prepared.input_file.closed
    finally:
        prepared.close()


@pytest.mark.parametrize("temporary", (False, True))
def test_failed_preparation_preserves_primary_error_and_cleans_files(
    monkeypatch, tmp_path, fe_bulk, temporary,
):
    calculator = _calculator(fe_bulk, directory=tmp_path)
    opened = []
    real_open_file = preparation.open_file

    def tracked_open_file(*args, **kwargs):
        file = real_open_file(*args, **kwargs)
        opened.append(file)
        return file

    def fail_save(self, file, atoms=None, **kwargs):
        raise RuntimeError("potential serialization failed")

    monkeypatch.setattr(preparation, "open_file", tracked_open_file)
    monkeypatch.setattr(Potential, "save_to_file", fail_save)
    if temporary:
        real_close = preparation.TemporaryNamedFile.close

        def fail_close(self):
            real_close(self)
            raise RuntimeError("cleanup failed")

        monkeypatch.setattr(preparation.TemporaryNamedFile, "close", fail_close)

    with pytest.raises(RuntimeError, match="potential serialization failed"):
        if temporary:
            calculator.prepare(directory=False, input_file=False, potential_file=False)
        else:
            calculator.save_input()

    assert len(opened) == 2
    assert all(file.closed for file in opened)
    if temporary:
        assert all(not Path(file.name).exists() for file in opened)
        assert not Path(opened[0].name).parent.exists()


def test_reader_file_not_found_is_not_relabelled_as_missing_executable(
    monkeypatch, tmp_path, fe_bulk
):
    calculator = _calculator(fe_bulk, directory=tmp_path)
    prepared = calculator.prepare(
        allow_temporary_files=True,
        output_file="run.out",
        empty_spheres=False,
    )

    def missing_reader(self, *args, **kwargs):
        raise FileNotFoundError("reader dependency missing")

    monkeypatch.setattr(TaskDefinition, "output_reader", missing_reader)

    with pytest.raises(FileNotFoundError, match="reader dependency missing"):
        prepared.create_run(
            result_context=calculator,
            profile=calculator.profile,
            )

    assert not prepared.closed and not prepared.input_file.closed and not prepared.output_file.closed
    prepared.close()
    assert prepared.input_file.closed and prepared.output_file.closed


@pytest.mark.parametrize("temporary, message", [
    ("directory", "persistent calculation directory"),
    ("stderr", "persistent stderr"),
    ("input", "persistent input and potential"),
])
def test_recoverable_run_requires_persistent_paths(tmp_path, fe_bulk, temporary, message):
    from kkrunner import RunManager
    from kkrunner.backends import SupervisedBackend
    from kkrunner.projects import ProjectRepository

    calculator = _calculator(fe_bulk, directory=tmp_path)
    plan = calculator.plan(directory=False if temporary == "directory" else tmp_path,
                           input_file=False if temporary == "input" else "case.inp",
                           potential_file="case.pot", output_file="case.out")
    directory = Path(plan.directory)
    if temporary == "input":
        options = {"backend": SupervisedBackend}
    else:
        projects = ProjectRepository(tmp_path / "projects")
        options = {"project": projects.create("Persistent"),
                   "execution_manager": RunManager(project_repository=projects)}
        if temporary == "stderr":
            options["error_file"] = False
    try:
        with pytest.raises(ValueError, match=message):
            plan.create_run(profile=calculator.profile, **options)
        assert not any(Path(path).exists() for path in plan.written_inputs)
    finally:
        plan.close()
    if temporary == "directory":
        assert not directory.exists()


def test_parsed_result_keeps_temporary_workspace_after_run_close(monkeypatch, fe_bulk):
    import sys
    from types import SimpleNamespace
    from kkrunner import ExecutionSpec, RunFileState
    from ...outputs.task_result import TaskResult

    def execution(self, executable, input_file, output_file, directory, **kwargs):
        return ExecutionSpec.from_declarations(
            (sys.executable, "-c", "print('result')"),
            directory=directory, input_file=input_file, output_file=output_file,
            error_file=kwargs["error_file"], input_files=kwargs["input_files"],
        )

    def reader(self, *, input_parameters, calculator, directory, **kwargs):
        return SimpleNamespace(read_from_file=lambda output, error, **kw: TaskResult(
            input_parameters, calculator, directory, output_file=output,
            input_file=kw["input_file"],
        ))

    monkeypatch.setattr(SPRKKRProfile, "create_execution", execution)
    monkeypatch.setattr(TaskDefinition, "output_reader", reader)
    calculator = SPRKKR(atoms=fe_bulk.copy(), mpi=False, empty_spheres=False)
    runner = calculator.create_run(directory=False)
    directory = Path(runner.spec.directory)
    try:
        result = runner.run()
        assert runner.record.file_state is RunFileState.POSTPROCESSED
        runner.close()
        assert Path(result.path_to("output")).read_text().strip() == "result"
        result.close()
        assert not directory.exists()
    finally:
        if directory.exists():
            import shutil
            shutil.rmtree(directory)
