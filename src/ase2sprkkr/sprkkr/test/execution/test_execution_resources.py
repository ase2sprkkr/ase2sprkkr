"""Prepared SPR-KKR resources remain application-owned until preprocessing."""

import sys
from contextlib import ExitStack
from types import SimpleNamespace

import pytest

from kkrunner import ExecutionOutcome, MemoryRunStore, RunManager, RunState
from kkrunner.backends.contracts import SubmissionNotStarted
from kkrunner.runs import Run

from ase2sprkkr import InputParameters
from ase2sprkkr.input_parameters.task_definition import TaskDefinition
from ase2sprkkr.outputs.task_result import TaskResult
from ase2sprkkr.sprkkr import calculation as calculation_module
from ase2sprkkr.sprkkr.calculation import PreparedCalculation
from ase2sprkkr.sprkkr.profile import SPRKKRProfile


@pytest.fixture
def prepared(tmp_path, monkeypatch, request):
    task = getattr(request, "param", "DOS")
    parameters = InputParameters.create(task)
    if task == "ARPES":
        parameters.change_task("SPLEED")
    parameters.CONTROL.DATASET = "sample"
    parameters.CONTROL.POTFIL = "sample.pot"
    monkeypatch.setattr(InputParameters, "file_declarations",
                        lambda self, directory, *kinds: dict.fromkeys(kinds, ()))
    def read_result(output, error, **options):
        result = TaskResult(parameters, None, tmp_path, output_file=output,
                            input_file=options.get("input_file"))
        result.return_code = options.get("return_code")
        result.file_manifest = options["file_manifest"]
        assert result.file_manifest.outputs.captured_at is not None
        return result

    monkeypatch.setattr(
        TaskDefinition, "output_reader",
        lambda self, **kwargs: SimpleNamespace(read_from_file=read_result),
    )
    monkeypatch.setattr(calculation_module, "resolve_task_executable", lambda *_: sys.executable)
    input_path = tmp_path / "run.inp"
    input_path.write_text("print('ok')\n")
    with ExitStack() as stack:
        input_file = stack.enter_context(input_path.open("rb"))
        output_file = stack.enter_context((tmp_path / "run.out").open("w+b"))
        calculation = PreparedCalculation(
            parameters, input_file, None, output_file, str(tmp_path),
            0, stack.pop_all(), None,
        )
        try:
            yield calculation
        finally:
            calculation.close()


def _create_run(prepared, *, callback=None, execution_manager=None, **kwargs):
    return prepared.create_run(
        result_context=None,
        profile=SPRKKRProfile(mpi=False),
        callback=callback,
        execution_manager=execution_manager,
        **kwargs,
    )


def test_files_are_closed_when_submission_fails_before_start(prepared, monkeypatch):
    runner = _create_run(prepared)
    assert not prepared.closed

    def fail_submission(*args, **kwargs):
        raise SubmissionNotStarted("staging failed")

    monkeypatch.setattr(runner, "_send_submission", fail_submission)
    with pytest.raises(SubmissionNotStarted, match="staging failed"):
        runner.run()
    assert runner.state is RunState.FAILED
    assert prepared.closed
    assert prepared.input_file.closed
    assert prepared.output_file.closed


@pytest.mark.parametrize("prepared, tracking", [("DOS", None), ("DOS", "memory"),
    ("DOS", "project"), ("ARPES", "project"), ("BSFEK", "project")], indirect=["prepared"])
def test_completion_releases_resources_and_attaches_provenance(tmp_path, prepared, tracking, monkeypatch):
    prepared.input_file.close()
    prepared.input_file = prepared._file_resources.enter_context((tmp_path / "run.inp").open("w+"))
    prepared.input_file.write("print('buffered')\n")
    completed = []
    manager = RunManager(MemoryRunStore()) if tracking == "memory" else None
    if tracking == "project":
        from kkrunner.projects import ProjectRepository

        repository = ProjectRepository(tmp_path / "projects")
        manager = RunManager(project_repository=repository)
        project = repository.create("Calculation project")
        profile = SPRKKRProfile(name="cluster" if prepared.input_parameters.task_name == "DOS" else None, mpi=False)
        with pytest.raises(ValueError, match="reserved"):
            prepared.create_run(profile=profile, project=project, execution_manager=manager,
                                metadata={"ase2sprkkr": {}})
        runner = prepared.create_run(profile=profile, project=project, execution_manager=manager,
                                     callback=completed.append, metadata={"guy4ase": {"profile_name": "cluster"}})
    else:
        runner = _create_run(prepared, callback=completed.append, execution_manager=manager)
    if not tracking:
        assert runner.manager is None
        assert runner.record.store is None
    finalized = runner.callback
    delivered = []

    def complete(record, result):
        delivered.append(record)
        with monkeypatch.context() as patch:
            patch.setattr(Run, "record", property(lambda _: pytest.fail("Use delivered record")))
            finalized(record, result)

    runner.callback = complete
    assert (tmp_path / "run.inp").read_text() == ""
    result = runner.run()
    assert (tmp_path / "run.out").read_text().strip() == "buffered"
    assert completed == [result]
    assert runner.state is RunState.FINISHED
    assert prepared.closed
    assert prepared.input_file.closed
    assert prepared.output_file.closed
    if tracking:
        assert result.run_record is delivered[0]
        assert result.run_record == manager.store.get(runner.id)
        assert result.run_record.store is manager.store
        if tracking == "project":
            record = result.run_record
            assert record.project_id == project.id
            task = prepared.input_parameters.task_name
            assert record.metadata["ase2sprkkr"] == {
                "task": task, "input_definition": prepared.input_parameters.definition_name,
                "dataset": "sample", "profile": profile.name,
            }
            assert record.metadata["guy4ase"] == {"profile_name": "cluster"}
    else:
        assert result.file_manifest is runner.record.files
        assert runner.record.store is None


@pytest.mark.parametrize("role", ["input_file", "output_file"])
def test_rejected_prepared_run_does_not_flush_owned_by_caller(tmp_path, prepared, role):
    from kkrunner.files import FileManifest
    from kkrunner.runs import DuplicateSubmissionError

    getattr(prepared, role).close()
    outside = tmp_path / "outside"
    outside.mkdir()
    path = outside / ("run.inp" if role == "input_file" else "run.out")
    path.write_text("original")
    stream = prepared._file_resources.enter_context(path.open("r+"))
    setattr(prepared, role, stream)
    stream.write("buffered")
    manager = RunManager(MemoryRunStore())
    try:
        with manager.preprocessing_reservation(
            FileManifest.from_declarations(directory=tmp_path, input_file=path)
        ):
            runner = prepared.create_run(
                profile=SPRKKRProfile(mpi=False), execution_manager=manager,
            )
            with pytest.raises(DuplicateSubmissionError):
                runner.run()
            runner.close()
            assert not stream.closed
            assert not prepared.closed
            assert path.read_text() == "original"
    finally:
        prepared.close()


@pytest.mark.parametrize("tracked", [False, True])
def test_raw_cancelled_outcome_reaches_application_callback_without_provenance(prepared, tracked):
    completed = []
    manager = RunManager(MemoryRunStore()) if tracked else None
    runner = _create_run(prepared, callback=completed.append, execution_manager=manager)
    outcome = ExecutionOutcome(state=RunState.CANCELLED)
    try:
        # Model the raw terminal result delivered by the execution subsystem.
        runner.callback(runner.record, outcome)
        assert completed == [outcome]
        assert not hasattr(outcome, "run_record")
        assert not hasattr(outcome, "file_manifest")
    finally:
        runner.close()
