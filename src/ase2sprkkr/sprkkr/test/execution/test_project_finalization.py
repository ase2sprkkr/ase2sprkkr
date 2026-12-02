from dataclasses import replace

import pytest
from kkrunner import RunState, RunStore
from kkrunner.runs import FailurePhase
from kkrunner.runs.manager import RunManager

import ase2sprkkr.outputs.project_results as project_output
from ase2sprkkr.outputs.project_results import UnrecoverableProjectResultError, attach_project_run


def _complete_owned_processing(manager, record, **kwargs):
    """Simulate the ownership claim made by KKRunner's processing lifecycle."""
    claimed = manager.store.update(
        record,
        lambda current: replace(current, processing_attempt="test-processing-attempt"),
    )
    return manager.complete(
        claimed, expected_processing_attempt=claimed.processing_attempt, **kwargs,
    )


@pytest.mark.parametrize("case", ["missing-task", "reader-error", "attach-error"])
def test_attach_failure_preserves_active_processing(tmp_path, monkeypatch, case):
    store = RunStore(tmp_path / "runs")
    manager = RunManager(store)
    task = "NO_SUCH_TASK" if case == "missing-task" else "DOS"
    record = manager.new_record(
        directory=tmp_path, metadata={"ase2sprkkr": {"task": task}}, processing_required=True,
    )
    record = manager.transition(record, state=RunState.POSTPROCESSING,
                                execution=record.execution.submitted("job-1"))
    error = RuntimeError("reader constructor failed")

    class BrokenReader:
        def __init__(self, *_args, **_kwargs):
            raise error

    def fail_attach(*_args, **_kwargs):
        raise OSError("temporary ssh failure")

    if case == "reader-error":
        monkeypatch.setattr(project_output.reader_registry, "class_for_task", lambda _task: BrokenReader)
        expected = RuntimeError
    elif case == "attach-error":
        monkeypatch.setattr(project_output, "_result_processor_for_record", lambda *_: lambda outcome: outcome)
        monkeypatch.setattr(manager, "attach", fail_attach)
        expected = OSError
    else:
        expected = UnrecoverableProjectResultError

    with pytest.raises(expected) as caught:
        attach_project_run(manager, record)
    if case == "reader-error":
        assert caught.value is error
    elif case == "attach-error":
        assert str(caught.value) == "temporary ssh failure"
    current = store.get(record.id)
    assert current.state == RunState.POSTPROCESSING
    assert current.failure_phase is None and current.message is None and current.finished_at is None


def test_attaching_failed_download_reopens_transfer_without_resubmitting(tmp_path, monkeypatch):
    manager = RunManager(RunStore(tmp_path / "runs"))
    from kkrunner.files import FileEntry, FileManifest

    from ase2sprkkr.outputs.project_results import attach_project_run

    output = tmp_path / "run.out"
    output.write_bytes(b"partial output")
    record = manager.new_record(
        directory=tmp_path,
        files=FileManifest(
            stdout=FileEntry(
                local_path=str(output), availability_state="failed", availability_message="connection dropped"
            )
        ),
        metadata={"ase2sprkkr": {"task": str("DOS").upper()}},
        processing_required=True,
    )
    record = manager.transition(
        record, state=RunState.DOWNLOADING, execution=record.execution.submitted("existing-backend-id")
    )
    manager.complete(
        record,
        state=RunState.FAILED,
        return_code=0,
        failure_phase=FailurePhase.DOWNLOAD,
        message="connection dropped",
        artifacts_available=False,
    )
    failed = manager.store.get(record.id)

    def broken_reader(*args):
        raise RuntimeError("Reader constructor is broken")

    monkeypatch.setattr(project_output, "_result_processor_for_record", broken_reader)
    with pytest.raises(RuntimeError, match="Reader constructor is broken"):
        attach_project_run(manager, failed.id)
    current = manager.store.get(failed.id)
    assert current.state == RunState.FAILED
    assert current.failure_phase == FailurePhase.DOWNLOAD and current.files == failed.files
    monkeypatch.setattr(project_output, "_result_processor_for_record", lambda *_: lambda result: result)
    attached = []

    def fake_attach(record, **kwargs):
        attached.append(record)
        return record

    monkeypatch.setattr(manager, "attach", fake_attach)
    resumed = attach_project_run(manager, record.id)
    assert resumed.state == RunState.DOWNLOADING
    assert resumed.execution.backend_id == "existing-backend-id"
    assert manager.store.get(record.id).finished_at is None
    assert output.read_bytes() == b"partial output"
    assert attached == [resumed]


@pytest.mark.parametrize("kind", ["task-result", "integer", "tuple"])
def test_project_retry_publishes_result(tmp_path, monkeypatch, kind):
    from kkrunner.files import FileEntry, FileManifest

    from ase2sprkkr.outputs import retry_project_postprocessing

    manager = RunManager(RunStore(tmp_path / "runs"))
    output = tmp_path / "run.out"
    output.write_text("saved data")
    record = manager.new_record(
        directory=tmp_path,
        files=FileManifest(stdout=FileEntry(local_path=str(output))),
        metadata={"ase2sprkkr": {"task": str("DOS").upper()}},
        processing_required=True,
    )
    record = manager.transition(
        record, state=RunState.POSTPROCESSING, execution=record.execution.submitted("job-existing")
    )
    failed = _complete_owned_processing(
        manager, record,
        state=RunState.FAILED,
        return_code=0,
        failure_phase=FailurePhase.POSTPROCESSING,
        artifacts_available=True,
    )
    def broken_reader(*args):
        raise RuntimeError("broken reader")

    monkeypatch.setattr(project_output, "_result_processor_for_record", broken_reader)
    with pytest.raises(RuntimeError, match="broken reader"):
        retry_project_postprocessing(manager, failed.id)
    assert manager.store.get(failed.id).state == RunState.FAILED

    from ase2sprkkr.outputs.task_result import TaskResult

    parsed = TaskResult(None, None, str(tmp_path)) if kind == "task-result" else (
        42 if kind == "integer" else ("immutable", "tuple")
    )
    monkeypatch.setattr(
        project_output, "_result_processor_for_record", lambda *_: lambda outcome: parsed
    )
    result = retry_project_postprocessing(manager, failed.id)
    assert result is parsed
    latest = manager.store.get(failed.id)
    assert latest.state == RunState.FINISHED
    if isinstance(result, TaskResult):
        assert result.run_record.id == failed.id
        assert result.run_record.state == RunState.FINISHED
