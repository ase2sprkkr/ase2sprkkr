from types import SimpleNamespace

from ._saved_records import save_snapshot

import pytest
from kkrunner import RunFileState, RunState, RunStore
from kkrunner.runs import FailurePhase
from kkrunner.files import FileEntry, FileManifest, OutputFiles
from kkrunner.files.availability import capture_local_manifest
from kkrunner.runs.manager import RunManager
from kkrunner.runs.records import RunRecord

import ase2sprkkr.outputs.project_results as project_output
from ase2sprkkr.outputs.project_results import UnrecoverableProjectResultError, attach_project_run


def _record(tmp_path, files=FileManifest(), task="DOS"):
    manager = RunManager(RunStore(tmp_path / "runs"))
    record = manager.store.save(RunRecord.new(
        directory=tmp_path, files=files, metadata={"ase2sprkkr": {"task": task}},
        processing_required=True,
    ))
    return manager, record


@pytest.mark.parametrize("invalid_task", [True, False])
def test_processor_reconstruction_failure(tmp_path, monkeypatch, invalid_task):
    manager, record = _record(tmp_path, task="NO_SUCH_TASK" if invalid_task else "DOS")
    record = save_snapshot(record, state=RunState.FINISHED, file_state=RunFileState.POSTPROCESSING,
                           return_code=0, files=capture_local_manifest(record.files))
    error = RuntimeError("reader constructor failed")

    class BrokenReader:
        def __init__(self, *_args, **_kwargs):
            assert manager.store.get(record.id).file_state == RunFileState.POSTPROCESSING
            raise error

    if not invalid_task:
        monkeypatch.setattr(project_output.reader_registry, "class_for_task", lambda _: BrokenReader)
    with pytest.raises(UnrecoverableProjectResultError if invalid_task else RuntimeError) as exc:
        project_output.retry_project_postprocessing(manager, record)
    current = manager.store.get(record.id)
    if invalid_task:
        assert current.file_state == RunFileState.POSTPROCESSING
        assert current.failure_phase is None and current.finished_at is None
    else:
        assert exc.value is error
        assert current.file_state == RunFileState.FAILED
        assert current.file_failure_phase == FailurePhase.POSTPROCESSING
        assert current.file_message == str(error)
        assert current.message is None and current.finished_at is not None


def test_failed_download_recovery(tmp_path, monkeypatch):
    output = tmp_path / "run.out"
    output.write_bytes(b"partial output")
    files = FileManifest(outputs=OutputFiles(
        declarations=None, members=(FileEntry(output, availability_state="failed",
                                             availability_message="connection dropped"),), stdout_index=0))
    manager, record = _record(tmp_path, files)
    record = save_snapshot(record, state=RunState.FINISHED, file_state=RunFileState.WAITING,
                           execution=record.execution.submitted("existing-backend-id"))

    def fail_attach(*args, **kwargs):
        raise OSError("temporary ssh failure")

    with monkeypatch.context() as patch:
        patch.setattr(project_output, "_result_processor_for_record", lambda _: lambda outcome: outcome)
        patch.setattr(manager, "attach", fail_attach)
        with pytest.raises(OSError, match="temporary ssh failure"):
            attach_project_run(manager, record)
        current = manager.store.get(record.id)
        assert current.file_state == RunFileState.WAITING and current.finished_at is None
    record = save_snapshot(record, state=RunState.FINISHED, file_state=RunFileState.FINALIZING)
    with pytest.raises(project_output.ProjectResultUnavailableError, match="use finish_project_files"):
        attach_project_run(manager, record.id)
    failed = save_snapshot(
        record,
        state=RunState.FINISHED, file_state=RunFileState.FAILED,
        return_code=0,
        file_failure_phase=FailurePhase.DOWNLOAD,
        file_message="connection dropped",
    )
    def broken_reader(*args):
        raise RuntimeError("Reader constructor is broken")
    monkeypatch.setattr(project_output, "_result_processor_for_record", broken_reader)
    with pytest.raises(RuntimeError, match="Reader constructor is broken"):
        project_output.finish_project_files(manager, failed.id)
    current = manager.store.get(failed.id)
    assert current.file_state == RunFileState.FAILED
    assert current.file_failure_phase == FailurePhase.DOWNLOAD
    assert current.files == failed.files

    monkeypatch.setattr(project_output, "_result_processor_for_record", lambda *_: lambda result: result)
    def unexpected_attach(*args, **kwargs):
        pytest.fail("Published files must not create a Job")

    monkeypatch.setattr(manager, "attach", unexpected_attach)
    with pytest.raises(project_output.ProjectResultUnavailableError, match="finish_project_files"):
        attach_project_run(manager, record.id)
    # This layer delegates transfer recovery to KKRunner. A local fixture
    # cannot represent a real failed remote transfer without its download plan.
    def collect(run):
        assert run.id == failed.id and run.file_state == RunFileState.FAILED
        captured = capture_local_manifest(FileManifest.from_declarations(
            directory=tmp_path, output_file=output))
        return save_snapshot(run, files=captured, file_state=RunFileState.READY,
                             file_failure_phase=None, file_message=None, finished_at=None)

    monkeypatch.setattr(manager, "collect_files", collect)
    result = project_output.finish_project_files(manager, record.id)
    saved = manager.store.get(record.id)
    assert saved.file_state == RunFileState.POSTPROCESSED
    assert saved.execution.backend_id == "existing-backend-id"
    assert saved.finished_at is not None
    assert result.return_code == 0
    assert output.read_bytes() == b"partial output"


def _processing_record(tmp_path, ready):
    output = tmp_path / "run.out"
    source = tmp_path / "run.inp"
    output.write_text("saved data")
    source.write_text("original input")
    manager, record = _record(tmp_path, FileManifest.from_declarations(directory=tmp_path, input_file=source, output_file=output))
    record = save_snapshot(
        record, state=RunState.FINISHED, file_state=RunFileState.POSTPROCESSING,
        return_code=0, files=capture_local_manifest(record.files),
        execution=record.execution.submitted("job-existing"),
    )
    failed = save_snapshot(
        record, state=RunState.FINISHED, file_state=RunFileState.READY if ready else RunFileState.FAILED,
        return_code=0, file_failure_phase=None if ready else FailurePhase.POSTPROCESSING,
    )
    return manager, failed, output, source


@pytest.mark.parametrize("kind, stale, ready", [
    ("task-result", False, False), ("task-result", True, True),
    ("changed-output", False, False), ("tuple", False, False),
])
def test_project_retry_publishes_result(tmp_path, monkeypatch, kind, stale, ready):
    from ase2sprkkr.outputs.task_result import TaskResult

    manager, failed, output, source = _processing_record(tmp_path, ready)
    if stale:
        source.write_text("replacement")

    def broken_reader(*args):
        raise RuntimeError("broken reader")

    if kind == "task-result" and not ready:
        with monkeypatch.context() as patch:
            patch.setattr(project_output, "_result_processor_for_record", broken_reader)
            with pytest.raises(RuntimeError, match="broken reader"):
                project_output.retry_project_postprocessing(manager, failed.id)
            assert manager.store.get(failed.id).file_state == RunFileState.FAILED

    parsed = ("immutable", "tuple") if kind == "tuple" else TaskResult(
        None, None, output.parent, output_file=output, task_name="DOS")

    reads = []

    def read(filename, **options):
        assert options["file_manifest"] == failed.files
        assert options["input_file"] == (None if stale else str(source))
        reads.append(str(filename))
        if kind == "changed-output":
            output.write_text("replacement output")
        return parsed if len(reads) == 1 else TaskResult(
            None, None, output.parent, output_file=filename, task_name="DOS")

    if kind == "tuple":
        monkeypatch.setattr(project_output, "_result_processor_for_record",
                            lambda *_: lambda outcome: parsed)
    else:
        readers = []
        def reader_factory(record, input_file, **kwargs):
            current = manager.store.get(record.id)
            assert current.file_state == (RunFileState.POSTPROCESSING if not readers else RunFileState.POSTPROCESSED)
            assert input_file == (None if stale else str(source))
            readers.append(input_file)
            return SimpleNamespace(read_from_file=read)
        monkeypatch.setattr(project_output, "_reader_for_record", reader_factory)
        # Reconstructing the processor must not read the input until processing owns the run.
        project_output._result_processor_for_record(failed)
        assert not readers
    if kind == "changed-output":
        with pytest.raises(RuntimeError, match="files changed during postprocessing"):
            project_output.retry_project_postprocessing(manager, failed.id)
        current = manager.store.get(failed.id)
        assert current.file_state == RunFileState.FAILED
        assert current.file_failure_phase == FailurePhase.POSTPROCESSING
        return
    result = project_output.retry_project_postprocessing(manager, failed.id)
    assert result is parsed
    current = manager.store.get(failed.id)
    assert current.state == RunState.FINISHED
    assert current.file_state == RunFileState.POSTPROCESSED
    if kind == "task-result":
        assert result.run_record == current
        assert result.file_manifest is None
        assert result.files["output"].is_current()
        inspected = project_output.load_project_result(manager, failed.id)
        assert inspected.run_record == result.run_record
        assert reads == [str(output)] * 2 and readers == [None if stale else str(source)] * 2
        if not stale:
            output.write_text("overwritten")
            with pytest.raises(project_output.ProjectResultUnavailableError, match="overwritten"):
                project_output.load_project_result(manager, failed.id)
