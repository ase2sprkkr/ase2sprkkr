from pathlib import Path
from io import BytesIO
from dataclasses import replace

import pytest
from kkrunner import RunFileState, RunState, RunStore
from kkrunner.files import FileManifest, FileMapping, FileState
from kkrunner.runs.manager import RunManager
from kkrunner.runs.records import RunRecord
from kkrunner.files.availability import capture_local_manifest
from ._saved_records import save_snapshot
from kkrunner.targets import SshTarget
from kkrunner.files.transfer import send_archive

from ase2sprkkr.outputs import project_results
from ase2sprkkr.outputs.task_result import TaskResult
from ase2sprkkr.outputs.project_results import ProjectResultUnavailableError, load_project_result


class _HistoryAccess:
    """Loopback only the SSH byte stream; run real transfer and publication."""

    def __init__(self, remote):
        self.remote = remote
        self.fetch_calls = []
        self.restored_output = "original output"

    def call_stream(self, operation, directory, compression, *,
                          files, allow_member_errors, stream_to):
        assert Path(directory) == self.remote
        self.fetch_calls.append(tuple(files.items()))
        (self.remote / "run.out").write_text(self.restored_output)
        with BytesIO() as stream:
            send_archive(directory, compression, files=files,
                         allow_member_errors=allow_member_errors, stream=stream)
            stream.seek(0)
            return stream_to(stream=stream)


def _spec(tmp_path):
    input_file = tmp_path / 'run.inp'
    output_file = tmp_path / 'run.out'
    input_file.write_text('input')
    return FileManifest.from_declarations(directory=tmp_path, input_file=input_file, output_file=output_file)


def _terminal_run(tmp_path, monkeypatch, *, state=RunState.FINISHED, return_code=0, task='DOS'):
    store = RunStore(tmp_path / 'runs')
    manager = RunManager(store)
    remote = tmp_path / "remote"
    remote.mkdir()
    executor = _HistoryAccess(remote)
    monkeypatch.setattr(SshTarget, "call_stream",
                        lambda self, *args, **kwargs: executor.call_stream(*args, **kwargs))
    spec = _spec(tmp_path)
    output_file = tmp_path / 'run.out'
    output_file.write_text('original output')
    captured = capture_local_manifest(spec)
    files = replace(
        captured, mapping=FileMapping(str(tmp_path), str(remote)),
        input_members=tuple(replace(entry, remote_path=str(remote / Path(entry.local_path).name))
                            for entry in captured.inputs),
        outputs=replace(captured.outputs, members=tuple(
            replace(entry, remote_path=str(remote / Path(entry.local_path).name))
            for entry in captured.outputs.members)),
    )
    record = RunRecord.new(
        directory=tmp_path, target=SshTarget("cluster", compression=None), remote_directory=str(remote),
        files=files, metadata={'ase2sprkkr': {'task': str(task).upper()}}, processing_required=True,
    )
    record = manager.store.save(record)
    record = save_snapshot(
        record, state=state, file_state=RunFileState.POSTPROCESSED,
        execution=record.execution.submitted('job-1'), return_code=return_code,
        files=files,
    )
    return (manager, executor, record)


def _patch_reader(monkeypatch, parsed):

    class Reader:
        input_parameters = object()

        def read_from_file(self, output, **kwargs):
            parsed.append((output, kwargs))
            result = TaskResult(None, None, Path(output).parent, output_file=output, task_name='DOS')
            result.return_code = kwargs['return_code']
            return result
    monkeypatch.setattr(project_results, '_reader_for_record', lambda record, input_file, **kwargs: Reader())


@pytest.mark.parametrize("mode", ["restore", "changed", "failed"])
def test_history_listing_and_restoration(tmp_path, monkeypatch, mode):
    failed = mode == "failed"
    manager, executor, record = _terminal_run(
        tmp_path, monkeypatch, state=RunState.FAILED if failed else RunState.FINISHED,
        return_code=None if failed else 0)
    parsed = []
    _patch_reader(monkeypatch, parsed)
    if failed:
        result = load_project_result(manager, record.id)
        assert parsed[0][1]["return_code"] is None
        assert result.return_code is None and result.run_record.state == RunState.FAILED
        assert not executor.fetch_calls
        return
    output_path = tmp_path / 'run.out'
    output_path.unlink()
    records = manager.store.runs()
    assert records[0].id == record.id
    assert executor.fetch_calls == []
    assert not output_path.exists()
    with pytest.raises(ProjectResultUnavailableError, match='unavailable'):
        load_project_result(manager, record.id)
    assert executor.fetch_calls == []
    assert not output_path.exists()
    if mode == "changed":
        executor.restored_output = "changed output with different contents"
        monkeypatch.setattr(project_results, "_reader_for_record",
                            lambda *args, **kwargs: pytest.fail("Unverified output must not be parsed"))
        with pytest.raises(ProjectResultUnavailableError, match="overwritten") as error:
            load_project_result(manager, record.id, restore_missing=True)
        assert error.value.record.files.outputs.stdout.availability_state == "failed"
        assert not output_path.exists()
        return
    result = TaskResult.from_run(record.id, manager)
    assert executor.fetch_calls == [(("run.out", ("run.out", record.files.outputs.stdout.version.digest)),)]
    assert output_path.read_text() == 'original output'
    assert parsed[0][0] == str(output_path)
    assert result.return_code == 0
    assert result.run_record.state == RunState.FINISHED
    assert result.run_record.files.outputs.state == FileState.CURRENT
    assert result.run_record.files.outputs.stdout.availability_state == "available"


@pytest.mark.parametrize("later_output", (False, True))
def test_uncaptured_history_is_not_synthesized(tmp_path, later_output):
    store = RunStore(tmp_path / 'runs')
    manager = RunManager(store)
    spec = _spec(tmp_path)
    record = RunRecord.new(directory=tmp_path, files=spec, metadata={'ase2sprkkr': {'task': str('DOS').upper()}}, processing_required=True)
    record = manager.store.save(record)
    record = save_snapshot(record, state=RunState.FINISHED,
                           file_state=RunFileState.DONE, return_code=0)
    if later_output:
        (tmp_path / "run.out").write_text("output from a later calculation")
    with pytest.raises(ProjectResultUnavailableError, match='unavailable'):
        load_project_result(manager, record.id)


