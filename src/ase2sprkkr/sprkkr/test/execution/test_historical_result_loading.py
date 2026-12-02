from pathlib import Path

import pytest
from kkrunner import ExecutionSpec, RunState, RunStore
from kkrunner.files import ArtifactAvailabilityState, FileManifest, FileState
from kkrunner.runs.manager import RunManager
from kkrunner.client.pool import ClientPool

from ase2sprkkr.outputs import project_results
from ase2sprkkr.outputs.task_result import TaskResult
from ase2sprkkr.outputs.project_results import ProjectResultUnavailableError, load_project_result


class _HistoryExecutor:
    supports_result_file_retrieval = True

    def acknowledge(self, run):
        return None

    def __init__(self):
        self.fetch_calls = []
        self.output_file = None
        self.restored_output = 'original output'

    def fetch_result_files(self, run, files, *, destinations=None):
        files = tuple(files)
        self.fetch_calls.append((run.id, files))
        if self.output_file is None or self.output_file not in files:
            return
        target = self.output_file if destinations is None else destinations[self.output_file]
        with open(target, 'w') as output:
            output.write(self.restored_output)


def _spec(tmp_path):
    input_file = tmp_path / 'run.inp'
    output_file = tmp_path / 'run.out'
    input_file.write_text('input')
    return ExecutionSpec(argv=(), directory=str(tmp_path), input_file=str(input_file), output_file=str(output_file), input_files=(str(input_file),), output_files=(str(output_file),))


def _manager(store, *, client_pool=None):
    return RunManager(store, client_pool=client_pool)


def _terminal_run(tmp_path, *, state=RunState.FINISHED, return_code=0, task='DOS'):
    store = RunStore(tmp_path / 'runs')
    client_pool = ClientPool()
    manager = _manager(store, client_pool=client_pool)
    executor = _HistoryExecutor()
    spec = _spec(tmp_path)
    output_file = tmp_path / 'run.out'
    output_file.write_text('original output')
    executor.output_file = str(output_file)
    record = manager.new_record(directory=tmp_path, files=FileManifest.from_spec(spec), metadata={'ase2sprkkr': {'task': str(task).upper()}}, processing_required=True)
    client_pool.get((record.execution.transport, record.execution.backend), lambda: executor)
    record = manager.store.save(record)
    record = manager.complete(record, state=state, execution=record.execution.submitted('job-1'), return_code=return_code, artifacts_available=True)
    return (manager, executor, record)


def _patch_reader(monkeypatch, parsed):

    class Reader:
        input_parameters = object()

        def read_from_file(self, output, error=None, **kwargs):
            parsed.append((output, kwargs))
            result = TaskResult(None, None, Path(output).parent, output_file=output, task_name='DOS')
            result.return_code = kwargs['return_code']
            return result
    monkeypatch.setattr(project_results, '_reader_for_record', lambda manager, record: Reader())


@pytest.mark.parametrize("entrypoint", ("loader", "from_run"))
def test_history_listing_is_lazy_but_loading_restores_missing_output(tmp_path, monkeypatch, entrypoint):
    manager, executor, record = _terminal_run(tmp_path)
    output_path = tmp_path / 'run.out'
    output_path.unlink()
    records = manager.store.runs()
    assert records[0].id == record.id
    assert executor.fetch_calls == []
    assert not output_path.exists()
    parsed = []
    _patch_reader(monkeypatch, parsed)
    with pytest.raises(ProjectResultUnavailableError, match='unavailable'):
        load_project_result(manager, record.id)
    assert executor.fetch_calls == []
    assert not output_path.exists()
    if entrypoint == "from_run":
        with pytest.raises(ProjectResultUnavailableError, match="unavailable"):
            TaskResult.from_run(record.id, manager, restore_missing=False)
        assert not executor.fetch_calls
        result = TaskResult.from_run(record.id, manager)
    else:
        result = load_project_result(manager, record.id, restore_missing=True)
    assert executor.fetch_calls == [(record.id, (str(output_path),))]
    assert output_path.read_text() == 'original output'
    assert parsed[0][0] == str(output_path)
    assert result.return_code == 0
    assert result.run_record.state == RunState.FINISHED
    assert result.run_record.files.state == FileState.CURRENT
    assert result.run_record.files.availability_state == ArtifactAvailabilityState.AVAILABLE

    # Both reconstruction entry points use the same reader and committed record.
    direct = TaskResult.from_run_record(result.run_record)
    assert direct.run_record == result.run_record
    assert [call[0] for call in parsed] == [str(output_path), str(output_path)]

    output_path.write_text("overwritten")
    with pytest.raises(ProjectResultUnavailableError, match="overwritten"):
        load_project_result(manager, record.id)
    assert len(parsed) == 2


def test_restored_changed_content_is_rejected_as_overwritten(tmp_path, monkeypatch):
    manager, executor, record = _terminal_run(tmp_path)
    path = tmp_path / 'run.out'
    path.unlink()
    executor.restored_output = 'changed output with different contents'

    def forbidden(*args, **kwargs):
        pytest.fail("overwritten historical output must not be parsed")

    monkeypatch.setattr(project_results, '_reader_for_record', forbidden)
    with pytest.raises(ProjectResultUnavailableError, match='overwritten') as error:
        load_project_result(manager, record.id, restore_missing=True)

    stored = manager.store.get(record.id)
    assert stored.state == RunState.FINISHED
    assert not path.exists()
    assert not list(tmp_path.glob('.run.out.*.tmp'))
    for restored in (error.value.record, stored):
        assert restored.files.state == FileState.MISSING
        assert restored.files.availability_state == ArtifactAvailabilityState.FAILED
        assert 'overwritten' in restored.files.availability_message


def test_finished_history_without_available_output_is_not_synthesized(tmp_path):
    store = RunStore(tmp_path / 'runs')
    manager = _manager(store)
    spec = _spec(tmp_path)
    record = manager.new_record(directory=tmp_path, files=FileManifest.from_spec(spec), metadata={'ase2sprkkr': {'task': str('DOS').upper()}}, processing_required=True)
    record = manager.store.save(record)
    record = manager.complete(record, state=RunState.FINISHED, return_code=0, artifacts_available=False)
    for later_output in (False, True):
        if later_output:
            (tmp_path / "run.out").write_text("output from a later calculation")
        with pytest.raises(ProjectResultUnavailableError, match="unavailable"):
            load_project_result(manager, record.id)


def test_failed_history_without_return_code_is_not_parsed_as_success(tmp_path, monkeypatch):
    manager, _, record = _terminal_run(tmp_path, state=RunState.FAILED, return_code=None)
    parsed = []
    _patch_reader(monkeypatch, parsed)
    result = load_project_result(manager, record.id)
    assert parsed[0][1]['return_code'] is None
    assert result.return_code is None
    assert result.run_record.state == RunState.FAILED
