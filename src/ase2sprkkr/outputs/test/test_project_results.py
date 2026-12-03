from dataclasses import replace
from functools import cache
from types import SimpleNamespace
import pytest
from ase2sprkkr.common.module_registry import RegistryEntryNotFound
from kkrunner.files import FileManifest
from kkrunner.files.versions import current_input_file
from kkrunner.files.availability import capture_local_manifest
from kkrunner.runs.base import ExecutionOutcome
from kkrunner.runs import RunRecord
from kkrunner import RunFileState, RunState
from ase2sprkkr.input_parameters.input_parameters import InputParameters
from ase2sprkkr.outputs.project_results import ProjectResultUnavailableError, attach_project_run, _reader_for_record
from ase2sprkkr.outputs.readers.bsf import BsfOutputReader
from ase2sprkkr.outputs.readers.dos import DosOutputReader

class _Store:

    def __init__(self, record):
        self.record = record

    def get(self, run_id):
        assert run_id == self.record.id
        return self.record

class _Manager:

    def __init__(self, record):
        self.store = _Store(record)

    def attach(self, record, *, process_result, callback=None, output_listener=None):
        return SimpleNamespace(record=record, process_result=process_result, callback=callback)

def _record(tmp_path, task, *, input_definition=None, input_file=None):
    files = FileManifest() if input_file is None else capture_local_manifest(
        FileManifest.from_declarations(directory=tmp_path, input_file=input_file))
    metadata = {'ase2sprkkr': {'task': str(task).upper()}}
    if input_definition is not None:
        metadata['ase2sprkkr']['input_definition'] = str(input_definition).upper()
    record = RunRecord.new(directory=tmp_path, files=files, metadata=metadata,
                           processing_required=True)
    return replace(record, state=RunState.RUNNING, file_state=RunFileState.WAITING,
                   execution=record.execution.submitted('1'))

@cache
def _input_text(task):
    parameters = InputParameters.create(task)
    parameters.CONTROL.POTFIL = 'Fe.pot'
    if task == 'BSFEK':
        parameters.TASK.KPATH = 3
    return parameters.to_string(validate=True)

def _input_file(tmp_path, task):
    path = tmp_path / 'run.inp'
    path.write_text(_input_text(task))
    return path

@pytest.mark.parametrize("task, schema, reader_type, source", [
    ("BSFEK", "BSF", BsfOutputReader, "current"),
    ("DOS", "DOS", DosOutputReader, "current"),
    ("BSFEK", "BSF", BsfOutputReader, "absent"),
    ("DOS", "DOS", DosOutputReader, "unrecorded"),
    ("DOS", "DOS", DosOutputReader, "overwritten"),
])
def test_project_reader_uses_persisted_task_and_current_recorded_input(tmp_path, task, schema, reader_type, source):
    input_file = _input_file(tmp_path, task) if source != "absent" else None
    record = _record(tmp_path, task, input_definition=schema.lower(), input_file=input_file)
    if source == "overwritten":
        input_file.write_text("replacement input")
    elif source == "unrecorded":
        record = replace(record, files=replace(record.files, input_members=()))
    reader = _reader_for_record(record, current_input_file(record.files))
    assert isinstance(reader, reader_type)
    assert reader.task_name == task
    parameters = reader.input_parameters
    if source == "current":
        assert (parameters.definition_name, parameters.requested_task_name, parameters.task_name) == (schema, task, task)
    else:
        assert parameters is None


@pytest.mark.parametrize(("task", "schema", "message"), [
    ("UNKNOWN_TASK", "dos", "unknown persisted task 'UNKNOWN_TASK'"),
    ("DOS", "UNKNOWN_SCHEMA", "unknown persisted input definition 'UNKNOWN_SCHEMA'"),
    ("SCF", "dos", "persisted task does not match historical input"),
])
def test_project_attach_rejects_incompatible_metadata(tmp_path, task, schema, message):
    input_file = _input_file(tmp_path, "DOS")
    record = _record(tmp_path, task, input_definition=schema, input_file=input_file)
    with pytest.raises(ProjectResultUnavailableError, match=message):
        attached = attach_project_run(_Manager(record), record.id)
        attached.process_result(ExecutionOutcome(files=record.files, input_file=str(input_file),
                                                  state=RunState.FINISHED))


@pytest.mark.parametrize("error", (KeyError, RegistryEntryNotFound))
def test_project_attach_only_translates_missing_task_entries(monkeypatch, tmp_path, error):
    class BrokenRegistry:
        def __getitem__(self, name):
            raise error(f"broken task definition for {name}")

    monkeypatch.setattr(InputParameters, "task_registry", BrokenRegistry())
    record = _record(tmp_path, "DOS", input_definition="dos")
    expected = ProjectResultUnavailableError if error is RegistryEntryNotFound else KeyError
    with pytest.raises(expected):
        attach_project_run(_Manager(record), record.id)


@pytest.mark.parametrize("auxiliary_state,imported", [
    ("current", False), ("overwritten", False), ("missing", False),
    ("unrecorded", False), ("overwritten", True),
])
def test_historical_auxiliary_actions_require_original_file(tmp_path, monkeypatch, auxiliary_state, imported):
    """Use the real OUT reader and Grace parser across the persistence boundary."""
    from pathlib import Path

    from kkrunner import RunManager, RunStore
    from ase2sprkkr.outputs.project_results import load_project_result
    from ase2sprkkr.outputs import ResultLoader, FileAttribution

    output = tmp_path / "scf.out"
    text = (Path(__file__).parents[1] / "examples" / "Al_SCF.out").read_text()
    output.write_text(text.replace("Al.pot_new\n", "Al.pot_new\n          curve : (9) curve.agr\n", 1))
    auxiliary = tmp_path / "curve.agr"
    auxiliary.write_text("@type xy\n0 1\n&\n")
    from kkrunner import FileSpec
    files = capture_local_manifest(FileManifest.from_declarations(
        directory=tmp_path, output_file=output, output_files=(FileSpec(auxiliary, optional=True),)))
    entry = next(item for item in files.outputs.entries if item.local_path == str(auxiliary))
    auxiliary_version = entry.version
    if auxiliary_state in ("missing", "unrecorded"):
        changed = replace(entry, availability_state="failed" if auxiliary_state == "missing" else "available",
                          version=None if auxiliary_state == "unrecorded" else auxiliary_version)
        files = replace(files, outputs=replace(files.outputs, members=tuple(
            changed if item is entry else item for item in files.outputs.members)))
    manager = RunManager(RunStore(tmp_path / "runs"))
    record = replace(RunRecord.new(directory=tmp_path, files=files,
                     metadata={"ase2sprkkr": {"task": "SCF"}}), state=RunState.FINISHED, file_state=RunFileState.DONE)
    manager.store.save(record)
    if imported:
        files = ResultLoader().load_file(output).file_manifest
        auxiliary_version = next(entry.version for entry in files.outputs.entries
                                 if entry.local_path == str(auxiliary))
    calls = []
    monkeypatch.setattr(manager, "retrieve_result_files", lambda rec: calls.append(rec.id) or rec)
    if auxiliary_state == "overwritten":
        auxiliary.write_text("@type xy\n0 999\n&\n")
    elif auxiliary_state == "missing":
        auxiliary.unlink()

    if imported:
        result = ResultLoader().load_captured_import(files)
        assert result.file_manifest is files and result.run_record is None
        assert result.files["output"].attribution is FileAttribution.LIKELY
    else:
        result = load_project_result(manager, record.id)
        assert result.run_record.return_code is None
        if auxiliary_state == "missing":
            assert not calls
            result = load_project_result(manager, record.id, restore_missing=True)
            assert calls == [record.id]
    assert result.return_code is None
    option = result.files["curve"]
    if auxiliary_state == "unrecorded":
        assert option.recorded_version is None
    else:
        assert option.recorded_version == auxiliary_version
    if auxiliary_state == "current":
        assert "plot" in option.actions()
        assert option.parsed_file() is not None
    else:
        # Directory navigation is safe, but scientific/file operations must
        # remain unavailable for missing, replaced or unrecorded artifacts.
        assert option.actions() == (("open_directory",) if auxiliary_state == "missing"
                                    else ("open_unverified", "open_directory", "plot_unverified"))
        monkeypatch.setattr("ase2sprkkr.outputs.result_options._open_system_path",
                            lambda *args: pytest.fail("invalid file opened"))
        destination = tmp_path / "copied.agr"
        for operation in (option.parsed_file, option.open, lambda: option.copy_to(destination),
                          lambda: option.export_nexus(tmp_path / "archive.nxs")):
            with pytest.raises(OSError, match="Result file"):
                operation()
        assert not destination.exists()


@pytest.mark.parametrize("state", [RunState.FINISHED, RunState.CANCELLED, RunState.FAILED])
def test_attach_ended_calculation_awaiting_output_publication(tmp_path, state, monkeypatch):
    from ase2sprkkr.outputs import project_results, TaskResult

    output = tmp_path / "run.out"
    output.write_text("native output")
    files = capture_local_manifest(FileManifest.from_declarations(
        directory=tmp_path, output_file=output))
    record = replace(_record(tmp_path, "DOS", input_definition="dos"),
                     state=state, file_state=RunFileState.WAITING, files=files)
    manager = _Manager(record)
    readers = []
    expected = TaskResult(None, None, tmp_path, output_file=output, task_name="DOS")

    def reader_factory(run, input_file, **kwargs):
        readers.append(input_file)
        return SimpleNamespace(read_from_file=lambda *a, **k: expected)

    monkeypatch.setattr(project_results, "_reader_for_record", reader_factory)
    attached = attach_project_run(manager, record.id)
    assert attached.record is record
    assert readers == []
    if state is RunState.FINISHED:
        assert attached.process_result(ExecutionOutcome(files=files, return_code=0, state=state)) is expected
        assert readers == [None]
        committed = replace(record, file_state=RunFileState.POSTPROCESSED, return_code=0)
        monkeypatch.setattr(manager.store, "get", lambda *_: pytest.fail("Completion must not re-read history"))
        attached.callback(committed, expected)
        assert expected.run_record is committed and expected.captured_sources_are_current()
        output.write_text("replacement")
        assert not expected.captured_sources_are_current()


@pytest.mark.parametrize("changed", [None, "input", "output", "auxiliary"])
def test_historical_result_checks_both_files_again_after_parsing(tmp_path, monkeypatch, changed):
    from ase2sprkkr.outputs import project_results
    from ase2sprkkr.outputs.task_result import TaskResult

    input_file = tmp_path / "run.inp"
    input_file.write_text("original input")
    output_file = tmp_path / "run.out"
    output_file.write_text("original output")
    auxiliary = tmp_path / "run.dos"
    auxiliary.write_text("original DOS")
    record = _record(tmp_path, "DOS", input_file=input_file)
    record = replace(
        record, state=RunState.FINISHED, file_state=RunFileState.DONE,
        files=capture_local_manifest(FileManifest.from_declarations(
            directory=tmp_path, input_file=input_file, output_file=output_file, output_files=(auxiliary,))),
    )
    manager = _Manager(record)
    reads = []
    original_get = manager.store.get

    def get(run_id):
        reads.append(run_id)
        return original_get(run_id)

    monkeypatch.setattr(manager.store, "get", get)

    class Reader:
        input_parameters = object()

        def read_from_file(self, filename, **kwargs):
            assert kwargs["input_file"] == str(input_file)
            if changed is not None:
                {"input": input_file, "output": output_file, "auxiliary": auxiliary}[changed].write_text("replacement bytes")
            return TaskResult(None, None, tmp_path, output_file=filename,
                              input_file=kwargs["input_file"], task_name="DOS")

    monkeypatch.setattr(project_results, "_reader_for_record", lambda current, input_file, **kwargs: Reader())
    if changed in (None, "auxiliary"):
        result = project_results.load_project_result(manager, record.id)
        assert result.run_record is record and result.captured_sources_are_current()
        assert reads == [record.id]
    else:
        with pytest.raises(ProjectResultUnavailableError, match=f"historical {changed} .*changed during parsing"):
            project_results.load_project_result(manager, record.id)


