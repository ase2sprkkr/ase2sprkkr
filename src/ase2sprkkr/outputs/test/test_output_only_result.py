"""Historical OUT fallback is opt-in and does not hide unrelated errors."""

from types import SimpleNamespace

import pyparsing as pp
import pytest
from kkrunner import RunFileState, RunState
from kkrunner.files import FileManifest
from kkrunner.files.availability import capture_local_manifest

from ase2sprkkr.common.process_output_reader import ProcessExitError, ProcessOutputParser
from ase2sprkkr.common.warnings import DataValidityError
from ase2sprkkr.outputs import OutputOnlyResult, project_results


@pytest.fixture
def saved_run(tmp_path):
    output = tmp_path / "crashed.out"
    output.write_text("VERSION SPR-KKR\nSCF iteration 1\n")
    files = capture_local_manifest(FileManifest.from_declarations(directory=tmp_path, output_file=output))
    record = SimpleNamespace(
        id="run", state=RunState.FAILED, file_state=RunFileState.DONE, is_active=False, files=files,
        metadata={"ase2sprkkr": {"task": "SCF"}},
        execution=SimpleNamespace(directory=SimpleNamespace(local=str(tmp_path))),
        return_code=139, failure_phase=None,
    )

    class Manager:
        def __init__(self):
            self.store = SimpleNamespace(get=lambda _id: record)
            self.retrieve_calls = 0

        def retrieve_result_files(self, value):
            self.retrieve_calls += 1
            return value

    return Manager(), record, output


def fail_read(monkeypatch, error, *, on_read=None):
    class Reader:
        input_parameters = None

        def read_from_file(self, *_args, **_kwargs):
            if on_read is not None:
                on_read()
            raise error

    monkeypatch.setattr(project_results, "_reader_for_record",
                        lambda _record, _input_file, **kwargs: Reader())


@pytest.mark.parametrize("error", [
    UnicodeDecodeError("utf-8", b"\xff", 0, 1, "invalid byte"),
    pp.ParseException("Malformed native output"),
    DataValidityError("Invalid native data"),
    ProcessExitError("The process ended with return value 139"),
])
def test_opt_in_exposes_original_output(saved_run, monkeypatch, error):
    manager, record, output = saved_run
    fail_read(monkeypatch, error)
    result = project_results.load_project_result(manager, record.id, allow_unparsed=True)
    assert isinstance(result, OutputOnlyResult)
    assert result.run_record is record
    assert result.return_code == 139
    assert result.task_name == "scf"
    assert not result.produces_potential
    assert result.input_parameters is None
    assert tuple(result.output_values) == ("output",)
    assert result.output_values["output"].path() == str(output)
    assert "open" in result.output_values["output"].actions()
    assert "plot" not in result.output_values["output"].actions()
    assert type(error).__name__ in result.parse_error
    assert manager.retrieve_calls == 0


@pytest.mark.parametrize("error", [
    ValueError("Bug"), RuntimeError("Bug"), TypeError("Bug"),
    KeyError("Bug"), AttributeError("Bug"), IndexError("Bug"),
    OSError("Cannot read file"),
])
def test_unrecognized_failures_still_raise(saved_run, monkeypatch, error):
    manager, record, _ = saved_run
    fail_read(monkeypatch, error)
    with pytest.raises(type(error)) as caught:
        project_results.load_project_result(manager, record.id, allow_unparsed=True)
    assert caught.value is error


def test_reader_construction_errors_do_not_fall_back(saved_run, monkeypatch):
    manager, record, _ = saved_run
    def broken_reader(*_args, **_kwargs):
        raise EOFError("Reader setup failed")
    monkeypatch.setattr(project_results, "_reader_for_record", broken_reader)
    with pytest.raises(EOFError, match="Reader setup failed"):
        project_results.load_project_result(manager, record.id, allow_unparsed=True)


@pytest.mark.parametrize("when", ["before", "overwrite", "disappear"])
def test_unverified_output_is_rejected(saved_run, monkeypatch, when):
    manager, record, output = saved_run

    def change():
        if when == "disappear":
            output.unlink()
        else:
            output.write_text("replacement output")

    if when == "before":
        change()
    fail_read(monkeypatch, EOFError("Truncated OUT"), on_read=change if when != "before" else None)
    with pytest.raises(project_results.ProjectResultUnavailableError,
                       match=None if when == "before" else "changed during parsing"):
        project_results.load_project_result(manager, record.id, allow_unparsed=True)


def test_active_run_has_no_fallback(saved_run, monkeypatch):
    manager, record, _ = saved_run
    record.state = RunState.RUNNING
    record.file_state = RunFileState.WAITING
    record.is_active = True
    fail_read(monkeypatch, EOFError("Truncated OUT"))
    with pytest.raises(project_results.ProjectResultUnavailableError, match="still active"):
        project_results.load_project_result(manager, record.id, allow_unparsed=True)
    assert manager.retrieve_calls == 0


def test_process_exit_error_remains_a_value_error():
    with pytest.raises(ProcessExitError, match="return value 3") as caught:
        ProcessOutputParser().result(None, None, 3)
    assert isinstance(caught.value, ValueError)
    assert caught.value.output is None


def test_real_truncated_scf_output_is_inspectable_from_run_store(tmp_path):
    """Exercise the actual SCF parser and persistent-file verification."""
    from dataclasses import replace
    from kkrunner import RunManager, RunStore
    from kkrunner.runs import RunRecord

    output = tmp_path / "truncated_SCF.out"
    output.write_text("SPR-KKR output was truncated before the FILES section\n")
    files = capture_local_manifest(FileManifest.from_declarations(directory=tmp_path, output_file=output))
    manager = RunManager(RunStore(tmp_path / "runs"))
    record = replace(
        RunRecord.new(
            directory=tmp_path, files=files,
            metadata={"ase2sprkkr": {"task": "SCF"}},
        ),
        state=RunState.FAILED, file_state=RunFileState.DONE, return_code=139,
    )
    manager.store.save(record)
    with pytest.raises(EOFError):
        project_results.load_project_result(manager, record.id)
    result = project_results.load_project_result(
        manager, record.id, allow_unparsed=True,
    )
    assert isinstance(result, OutputOnlyResult)
    assert result.run_record.id == record.id and result.return_code == 139
    assert result.parse_error.startswith("EOFError:")
    assert "open" in result.output_values["output"].actions()
    output.write_text("different bytes")
    assert result.output_values["output"].actions() == ("open_unverified", "open_directory")
