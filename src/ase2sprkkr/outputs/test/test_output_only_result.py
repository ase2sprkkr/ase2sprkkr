"""Historical OUT fallback is opt-in and does not hide unrelated errors."""

from types import SimpleNamespace

import pyparsing as pp
import pytest
from kkrunner import RunFileState, RunState
from kkrunner.files import FileManifest
from kkrunner.files.availability import capture_local_manifest

from ase2sprkkr.common.process_output_reader import ProcessExitError, ProcessOutputParser
from ase2sprkkr.common.warnings import DataValidityError
from ase2sprkkr.outputs import OutputOnlyResult, TaskResult, project_results


@pytest.fixture
def saved_run(tmp_path):
    output = tmp_path / "crashed.out"
    output.write_text("VERSION SPR-KKR\nSCF iteration 1\n")
    input_file = tmp_path / "run.inp"
    input_file.write_text("original input")
    auxiliary = tmp_path / "curve.agr"
    auxiliary.write_text("original curve")
    files = capture_local_manifest(FileManifest.from_declarations(
        directory=tmp_path, input_file=input_file, output_file=output, output_files=(auxiliary,)))
    record = SimpleNamespace(
        id="run", state=RunState.FAILED, file_state=RunFileState.DONE, is_active=False, files=files,
        metadata={"ase2sprkkr": {"task": "SCF"}},
        execution=SimpleNamespace(directory=SimpleNamespace(local=str(tmp_path))),
        return_code=139, failure_phase=None,
    )

    class Manager:
        def __init__(self):
            self.retrieve_calls = 0
            self.reads = []
            self.store = SimpleNamespace(get=self.get)

        def get(self, run_id):
            self.reads.append(run_id)
            assert run_id == record.id
            return record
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
    ProcessExitError,
])
def test_opt_in_exposes_original_output(saved_run, monkeypatch, error):
    manager, record, output = saved_run
    if error is ProcessExitError:
        with pytest.raises(ProcessExitError, match="return value 139") as caught:
            ProcessOutputParser().result(None, None, 139)
        error = caught.value
        assert isinstance(error, ValueError) and error.output is None
    fail_read(monkeypatch, error)
    if isinstance(error, pp.ParseException):
        record.state, record.file_state, record.is_active = RunState.RUNNING, RunFileState.WAITING, True
        with pytest.raises(project_results.ProjectResultUnavailableError, match="still active"):
            project_results.load_project_result(manager, record.id, allow_unparsed=True)
        record.state, record.file_state, record.is_active = RunState.FAILED, RunFileState.DONE, False
    with pytest.raises(type(error)) as caught:
        project_results.load_project_result(manager, record.id)
    assert caught.value is error
    result = project_results.load_project_result(manager, record.id, allow_unparsed=True)
    assert isinstance(result, OutputOnlyResult)
    assert result.run_record is record
    assert type(error).__name__ in result.parse_error
    assert manager.retrieve_calls == 0


@pytest.mark.parametrize("error,construction", [
    (error, False) for error in (
        ValueError("Bug"), RuntimeError("Bug"), TypeError("Bug"),
        KeyError("Bug"), AttributeError("Bug"), IndexError("Bug"),
        OSError("Cannot read file"),
    )
] + [(EOFError("Reader setup failed"), True)])
def test_unrecognized_failures_still_raise(saved_run, monkeypatch, error, construction):
    manager, record, _ = saved_run
    if construction:
        def broken_reader(*_args, **_kwargs):
            raise error
        monkeypatch.setattr(project_results, "_reader_for_record", broken_reader)
    else:
        fail_read(monkeypatch, error)
    with pytest.raises(type(error)) as caught:
        project_results.load_project_result(manager, record.id, allow_unparsed=True)
    assert caught.value is error


@pytest.mark.parametrize("when, fallback", [
    ("before", True), ("overwrite", True), ("disappear", True),
    ("input", False), ("overwrite", False),
])
def test_historical_read_checks_captured_sources(saved_run, monkeypatch, when, fallback):
    manager, record, output = saved_run
    input_file = output.with_name("run.inp")

    def change():
        if when == "disappear":
            output.unlink()
        else:
            (input_file if when == "input" else output).write_text("replacement bytes")

    if fallback:
        if when == "before":
            change()
        fail_read(monkeypatch, EOFError("Truncated OUT"), on_read=change if when != "before" else None)
    else:
        def read(filename, **kwargs):
            assert kwargs["input_file"] == str(input_file)
            change()
            return TaskResult(None, None, output.parent, output_file=filename,
                              input_file=kwargs["input_file"], task_name="SCF")

        monkeypatch.setattr(project_results, "_reader_for_record",
                            lambda *a, **kw: SimpleNamespace(read_from_file=read))

    message = None if when == "before" else (
        "historical input .*changed during parsing" if when == "input" else "changed during parsing")
    with pytest.raises(project_results.ProjectResultUnavailableError, match=message):
        project_results.load_project_result(manager, record.id, allow_unparsed=fallback)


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
    assert result.task_name == "scf" and not result.produces_potential
    assert result.input_parameters is None
    assert tuple(result.output_values) == ("output",)
    assert result.output_values["output"].path() == str(output)
    assert "open" in result.output_values["output"].actions()
    assert "plot" not in result.output_values["output"].actions()
    assert result.parse_error.startswith("EOFError:")
    output.write_text("different bytes")
    assert result.output_values["output"].actions() == ("open_unverified", "open_directory")

def test_history_loading_restoration_policy(saved_run, monkeypatch):
    manager, record, output = saved_run
    content = output.read_bytes()
    record.return_code = None

    class Reader:
        def read_from_file(self, filename, **kwargs):
            # Auxiliary result changes must not invalidate original OUT/INP.
            output.with_name("curve.agr").write_text("replacement bytes")
            result = TaskResult(None, None, output.parent, output_file=filename,
                                input_file=kwargs["input_file"], task_name="SCF")
            result.return_code = kwargs["return_code"]
            return result

    monkeypatch.setattr(project_results, "_reader_for_record", lambda *a, **kw: Reader())
    result = project_results.load_project_result(manager, record.id)
    assert result.return_code is None and result.run_record.state == RunState.FAILED
    assert result.captured_sources_are_current() and manager.reads == [record.id]
    output.unlink()
    with pytest.raises(project_results.ProjectResultUnavailableError, match="unavailable"):
        project_results.load_project_result(manager, record.id)
    assert manager.retrieve_calls == 0 and not output.exists()

    def restore(value):
        assert value is record
        manager.retrieve_calls += 1
        output.write_bytes(content)
        return value

    monkeypatch.setattr(manager, "retrieve_result_files", restore)
    result = TaskResult.from_run(record.id, manager)
    assert manager.retrieve_calls == 1
    assert result.run_record is record and result.return_code is None
    assert output.read_bytes() == content

    record.files = FileManifest.from_declarations(directory=output.parent, output_file=output)
    for present in (True, False):
        if not present:
            output.unlink()
        with pytest.raises(project_results.ProjectResultUnavailableError, match="unavailable"):
            project_results.load_project_result(manager, record.id)
