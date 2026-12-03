import pytest

from ase2sprkkr import InputParameters
from ase2sprkkr.outputs import ResultLoader
from ase2sprkkr.outputs.task_result import KkrOutputReader, TaskResult


class _Parser:
    def __init__(self, print_info, on_info=None):
        self.print_info = print_info

    def read_from_file(self, output, error, read_args, return_code):
        on_files_parsed = getattr(self, "_on_files_parsed", None)
        if on_files_parsed is not None:
            on_files_parsed(read_args[0])
        return None, error, return_code


class _Reader(KkrOutputReader):
    parser_class = _Parser
    result_class = TaskResult


def test_result_uses_effective_task_identity(tmp_path):
    parameters = InputParameters.create("ARPES")
    parameters.TASK.TASK = "SPLEED"

    result = TaskResult(parameters, None, str(tmp_path))
    assert result.task_name == "spleed"

    reader = _Reader(parameters, None, str(tmp_path))
    assert reader.task_name == "SPLEED"
    assert reader.create_result("run.out").task_name == "spleed"


def test_no_result_task_identity_raises_clear_error(tmp_path):

    result = TaskResult(None, None, str(tmp_path))
    assert result.input_parameters is None
    with pytest.raises(ValueError, match="Cannot determine the task"):
        _ = result.task_name


def test_reader_files_parsed_hook_is_ephemeral_and_ordered(tmp_path, monkeypatch):
    reader = _Reader(None, None, str(tmp_path), task_name="DOS")
    observed = []

    def prepare(result):
        observed.append("prepare")
        assert result.input_parameters is None
        result.input_parameters = InputParameters.create("DOS")

    def complete(self, error, return_code):
        assert self.input_parameters.task_name == "DOS"
        observed.append("complete")

    monkeypatch.setattr(TaskResult, "complete", complete)
    result = reader.read_from_file(
        str(tmp_path / "example.out"), on_files_parsed=prepare
    )
    assert observed == ["prepare", "complete"]
    assert result.input_parameters.task_name == "DOS"
    assert "_on_files_parsed" not in vars(reader.parser)
    assert "_on_files_parsed" not in vars(result)


def test_captured_reader_never_infers_a_replacement_primary_input(tmp_path, monkeypatch):
    """The native FILES table is not authority for the original captured input."""
    from kkrunner.files import FileManifest
    from kkrunner.files.availability import capture_local_manifest
    from kkrunner.runs.base import ExecutionOutcome
    from kkrunner import RunState
    from ase2sprkkr.outputs.project_results import read_outcome
    from ase2sprkkr.outputs.sprkkr_output_reader import SprKkrOutputParser

    class HeaderParser(SprKkrOutputParser):
        async def read_output(self, stdout, result):
            await self.parse_files(stdout, result)
            return None

    class Reader(KkrOutputReader):
        parser_class = HeaderParser
        result_class = TaskResult

    original = tmp_path / "original.inp"
    replacement = tmp_path / "run.inp"
    output = tmp_path / "run.out"
    parameters = InputParameters.create("DOS")
    parameters.CONTROL.POTFIL = "sample.pot"
    original.write_text(parameters.to_string(validate=False))
    replacement.write_text(parameters.to_string(validate=False))
    explicit = TaskResult(None, None, tmp_path, input_file=original)
    assert explicit.path_to("input") == explicit.input_parameters_file == str(original)
    output.write_text("FILES:\n\ninput : run.inp\noutput : unrelated.out\n\n")
    files = capture_local_manifest(FileManifest.from_declarations(
        directory=tmp_path, input_file=original, output_file=output))
    explicit.file_manifest = files
    read = InputParameters.from_file
    with monkeypatch.context() as patch:
        def rewrite(filename, **kwargs):
            value = read(filename, **kwargs)
            original.write_text("changed during parsing")
            return value
        patch.setattr(InputParameters, "from_file", rewrite)
        with pytest.raises(OSError, match="changed during parsing"):
            _ = explicit.input_parameters
    assert explicit.known_input_parameters is None
    original.unlink()
    associated = TaskResult(None, None, tmp_path, output_file=output, task_name="DOS")
    associated.file_manifest = files
    loader = ResultLoader()
    monkeypatch.setattr(loader, "_directory", lambda path: pytest.fail("Historical input discovery scanned directory"))
    loader.associate_result(associated)
    assert associated.path_to("input") == str(original)
    assert associated.input_parameters is None
    outcome = ExecutionOutcome(files=files, input_file=None,
                               state=RunState.FINISHED, return_code=0)
    result = read_outcome(Reader(None, None, str(tmp_path), task_name="DOS"), outcome)
    assert result.input_parameters is None
    assert result.path_to("input") == str(original)
    assert result.input_parameters_file is None
    assert result.path_to("output") == str(output)
