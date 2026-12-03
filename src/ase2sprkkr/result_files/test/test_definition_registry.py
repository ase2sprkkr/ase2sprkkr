"""Registry contracts for distinct file formats sharing one extension."""

import io
import pytest
import pyparsing as pp

from ase2sprkkr.result_files import ResultFile


class Candidate:
    def __init__(self, name, outcome, extension="spc", attempted=None):
        self.name = name
        self.outcome = outcome
        self.reads = []
        self.extension = extension
        self.attempted = attempted

    def read_from_file(self, file, potential=None):
        if self.attempted is not None:
            self.attempted.append((self.name, file, potential))
        self.reads.append(file.read() if hasattr(file, "read") else None)
        if isinstance(self.outcome, Exception):
            raise self.outcome
        return self.outcome


def install_candidates(monkeypatch, *candidates):
    definitions = {candidate.name.lower(): candidate for candidate in candidates}
    monkeypatch.setattr(ResultFile, "definitions", definitions)


def test_format_autodetection_selects_unique_candidate(monkeypatch, tmp_path):
    content = "  HEADER\n  BAND DATA\n"
    photo = Candidate("SPC", pp.ParseException("wrong file format"))
    band = Candidate("BAND_SPC", "BAND_SPC")
    install_candidates(monkeypatch, photo, band)
    filename = tmp_path / "example.spc"
    filename.write_text(content)
    stream = io.StringIO(content)
    stream.name = str(filename)
    assert ResultFile.from_file(stream) == "BAND_SPC"
    assert photo.reads == band.reads == [content]
    assert ResultFile.from_file(filename, first_try="spc") == "BAND_SPC"
    photo.outcome = "SPC"
    assert ResultFile.from_file(filename, try_only="band_spc") == "BAND_SPC"
    with pytest.raises(ValueError, match="Ambiguous result file"):
        ResultFile.from_file(filename)
    photo.outcome = RuntimeError("broken parser implementation")
    with pytest.raises(RuntimeError, match="broken parser implementation"):
        ResultFile.from_file(filename)


class NonSeekable(io.StringIO):
    def seekable(self):
        return False

    def tell(self):
        raise AssertionError("tell must not be called")


@pytest.mark.parametrize("ambiguous", [False, True])
def test_nonseekable_stream_requires_unique_candidate(monkeypatch, ambiguous):
    if ambiguous:
        class CustomResult(ResultFile):
            definitions = {
                name: Candidate(name, pp.ParseException("wrong format"))
                for name in ("spc", "band_spc")
            }
    else:
        install_candidates(monkeypatch, Candidate("SPC", "data"))
        CustomResult = ResultFile
    stream = NonSeekable("data")
    stream.name = "example.spc"
    if ambiguous:
        with pytest.raises(ValueError, match="seekable"):
            CustomResult.from_file(stream, unknown=False)
    else:
        assert CustomResult.from_file(stream) == "data"


def test_task_file_help_uses_native_format_help_or_explicit_override():
    from ase2sprkkr.input_parameters.task_file import TaskFile
    from ase2sprkkr.result_files.definition_registry import result_file_definition_registry

    registry = result_file_definition_registry
    definition = registry["dos"]
    assert registry.info_for_task_file(TaskFile("example.dos", type="dos")) == definition.info()
    assert registry.info_for_task_file(TaskFile("example.dos", type="dos", info="Specific spectrum")) == "Specific spectrum"
    assert registry.info_for_task_file(TaskFile("example.txt")) is None


@pytest.mark.smoke
@pytest.mark.parametrize(
    ("filename", "readers", "failing", "options", "expected", "attempted_names"),
    (
        pytest.param(
            "result.dat", ("dos", "bsf"), (),
            dict(first_try="dos", try_only="bsf", unknown=False, potential="given.pot"),
            "bsf", ("bsf",), id="hint-cannot-bypass-allowed-types",
        ),
        pytest.param(
            "test.out", ("dos", "bsf", "spc"), ("bsf",),
            dict(first_try=("bsf", "dos", "bsf"), try_only=("dos", "bsf"), unknown=False),
            "dos", ("bsf", "dos"), id="priority-and-no-retry",
        ),
        pytest.param(
            "test.out", ("dos", "bsf", "spc"), ("bsf",),
            dict(first_try="spc", try_only=("dos", "bsf"), unknown=False),
            "dos", ("dos",), id="hint-outside-allowed-types",
        ),
        pytest.param(
            "result.bsf", ("dos", "bsf"), (),
            dict(unknown=False),
            "bsf", ("bsf",), id="filename-extension-preferred",
        ),
    ),
)
def test_result_file_parser_selection(
    tmp_path, filename, readers, failing, options, expected, attempted_names,
):
    path = tmp_path / filename
    path.write_bytes(b"fake result")
    attempted = []

    class TestResult(ResultFile):
        definitions = {
            ('custom_' + name if filename == 'result.bsf' else name): Candidate(
                name, ValueError(f"{name} parse failed") if name in failing else name,
                extension=name, attempted=attempted,
            )
            for name in readers
        }

    assert TestResult.from_file(str(path), **options) == expected
    assert attempted == [
        (name, str(path), options.get("potential")) for name in attempted_names
    ]
