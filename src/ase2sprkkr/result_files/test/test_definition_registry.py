"""Registry contracts for distinct file formats sharing one extension."""

from types import SimpleNamespace
import io
import pytest
import pyparsing as pp

from ase2sprkkr.result_files.definition_registry import ResultFileDefinitionRegistry
from ase2sprkkr.result_files import ResultFile


def test_multiple_definitions_share_extension_without_overwrite():
    photo = SimpleNamespace(extension="spc")
    band = SimpleNamespace(extension="spc")
    dos = SimpleNamespace(extension="dos")

    class TestRegistry(ResultFileDefinitionRegistry):
        def __init__(self):
            self.lookups = []

        def names(self, *, include_aliases=True):
            return ("SPC", "BAND_SPC", "DOS")

        def __getitem__(self, name):
            self.lookups.append(name)
            return {"SPC": photo, "BAND_SPC": band, "DOS": dos}[name.upper()]

        def values(self, *, include_aliases=False):
            return (photo, band, dos)

    registry = TestRegistry()
    assert registry.by_extension() == {"spc": (photo, band), "dos": (dos,)}
    registry.lookups.clear()
    assert registry.by_name() == {"spc": photo, "band_spc": band, "dos": dos}
    assert registry.lookups == ["SPC", "BAND_SPC", "DOS"]


class Candidate:
    extension = "spc"

    def __init__(self, name, outcome):
        self.name = name
        self.outcome = outcome
        self.reads = []

    def read_from_file(self, file, potential=None):
        self.reads.append(file.read() if hasattr(file, "read") else None)
        if isinstance(self.outcome, Exception):
            raise self.outcome
        return self.outcome


def install_candidates(monkeypatch, *candidates):
    from ase2sprkkr.result_files.definition_registry import result_file_definition_registry as registry
    definitions = {candidate.name.lower(): candidate for candidate in candidates}
    monkeypatch.setattr(registry, "by_extension", lambda: {"spc": candidates})
    monkeypatch.setattr(registry, "by_name", lambda: definitions)
    monkeypatch.setattr(registry, "values", lambda include_aliases=False: candidates)
    monkeypatch.setattr(ResultFile, "definitions", definitions)


@pytest.mark.parametrize("stream_input", [False, True])
def test_format_autodetection_selects_unique_candidate(monkeypatch, tmp_path, stream_input):
    content = "  HEADER\n  BAND DATA\n"
    photo = Candidate("SPC", pp.ParseException("wrong file format"))
    band = Candidate("BAND_SPC", "BAND_SPC")
    install_candidates(monkeypatch, photo, band)
    filename = tmp_path / "example.spc"
    filename.write_text(content)
    if stream_input:
        stream = io.StringIO(content)
        stream.name = str(filename)
        assert ResultFile.from_file(stream) == "BAND_SPC"
        assert photo.reads == band.reads == [content]
    else:
        assert ResultFile.from_file(filename, unknown=False) == "BAND_SPC"
        assert ResultFile.from_file(filename, first_try="spc") == "BAND_SPC"
        assert ResultFile.from_file(filename, try_only="band_spc") == "BAND_SPC"


@pytest.mark.parametrize("broken", [False, True])
def test_autodetection_does_not_hide_ambiguity_or_programmer_error(monkeypatch, tmp_path, broken):
    filename = tmp_path / "example.spc"
    filename.write_text("data")
    photo = Candidate("SPC", RuntimeError("broken parser implementation") if broken else "SPC")
    band = Candidate("BAND_SPC", "BAND_SPC")
    install_candidates(monkeypatch, photo, band)
    with pytest.raises(RuntimeError if broken else ValueError,
                       match="broken parser implementation" if broken else "Ambiguous result file"):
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


def test_subclass_extension_hint_uses_own_readers(tmp_path):
    path = tmp_path / "example.bsf"
    path.write_text("custom content")
    attempts = []

    class Reader:
        def __init__(self, name, extension):
            self.name = name
            self.extension = extension

        def read_from_file(self, file, potential=None):
            attempts.append(self.name)
            return self.name

    class CustomResult(ResultFile):
        definitions = {"custom_dos": Reader("DOS", "dos"), "custom_bsf": Reader("BSF", "bsf")}

    assert CustomResult.from_file(path, unknown=False) == "BSF"
    assert attempts == ["BSF"]

def test_task_file_help_uses_native_format_help_or_explicit_override():
    from kkrunner.files.task_file import TaskFile
    from ase2sprkkr.result_files.definition_registry import result_file_definition_registry

    registry = result_file_definition_registry
    definition = registry["dos"]
    assert registry.info_for_task_file(TaskFile("example.dos", type="dos")) == definition.info()
    assert registry.info_for_task_file(TaskFile("example.dos", type="dos", info="Specific spectrum")) == "Specific spectrum"
    assert registry.info_for_task_file(TaskFile("example.txt")) is None
