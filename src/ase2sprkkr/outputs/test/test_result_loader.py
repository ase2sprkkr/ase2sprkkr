"""ResultLoader discovery, caching and per-file provenance."""
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from kkrunner.files import FileEntry, FileManifest, FileOperations, FileVersion
from ase2sprkkr.outputs import FileAttribution, ResultLoader
from ase2sprkkr.outputs.task_result import TaskResult
from kkrunner.runs import HistoricalFileMismatchError


class _SCF(TaskResult):
    produces_potential = True

    @property
    def potential_filename(self):
        return str(Path(self.directory) / "Fe.pot_new")


class _DOS(TaskResult):
    @property
    def potential_filename(self):
        return str(Path(self.directory) / "Fe.pot_new")


def _output(path, *, scf=True):
    if scf:
        path.write_text(
            " * KKRSCF VERSION 9.7 *\nTASK = SCF\npot-file: Fe.pot_new\n"
        )
    else:
        path.write_text(" * KKRGEN VERSION 9.7 *\nTASK = DOS\n")
    return path


@pytest.mark.parametrize("case", ["unique", "tied", "changed"])
def test_scf_ownership_is_recomputed_only_on_fresh_import(tmp_path, monkeypatch, case):
    from ase2sprkkr.outputs import capture_result_file_versions

    potential = tmp_path / "Fe.pot_new"
    potential.write_text("current")
    first = _output(tmp_path / "older.out")
    second = _output(tmp_path / "newer.out", scf=case != "changed")
    consumer = _output(tmp_path / "dos.out", scf=False)
    (tmp_path / "ignored.log").touch()
    os.utime(first, ns=(1_000_000_000,) * 2)
    os.utime(second, ns=((1 if case == "tied" else 2) * 1_000_000_000,) * 2)
    reads = []

    def parse(_cls, path, *, on_files_parsed=None):
        reads.append(Path(path))
        cls = _DOS if Path(path) == consumer else _SCF
        return cls(None, None, tmp_path, output_file=path,
                   task_name="DOS" if cls is _DOS else "SCF")

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    if case == "changed":
        initial = loader.load_file(first)
        assert initial.files["converged"].attribution is FileAttribution.LIKELY
        before = tmp_path.stat().st_mtime_ns
        _output(second)
        os.utime(second, ns=(3_000_000_000,) * 2)
        assert tmp_path.stat().st_mtime_ns == before
        assert ResultLoader().sources_are_current(initial)
        loader.file_operations.invalidate()
        assert loader.load_file(first) is initial
        assert initial.files["converged"].attribution is FileAttribution.LIKELY
        assert reads == [first]
        reads.clear()
        loader = ResultLoader()

    assert loader.find_outputs(tmp_path) == (consumer, second, first)
    batch = loader.load_files((first, second, consumer))
    assert not batch.failures
    older, newer, dos = batch.results
    if case == "changed":
        assert older is not initial and ResultLoader().sources_are_current(older)
    for result in (older, newer) if case == "tied" else (older,):
        option = result.files["converged"]
        assert option.attribution is (FileAttribution.UNKNOWN if case == "tied" else FileAttribution.NOT_THIS_RESULT)
        assert not result.file_is_current(potential) and not option.is_current()
        with pytest.raises(HistoricalFileMismatchError):
            result.require_current_file(potential)
        with pytest.raises(HistoricalFileMismatchError):
            option.require_current()
    if case == "tied":
        assert loader.companion_scf(dos) is None
    else:
        assert older.files["converged"].attributed_to == second
        assert "converged" not in capture_result_file_versions(older)
        assert newer.files["converged"].attribution is FileAttribution.LIKELY
        assert dos.files["potential"].attribution is FileAttribution.LIKELY
        assert loader.companion_scf(dos) is newer
    assert loader.load_file(second) is newer
    assert len(reads) == 3


def test_historical_hash_is_stronger_than_mtime_heuristic(tmp_path, monkeypatch):
    potential = tmp_path / "Fe.pot_new"
    potential.write_text("original")
    old = _output(tmp_path / "old.out")
    new = _output(tmp_path / "new.out")
    os.utime(old, ns=(1_000_000_000, 1_000_000_000))
    os.utime(new, ns=(2_000_000_000, 2_000_000_000))
    version = FileVersion.capture(potential, require_digest=True)

    def parse(_cls, path, *, on_files_parsed=None):
        result = _SCF(None, None, tmp_path, output_file=path, task_name="SCF")
        if Path(path) == old:
            result.run_record = SimpleNamespace(
                files=FileManifest(captured_at="historical", output_versions=(version,))
            )
        return result

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    old_result = loader.load_file(old)
    option = old_result.files["converged"]
    assert option.attribution is FileAttribution.VERIFIED
    assert option.recorded_version == version
    potential.unlink()
    assert option.attribution is FileAttribution.UNKNOWN
    assert option.attribution_evidence == "recorded_file_missing"
    assert not option.is_current()
    from ase2sprkkr.outputs import capture_result_file_versions
    assert capture_result_file_versions(old_result)["converged"] == version
    potential.write_text("overwritten")
    # Querying the existing result must not keep claiming VERIFIED bytes.
    assert option.attribution is FileAttribution.NOT_THIS_RESULT
    assert option.attribution_evidence == "recorded_version_changed"
    loader.load_file(old)
    assert option.attribution is FileAttribution.NOT_THIS_RESULT
    potential.write_text("original")
    assert option.attribution is FileAttribution.VERIFIED


@pytest.mark.parametrize("role", ("input", "missing-potential", "rewritten-potential"))
def test_changed_source_invalidates_cached_result(tmp_path, monkeypatch, role):
    scf = role == "rewritten-potential"
    output = _output(tmp_path / "calc.out", scf=scf)
    source = tmp_path / ("calc.inp" if role == "input" else "Fe.pot_new")
    if role != "missing-potential":
        source.write_text("before")
    reads = []

    def parse(_cls, path, *, on_files_parsed=None):
        reads.append(path)
        cls = _SCF if scf else _DOS
        return cls(None, None, tmp_path, output_file=path,
                   input_file=source if role == "input" else None,
                   task_name="SCF" if scf else "DOS")

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    first = loader.load_file(output)
    assert loader.load_file(output) is first and len(reads) == 1
    assert ResultLoader().sources_are_current(first)
    if scf:
        option = first.files["converged"]
        assert option.attribution is FileAttribution.LIKELY
        assert first.file_is_current(source)
    source.write_text("replacement content")
    assert not ResultLoader().sources_are_current(first)
    if scf:
        assert option.attribution is FileAttribution.UNKNOWN
        assert option.attribution_evidence == "observed_version_changed"
        assert not option.is_current() and not first.file_is_current(source)
        with pytest.raises(HistoricalFileMismatchError):
            first.require_current_file(source)
    loader.file_operations.invalidate()
    second = loader.load_file(output)
    assert second is not first and len(reads) == 2
    assert ResultLoader().sources_are_current(second)
    if scf:
        assert second.files["converged"].attribution is FileAttribution.LIKELY


def test_companion_ignores_header_false_positive_and_tries_older(tmp_path, monkeypatch):
    potential = tmp_path / "Fe.pot_new"
    potential.write_text("current")
    consumer = _output(tmp_path / "dos.out", scf=False)
    correct = _output(tmp_path / "correct.out")
    misleading = _output(tmp_path / "misleading.out")
    conflicting = _output(tmp_path / "conflicting.out")
    for i, path in enumerate((correct, misleading, conflicting), 1):
        os.utime(path, ns=(i * 1_000_000_000,) * 2)

    class OtherSCF(_SCF):
        @property
        def potential_filename(self):
            return str(tmp_path / "other.pot_new")

    reads = []

    def parse(_cls, path, *, on_files_parsed=None):
        reads.append(Path(path).name)
        if Path(path) == consumer:
            kind = _DOS
        elif Path(path) == misleading:
            kind = OtherSCF
        else:
            kind = _SCF
        result = kind(None, None, tmp_path, output_file=path,
                      task_name="DOS" if kind is _DOS else "SCF")
        if Path(path) == conflicting:
            result.files.add_file("converged", "wrong.pot_new")
        return result

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    dos = loader.load_file(consumer)
    found = loader.companion_scf(dos)
    assert found is not None
    assert Path(found.path_to("output")) == correct.resolve()
    assert reads == ["dos.out", "conflicting.out", "misleading.out", "correct.out"]
    correct.unlink()
    loader = ResultLoader()
    assert loader.companion_scf(loader.load_file(consumer)) is None


def test_cached_unmatched_input_is_rediscovered_after_repair(tmp_path, monkeypatch):
    output = _output(tmp_path / "dos.out", scf=False)
    inp = tmp_path / "dos.inp"
    inp.write_text("invalid input")
    reads = []

    def parse_output(_cls, path, *, on_files_parsed=None):
        reads.append(path)
        result = _DOS(None, None, tmp_path, output_file=path, task_name="DOS")
        return result

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse_output))
    loader = ResultLoader()

    def parse_input(path):
        from ase2sprkkr.input_parameters.input_parameters import NativeInputError
        if inp.read_text() == "invalid input":
            raise NativeInputError("invalid input")
        from ase2sprkkr import InputParameters
        return InputParameters.create("DOS"), loader.file_operations.fingerprint(path)

    monkeypatch.setattr(loader.inputs, "parse", parse_input)
    first = loader.load_file(output)
    assert "input" not in first.files
    assert first.files["output"].observed_version.is_current()
    assert first.return_code is None
    assert loader.load_file(output) is first
    assert ResultLoader().sources_are_current(first)
    inp.write_text("repaired native input")
    assert not ResultLoader().sources_are_current(first)
    loader.file_operations.invalidate()
    second = loader.load_file(output)
    assert second is not first
    assert Path(second.path_to("input")) == inp
    assert len(reads) == 2
    assert loader.load_file(output) is second


def test_native_input_cache_and_loader_lifetime(tmp_path, monkeypatch):
    import gc
    import weakref
    from ase2sprkkr import InputParameters

    output = _output(tmp_path / "dos.out", scf=False)
    other_output = _output(tmp_path / "other.out", scf=False)
    inp = tmp_path / "dos.inp"
    parameters = InputParameters.create("DOS")
    parameters.CONTROL.DATASET = "original"
    inp.write_text(parameters.to_string(validate=False))
    reads = []
    original_read = InputParameters.from_file

    def read(_cls, path):
        reads.append(path)
        return original_read(path)

    def parse(_cls, path, *, on_files_parsed=None):
        result = _DOS(None, None, tmp_path, output_file=path, task_name="DOS")
        if on_files_parsed is not None:
            assert result.input_parameters is None
            on_files_parsed(result)
            assert result.input_parameters.CONTROL.DATASET() == parameters.CONTROL.DATASET()
        return result

    monkeypatch.setattr(InputParameters, "from_file", classmethod(read))
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    result = loader.load_file(output)
    other = loader.load_file(other_output)
    assert len(reads) == 1
    assert result.input_parameters_file == other.input_parameters_file == str(inp)
    assert result.input_parameters is not other.input_parameters
    assert "_input_cache" not in vars(result)
    other.input_parameters.CONTROL.DATASET = "private"
    assert result.input_parameters.CONTROL.DATASET() == "original"

    standalone = TaskResult.from_file(output)
    assert standalone is not result
    assert standalone.input_parameters is not result.input_parameters
    assert standalone.input_parameters_file == str(inp)
    assert standalone.input_parameters.CONTROL.DATASET() == "original"
    assert len(reads) == 2

    parameters.CONTROL.DATASET = "new"
    inp.write_text(parameters.to_string(validate=False))
    with pytest.raises(RuntimeError, match="Native input changed after parsing"):
        loader.load_file(_output(tmp_path / "third.out", scf=False))
    assert len(reads) == 2

    loader_ref = weakref.ref(loader)
    inputs_ref = weakref.ref(loader.inputs)
    del loader
    gc.collect()
    assert loader_ref() is None and inputs_ref() is None
    fresh = TaskResult.from_file(output)
    assert fresh.input_parameters.CONTROL.DATASET() == "new"
    assert result.input_parameters.CONTROL.DATASET() == standalone.input_parameters.CONTROL.DATASET() == "original"
    assert len(reads) == 3


@pytest.mark.parametrize("explicit", [False, True])
def test_file_operations_cache_is_shared_by_nested_import(tmp_path, monkeypatch, explicit):
    first = _output(tmp_path / "first.out", scf=False)
    second = _output(tmp_path / "second.out", scf=False)
    (tmp_path / "irrelevant.dat").write_bytes(b"skip")
    operations = FileOperations()
    loader = ResultLoader(file_operations=operations)
    assert loader.file_operations is loader.inputs._file_operations is operations

    scans, invalidations = [], []
    listdir = FileOperations.listdir
    invalidate = operations.invalidate

    def scan(self, directory, *, refresh=False):
        scans.append(Path(directory))
        return listdir(self, directory, refresh=refresh)

    def clear():
        invalidations.append(1)
        invalidate()

    monkeypatch.setattr(FileOperations, "listdir", scan)
    monkeypatch.setattr(operations, "invalidate", clear)
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(
        lambda cls, path, **kwargs: _DOS(None, None, tmp_path, output_file=path, task_name="DOS")
    ))
    if not explicit:
        batch = ResultLoader.load_directory(tmp_path)
        assert len(batch.results) == 2 and not batch.failures
        assert scans == [tmp_path]
        return
    missing = tmp_path / "missing.out"
    with loader._filesystem_batch():
        assert loader.find_outputs(tmp_path) == (first, second)
        batch = loader.load_files((first, missing, second))
        assert scans == [tmp_path]
    assert len(batch.results) == 2 and len(batch.failures) == 1
    assert batch.failures[0].path == missing
    assert all(result.task_name == "dos" for result in batch.results)
    assert loader.load_file(first) is batch.results[0]
    assert not invalidations
    third = _output(tmp_path / "third.out", scf=False)
    assert loader.find_outputs(tmp_path) == (first, second)
    operations.invalidate()
    assert loader.find_outputs(tmp_path) == (first, second, third)
    assert invalidations == [1]


def test_loader_rejects_stdout_rewritten_while_parsing(tmp_path, monkeypatch):
    path = _output(tmp_path / "task.out", scf=False)

    def parse(_cls, output, *, on_files_parsed=None):
        Path(output).write_text("changed during parsing")
        return _DOS(None, None, tmp_path, output_file=output, task_name="DOS")

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    with pytest.raises(RuntimeError, match="Output changed during parsing"):
        ResultLoader().load_file(path)


def test_native_input_changed_during_parse_is_not_cached(tmp_path, monkeypatch):
    from ase2sprkkr.outputs import result_loader as module

    native_input = tmp_path / "calculation.inp"
    native_input.write_text("old")
    loader = ResultLoader()

    def mutate(_cls, path):
        native_input.write_text("changed during read")
        return SimpleNamespace(task_name="SCF")

    monkeypatch.setattr(module.input_parameters.InputParameters, "from_file", classmethod(mutate))
    with pytest.raises(RuntimeError, match="Native input changed during parsing"):
        loader.inputs.parse(native_input)

    # The old fingerprint's failed parse must not conceal a repaired input.
    monkeypatch.setattr(
        module.input_parameters.InputParameters,
        "from_file",
        classmethod(lambda _cls, path: SimpleNamespace(task_name="SCF")),
    )
    assert loader.inputs.parse(native_input)[0].task_name == "SCF"


def test_file_index_refreshes_symlink_target_without_parent_change(tmp_path):
    root = tmp_path / "results"
    root.mkdir()
    target = tmp_path / "target"
    target.mkdir()
    link = root / "linked.out"
    try:
        link.symlink_to(target / "linked.out")
    except OSError:
        pytest.skip("Symlinks not supported")
    loader = ResultLoader()
    assert loader.find_outputs(root) == ()
    before = root.stat()

    _output(target / "linked.out", scf=False)
    assert root.stat().st_mtime_ns == before.st_mtime_ns
    assert loader.find_outputs(root) == (link,)


def test_native_input_cache_is_caller_scoped(tmp_path, monkeypatch):
    from ase2sprkkr.outputs import result_loader as module

    native_input = tmp_path / "native.inp"
    native_input.write_text("initial")
    loader = ResultLoader()
    parsed = []

    def parse(_cls, path):
        value = Path(path).read_text()
        parsed.append(value)
        return SimpleNamespace(task_name="DOS", value=value)

    monkeypatch.setattr(module.input_parameters.InputParameters, "from_file", classmethod(parse))
    assert loader.inputs.parse(native_input)[0].value == "initial"
    native_input.write_text("modified")
    # This is an intentional cache: no automatic stat or parse on repeat.
    assert loader.inputs.parse(native_input)[0].value == "initial"
    assert parsed == ["initial"]

    loader.file_operations.invalidate()
    assert loader.inputs.parse(native_input)[0].value == "modified"
    assert parsed == ["initial", "modified"]


def test_run_record_without_available_manifest_never_adopts_scf_potential(tmp_path, monkeypatch):
    potential = tmp_path / "Fe.pot_new"
    potential.write_text("potential")
    output = _output(tmp_path / "historical.out")

    def parse(_cls, path, *, on_files_parsed=None):
        result = _SCF(None, None, tmp_path, output_file=path, task_name="SCF")
        result.run_record = SimpleNamespace(files=None)
        return result

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    result = ResultLoader().load_file(output)
    option = result.files["converged"]
    assert option.attribution is FileAttribution.UNKNOWN
    assert not result.file_is_current(potential)


def test_source_validation_allows_unchanged_unavailable_optional_file(tmp_path, monkeypatch):
    from kkrunner.files import versions

    output = _output(tmp_path / "dos.out", scf=False)
    optional = tmp_path / "optional.pot"
    optional.write_text("potential")
    original_fingerprint = versions.file_fingerprint
    original_is_file = FileOperations.is_file

    def inaccessible(path):
        if Path(path) == optional:
            raise PermissionError(path)
        return original_fingerprint(path)

    def is_file(operations, path, **kwargs):
        if Path(path) == optional:
            raise PermissionError(path)
        return original_is_file(operations, path, **kwargs)

    monkeypatch.setattr(versions, "file_fingerprint", inaccessible)
    monkeypatch.setattr(FileOperations, "is_file", is_file)
    result = TaskResult(None, None, tmp_path, output_file=output, task_name="DOS")
    result.files.add_file("potential", str(optional))
    ResultLoader().associate_result(result)
    assert ResultLoader().sources_are_current(result)

    monkeypatch.setattr(versions, "file_fingerprint", original_fingerprint)
    monkeypatch.setattr(FileOperations, "is_file", original_is_file)
    assert not ResultLoader().sources_are_current(result)


@pytest.mark.parametrize("explicit_input", (True, False))
def test_input_rewrite_after_parse_cannot_adopt_new_version(tmp_path, monkeypatch, explicit_input):
    from ase2sprkkr.outputs import result_loader as module

    output = _output(tmp_path / "calc.out", scf=False)
    native_input = tmp_path / "calc.inp"
    native_input.write_text("original")
    monkeypatch.setattr(
        module.input_parameters.InputParameters, "from_file",
        classmethod(lambda cls, path: module.input_parameters.InputParameters.create("DOS")),
    )

    def parse(_cls, path, *, on_files_parsed):
        result = TaskResult(None, None, tmp_path, output_file=path,
                            input_file=native_input if explicit_input else None, task_name="DOS")
        on_files_parsed(result)
        assert result.files["input"].observed_version is not None
        native_input.write_text("replacement input")
        return result

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    with pytest.raises(RuntimeError, match="Native input changed after parsing"):
        ResultLoader().load_file(output)


@pytest.mark.parametrize("with_input", (False, True))
def test_unrelated_directory_entry_does_not_invalidate_result(tmp_path, monkeypatch, with_input):
    output = _output(tmp_path / "calc.out", scf=False)
    inp = tmp_path / "calc.inp"
    if with_input:
        from ase2sprkkr import InputParameters
        inp.write_text(InputParameters.create("DOS").to_string(validate=False))
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(
        lambda cls, path, **kwargs: TaskResult(None, None, tmp_path, output_file=path, task_name="DOS")
    ))
    loader = ResultLoader()
    result = loader.load_file(output)
    (tmp_path / "unrelated.dat").write_text("not a result source")
    loader.file_operations.invalidate()
    assert loader.load_file(output) is result
    assert ResultLoader().sources_are_current(result)


@pytest.mark.parametrize("error_type", (AttributeError, ValueError))
def test_input_discovery_propagates_programming_errors(tmp_path, monkeypatch, error_type):
    output = _output(tmp_path / "run.out", scf=False)
    native_input = tmp_path / "run.inp"
    native_input.write_text("external input")
    result = TaskResult(None, None, tmp_path, output_file=output,
                        input_file=native_input, task_name="DOS")
    loader = ResultLoader()

    def broken_parse(_path):
        raise error_type("broken parser contract")

    monkeypatch.setattr(loader.inputs, "parse", broken_parse)
    with pytest.raises(error_type, match="broken parser contract"):
        loader.associate_result(result)


def test_declared_output_enrichment_propagates_programming_errors(tmp_path, monkeypatch):
    from ase2sprkkr import InputParameters

    output = _output(tmp_path / "dos.out", scf=False)
    native_input = tmp_path / "dos.inp"
    native_input.write_text(InputParameters.create("DOS").to_string(validate=False))
    result = TaskResult(None, None, tmp_path, output_file=output,
                        input_file=native_input, task_name="DOS")

    def broken_enrichment(**kwargs):
        raise RuntimeError("broken output declarations")

    monkeypatch.setattr(result, "enrich_declared_output_files", broken_enrichment)
    with pytest.raises(RuntimeError, match="broken output declarations"):
        ResultLoader().associate_result(result)


@pytest.mark.parametrize("error_type", (AttributeError, ValueError))
def test_optional_potential_does_not_hide_programming_errors(tmp_path, error_type):
    class BrokenResult(TaskResult):
        @property
        def potential_filename(self):
            raise error_type("broken potential contract")

    output = _output(tmp_path / "dos.out", scf=False)
    result = BrokenResult(None, None, tmp_path, output_file=output, task_name="DOS")
    with pytest.raises(error_type, match="broken potential contract"):
        ResultLoader().associate_result(result)

def test_file_declarations_do_not_hide_registry_errors(tmp_path, monkeypatch):
    from ase2sprkkr import InputParameters
    from ase2sprkkr.outputs.file_provenance import task_file_declarations

    parameters = InputParameters.create("DOS")
    result = TaskResult(parameters, None, tmp_path, task_name="DOS")

    def broken_lookup(_self):
        raise RuntimeError("broken task registry")

    monkeypatch.setattr(InputParameters, "task_definition_required", broken_lookup)
    with pytest.raises(RuntimeError, match="broken task registry"):
        task_file_declarations(result)


def test_restored_historical_output_is_not_rehashed_on_cache_hit(tmp_path, monkeypatch):
    from kkrunner.files import versions

    output = _output(tmp_path / "calc.out", scf=False)
    recorded = FileVersion.capture(output, require_digest=True)
    data = output.read_bytes()
    replacement = tmp_path / "replacement"
    replacement.write_bytes(data)
    replacement.replace(output)
    result = TaskResult(None, None, tmp_path, output_file=output, task_name="DOS")
    result.file_manifest = FileManifest(
        stdout=FileEntry(str(output)), output_versions=(recorded,), captured_at="historical",
    )
    loader = ResultLoader()
    loader.associate_result(result)
    monkeypatch.setattr(versions, "file_digest", lambda path: pytest.fail("Cache hit hashed historical OUT"))
    assert ResultLoader().sources_are_current(result)
    output.write_text("changed")
    assert not ResultLoader().sources_are_current(result)


def test_historical_input_uses_manifest_even_when_missing(tmp_path, monkeypatch):
    output = _output(tmp_path / "calc.out", scf=False)
    original = tmp_path / "original.inp"
    original.write_text("historical input")
    captured = FileVersion.capture(original, require_digest=True)
    original.unlink()
    (tmp_path / "calc.inp").write_text("unrelated input")
    result = TaskResult(None, None, tmp_path, output_file=output, task_name="DOS")
    result.file_manifest = FileManifest(
        inputs=(FileEntry(str(original)),), input_versions=(captured,), captured_at="historical",
    )
    loader = ResultLoader()
    monkeypatch.setattr(loader, "_directory", lambda path: pytest.fail("Historical input discovery scanned directory"))
    loader.associate_result(result)
    assert Path(result.path_to("input")) == original
    assert result.input_parameters is None


@pytest.mark.parametrize("role", ("cache", "input", "output", "registered"))
def test_historical_cache_files_only_invalidate_when_used_by_result(tmp_path, role):
    output = _output(tmp_path / "calc.out", scf=False)
    auxiliary = tmp_path / "auxiliary.dat"
    auxiliary.write_text("original")
    captured = FileVersion.capture(auxiliary, require_digest=True)
    recorded = FileVersion.capture(output, require_digest=True)
    result = TaskResult(None, None, tmp_path, output_file=output, task_name="DOS")
    result.file_manifest = FileManifest(
        stdout=FileEntry(str(output)),
        input_versions=(captured,) if role == "input" else (),
        output_versions=(recorded, captured) if role == "output" else (recorded,),
        cache_versions=(captured,),
        captured_at="historical",
    )
    if role == "registered":
        result.files.add_file("auxiliary", str(auxiliary))

    ResultLoader().associate_result(result)
    assert ResultLoader().sources_are_current(result)
    auxiliary.write_text("changed auxiliary data")
    assert ResultLoader().sources_are_current(result) == (role == "cache")
    auxiliary.unlink()
    assert ResultLoader().sources_are_current(result) == (role == "cache")
