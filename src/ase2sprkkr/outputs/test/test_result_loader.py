"""ResultLoader discovery, caching and per-file provenance."""
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from kkrunner.files import FileEntry, FileManifest, FileOperations, FileVersion, OutputFiles
from ase2sprkkr.outputs import FileAttribution, ResultLoader
from ase2sprkkr.outputs.task_result import TaskResult


@pytest.mark.parametrize("historical, registered", [(False, True), (True, True), (True, False)])
def test_association_uses_already_registered_converged_file(tmp_path, historical, registered):
    class ParsedSCF(TaskResult):
        produces_potential = True

        @property
        def potential_filename(self):
            if registered:
                pytest.fail("A registered potential does not need to be inferred again")
            return str(potential)

    output = tmp_path / "run.out"
    potential = tmp_path / "Fe.pot_new"
    output.write_text("parsed")
    potential.write_text("potential")
    result = ParsedSCF(None, None, tmp_path, output_file=output, task_name="SCF")
    if registered:
        result.files.add_file("converged", potential)
    if historical:
        result.run_record = SimpleNamespace(files=None)
    ResultLoader().associate_result(result)
    assert result.files["converged"].is_current() is not historical
    if historical:
        assert result.files["converged"].attribution is FileAttribution.UNKNOWN
        assert not result.file_is_current(potential)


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


@pytest.mark.parametrize("tie", (False, True))
def test_loader_indexes_only_out_and_identifies_overwritten_scf(tmp_path, monkeypatch, tie):
    potential = tmp_path / "Fe.pot_new"
    potential.write_text("current")
    first = _output(tmp_path / "older.out")
    second = _output(tmp_path / "newer.out")
    _output(tmp_path / "dos.out", scf=False)
    (tmp_path / "ignored.log").touch()
    os.utime(first, ns=(1_000_000_000, 1_000_000_000))
    os.utime(second, ns=((1_000_000_000 if tie else 2_000_000_000),) * 2)

    reads = []

    def parse(_cls, path, *, on_files_parsed=None):
        reads.append(Path(path))
        cls = _DOS if Path(path).name == "dos.out" else _SCF
        return cls(None, None, tmp_path, output_file=path,
                   task_name="DOS" if cls is _DOS else "SCF")

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    assert [p.name for p in loader.find_outputs(tmp_path)] == [
        "dos.out", "newer.out", "older.out",
    ]
    batch = loader.load_files((first, second, tmp_path / "dos.out"))
    assert not batch.failures
    older, newer, dos = batch.results
    if tie:
        assert all(r.files["converged"].attribution is FileAttribution.UNKNOWN for r in (older, newer))
        assert loader.companion_scf(dos) is None
        return
    assert older.files["converged"].attribution is FileAttribution.NOT_THIS_RESULT
    assert older.files["converged"].attributed_to == second.resolve()
    assert older.files["converged"].attribution_evidence == "newer_scf_stdout"
    assert older.files["converged"].recorded_version is None
    rejected = next(entry for entry in older.file_manifest.outputs.entries
                    if entry.local_path == str(potential))
    assert rejected.version is None and rejected.availability_state == "skipped"
    assert newer.files["converged"].attribution_details() == (FileAttribution.LIKELY, "import_manifest")
    assert dos.files["potential"].attribution is FileAttribution.LIKELY
    with pytest.raises(OSError, match="Result file"):
        older.require_current_file(potential)
    companion = loader.companion_scf(dos)
    assert companion.output_file == newer.output_file
    assert companion.files["converged"].is_current()
    assert len(reads) == 4


def test_scf_claims_reuse_observed_potfil_across_queries(tmp_path, monkeypatch):
    first = _output(tmp_path / "first.out")
    second = _output(tmp_path / "second.out")
    second.write_bytes(second.read_bytes().replace(b"Fe.pot_new", b"Other.pot_new"))
    _output(tmp_path / "dos.out", scf=False)
    real_open = Path.open
    reads = []

    def observe(path, *args, **kwargs):
        reads.append(path)
        return real_open(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", observe)
    loader = ResultLoader()
    assert loader.scf_claims(tmp_path, tmp_path / "Fe.pot_new") == (first,)
    assert loader.scf_claims(tmp_path, tmp_path / "Other.pot_new") == (second,)
    assert loader.scf_claims(tmp_path, tmp_path / "absent.pot_new") == ()
    assert sorted(reads) == sorted((first, second, tmp_path / "dos.out"))


def test_historical_hash_is_stronger_than_mtime_heuristic(tmp_path, monkeypatch):
    potential = tmp_path / "Fe.pot_new"
    potential.write_text("original")
    old = _output(tmp_path / "old.out")
    new = _output(tmp_path / "new.out")
    os.utime(old, ns=(1_000_000_000, 1_000_000_000))
    os.utime(new, ns=(2_000_000_000, 2_000_000_000))
    version = FileVersion.capture(potential, strict=True)

    def parse(_cls, path, *, on_files_parsed=None):
        result = _SCF(None, None, tmp_path, output_file=path, task_name="SCF")
        if Path(path) == old:
            result.run_record = SimpleNamespace(
                files=FileManifest(outputs=OutputFiles(
                    declarations=None,
                members=(FileEntry(path, version=FileVersion.capture(path)),
                         FileEntry(potential, version=version)),
                stdout_index=0, captured_at="historical",
                ))
            )
            result.files.add_file("converged", potential)
        return result

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    old_result = loader.load_file(old)
    option = old_result.files["converged"]
    assert option.attribution is FileAttribution.VERIFIED
    assert option.recorded_version == version
    potential.write_text("overwritten")
    # Querying the existing result must not keep claiming VERIFIED bytes.
    assert option.attribution is FileAttribution.NOT_THIS_RESULT
    assert option.attribution_evidence == "recorded_version_changed"
    replacement = tmp_path / "replacement"
    replacement.write_text("original")
    replacement.replace(potential)
    assert loader.associate_result(old_result) is old_result
    assert option.attribution is FileAttribution.VERIFIED


@pytest.mark.parametrize("tie, registered", [(False, False), (True, False), (False, True)])
def test_companion_ignores_header_false_positive_and_tries_older(tmp_path, monkeypatch, tie, registered):
    potential = tmp_path / "Fe.pot_new"
    potential.write_text("current")
    consumer = _output(tmp_path / "dos.out", scf=False)
    correct = _output(tmp_path / "correct.out")
    misleading = _output(tmp_path / "misleading.out")
    os.utime(correct, ns=(1_000_000_000, 1_000_000_000))
    os.utime(misleading, ns=(2_000_000_000, 2_000_000_000))
    if tie:
        tied = _output(tmp_path / "tied.out")
        os.utime(tied, ns=(1_000_000_000, 1_000_000_000))

    class OtherSCF(_SCF):
        @property
        def potential_filename(self):
            return str(tmp_path / "other.pot_new")

    reads = []

    def parse(_cls, path, *, on_files_parsed=None):
        reads.append(Path(path).name)
        if Path(path) == consumer:
            kind = _DOS
        elif Path(path) == misleading and not registered:
            kind = OtherSCF
        else:
            kind = _SCF
        result = kind(None, None, tmp_path, output_file=path,
                      task_name="DOS" if kind is _DOS else "SCF")
        if registered and Path(path) == misleading:
            result.files.add_file("converged", "wrong.pot_new")
        return result

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    dos = loader.load_file(consumer)
    found = loader.companion_scf(dos)
    if tie:
        assert found is None
        assert reads == ["dos.out", "misleading.out"]
    else:
        assert Path(found.path_to("output")) == correct.resolve()
        assert reads == ["dos.out", "misleading.out", "correct.out"]


@pytest.mark.parametrize("source", ("input", "invalid_input", "potential", "late_potential"))
def test_explicit_import_observes_new_files_without_rewriting_history(tmp_path, monkeypatch, source):
    from ase2sprkkr import InputParameters
    from ase2sprkkr.input_parameters.input_parameters import NativeInputError

    input_case = source in ("input", "invalid_input")
    scf = source == "potential"
    output = _output(tmp_path / "run.out", scf=scf)
    path = tmp_path / ("run.inp" if input_case else "Fe.pot_new")
    if source != "late_potential":
        path.write_text("before")
    loader = ResultLoader()
    reads = []

    def parse(_cls, filename, *, on_files_parsed=None):
        reads.append(filename)
        kind = _SCF if scf else TaskResult if source == "input" else _DOS
        result = kind(None, None, tmp_path, output_file=filename,
                      input_file=path if source == "input" else None,
                      task_name="SCF" if scf else "DOS")
        on_files_parsed(result)
        return result

    def parse_input(filename):
        if source == "invalid_input" and path.read_text() == "before":
            raise NativeInputError("invalid input")
        return InputParameters.create("DOS"), loader.file_operations.fingerprint(filename)

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    monkeypatch.setattr(loader, "_parse_input", parse_input)
    first = loader.load_file(output)
    manifest = first.file_manifest
    role = "input" if input_case else "converged" if scf else "potential"
    if source == "invalid_input":
        assert role not in first.files
    else:
        assert first.files[role].observed_version is None
    path.write_text("replacement bytes")
    if role in first.files:
        assert not first.files[role].is_current()
        assert "open_unverified" in first.files[role].actions()
    loader.file_operations.invalidate()
    second = loader.load_file(output)
    assert second is not first
    assert len(reads) == 2
    assert first.file_manifest is manifest
    assert second.files[role].is_current()
    assert second.files[role].observed_version is None
    if scf:
        assert second.files[role].attribution is FileAttribution.LIKELY
        assert not first.file_is_current(path)


def test_imported_parameters_cache_lifetime_and_isolation(tmp_path, monkeypatch):
    import gc
    import weakref
    from ase2sprkkr import InputParameters
    from ase2sprkkr.outputs.result_loader import _FileChangedDuringReadError

    output = _output(tmp_path / "dos.out", scf=False)
    inp = tmp_path / "dos.inp"
    parameters = InputParameters.create("DOS")
    parameters.CONTROL.POTFIL = "Fe.pot"
    parameters.CONTROL.DATASET = "original"
    inp.write_text(parameters.to_string(validate=False))
    read = InputParameters.from_file
    calls = []

    def observe(cls, filename, **kwargs):
        calls.append(filename)
        return read(filename, **kwargs)

    def parse(_cls, path, *, on_files_parsed):
        result = _DOS(None, None, tmp_path, output_file=path, task_name="DOS")
        assert result.input_parameters is None
        on_files_parsed(result)
        assert result.input_parameters.CONTROL.DATASET() == parameters.CONTROL.DATASET()
        return result

    monkeypatch.setattr(InputParameters, "from_file", classmethod(observe))
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    result, other = loader.load_file(output), loader.load_file(output)
    assert len(calls) == 1
    assert result is not other
    assert result.input_parameters is not other.input_parameters
    first = TaskResult.from_file(output)
    assert len(calls) == 2
    for imported in (result, other, first):
        assert imported.input_parameters_file == str(inp)
        assert imported.input_parameters.CONTROL.DATASET() == "original"
    other.input_parameters.CONTROL.DATASET = "changed"
    assert result.input_parameters.CONTROL.DATASET() == "original"

    parameters.CONTROL.DATASET = "replaced-by-new-content"
    inp.write_text(parameters.to_string(validate=False))
    with pytest.raises(_FileChangedDuringReadError, match="File changed after parsing"):
        loader.associate_result(TaskResult(None, None, tmp_path, output_file=output, task_name="DOS"))
    assert len(calls) == 2
    fresh = TaskResult.from_file(output)
    assert fresh.input_parameters.CONTROL.DATASET() == "replaced-by-new-content"
    loader.file_operations.invalidate()
    assert loader._parse_input(inp)[0].CONTROL.DATASET() == "replaced-by-new-content"
    assert len(calls) == 4
    loader_ref = weakref.ref(loader)
    del loader
    gc.collect()
    assert loader_ref() is None
    assert result.input_parameters.CONTROL.DATASET() == "original"


@pytest.mark.parametrize(("task", "native_task", "matches"), (
    ("BSFEK", "BSF", True), ("BSFKK", "BSF", True),
    ("SCF", "DOS", False),
))
def test_native_input_is_available_after_files_header(tmp_path, monkeypatch, task, native_task, matches):
    from ase2sprkkr import InputParameters

    output = _output(tmp_path / "dos.out", scf=False)
    native_input = tmp_path / "dos.inp"
    parameters = InputParameters.create(task)
    parameters.CONTROL.POTFIL = "Fe.pot"
    parameters.CONTROL.DATASET = "prepared"
    native_input.write_text(parameters.to_string(validate=False))
    observed = []

    def parse(_cls, path, *, on_files_parsed=None):
        result = _DOS(None, None, tmp_path, output_file=path, task_name=native_task)
        assert result.input_parameters is None
        assert on_files_parsed is not None
        on_files_parsed(result)
        observed.append(result.input_parameters.CONTROL.DATASET() if matches else result.input_parameters)
        return result

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    result = ResultLoader().load_file(output)
    assert observed == ["prepared" if matches else None]
    assert result.input_parameters_file == (str(native_input) if matches else None)
    assert result.task_name == (task if matches else native_task).lower()


def test_nested_import_reuses_caller_cache_and_scans_candidates_once(tmp_path, monkeypatch):
    first = _output(tmp_path / "first.out", scf=False)
    second = _output(tmp_path / "second.out", scf=False)
    for name in ("ambiguous.inp", "ambiguous.in", "irrelevant.dat", "large.pot"):
        (tmp_path / name).touch()
    operations = FileOperations()
    loader = ResultLoader(file_operations=operations)
    scans, examined = [], []
    original_listdir, original_is_file = operations.listdir, operations.is_file

    def listdir(directory, **kwargs):
        scans.append(Path(directory))
        return original_listdir(directory, **kwargs)

    def is_file(path, **kwargs):
        examined.append(Path(path).name)
        return original_is_file(path, **kwargs)

    def parse(cls, path, *, on_files_parsed):
        result = _DOS(None, None, tmp_path, output_file=path, task_name="DOS")
        on_files_parsed(result)
        return result

    monkeypatch.setattr(operations, "listdir", listdir)
    monkeypatch.setattr(operations, "is_file", is_file)
    invalidate = operations.invalidate
    monkeypatch.setattr(operations, "invalidate", lambda: pytest.fail("Caller cache discarded"))
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    missing = tmp_path / "missing.out"
    batch = loader.load_files(path for path in (first, missing, second))
    assert len(batch.results) == 2 and len(batch.failures) == 1
    assert batch.failures[0].path == missing
    assert all(result.task_name == "dos" and result.input_parameters is None for result in batch.results)
    assert scans == [tmp_path]
    candidates = [name for name in examined if name != missing.name]
    assert sorted(candidates) == ["ambiguous.in", "ambiguous.inp", "first.out", "second.out"]
    assert loader.load_file(first) is not batch.results[0]
    third = _output(tmp_path / "third.out", scf=False)
    assert loader.find_outputs(tmp_path) == (first, second)
    monkeypatch.setattr(operations, "invalidate", invalidate)
    operations.invalidate()
    assert loader.find_outputs(tmp_path) == (first, second, third)


def test_native_input_changed_during_parse_is_not_cached(tmp_path, monkeypatch):
    from ase2sprkkr.outputs import result_loader as module

    native_input = tmp_path / "calculation.inp"
    native_input.write_text("old")
    loader = ResultLoader()

    def mutate(_cls, path):
        native_input.write_text("changed during read")
        return module.input_parameters.InputParameters.create("SCF")

    monkeypatch.setattr(module.input_parameters.InputParameters, "from_file", classmethod(mutate))
    with pytest.raises(RuntimeError, match="Native input changed during parsing"):
        loader._parse_input(native_input)

    # The old fingerprint's failed parse must not conceal a repaired input.
    monkeypatch.setattr(
        module.input_parameters.InputParameters,
        "from_file",
        classmethod(lambda _cls, path: module.input_parameters.InputParameters.create("SCF")),
    )
    assert loader._parse_input(native_input)[0].task_name == "SCF"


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


def test_scf_ownership_is_recomputed_only_on_explicit_import(tmp_path, monkeypatch):
    (tmp_path / "Fe.pot_new").write_text("current potential")
    output = _output(tmp_path / "first.out")
    competitor = _output(tmp_path / "later.out", scf=False)
    os.utime(output, ns=(1_000_000_000, 1_000_000_000))
    os.utime(competitor, ns=(2_000_000_000, 2_000_000_000))
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(
        lambda cls, path, **kwargs: _SCF(None, None, tmp_path, output_file=path, task_name="SCF")
    ))
    first = ResultLoader().load_file(output)
    _output(competitor)
    os.utime(competitor, ns=(3_000_000_000, 3_000_000_000))
    assert first.files["converged"].is_current()
    second = ResultLoader().load_file(output)
    assert second.files["converged"].attribution is FileAttribution.NOT_THIS_RESULT
    assert second.files["converged"].attributed_to == competitor


@pytest.mark.parametrize("changed", ("stdout", "explicit_input", "inferred_input"))
def test_rewrite_after_parse_cannot_adopt_new_version(tmp_path, monkeypatch, changed):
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
                            input_file=native_input if changed == "explicit_input" else None, task_name="DOS")
        if changed != "stdout":
            on_files_parsed(result)
            assert result.files["input"].observed_version is not None
        (output if changed == "stdout" else native_input).write_text("replacement bytes")
        return result

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    with pytest.raises(RuntimeError, match="File changed after parsing"):
        ResultLoader().load_file(output)


@pytest.mark.parametrize("stage,error_type", [
    ("input", AttributeError), ("input", ValueError),
    ("potential", AttributeError), ("potential", ValueError),
    ("enrichment", RuntimeError), ("registry", RuntimeError),
])
def test_association_propagates_programming_errors(tmp_path, monkeypatch, stage, error_type):
    from ase2sprkkr import InputParameters
    from ase2sprkkr.outputs import result_loader
    from ase2sprkkr.outputs.file_provenance import task_file_declarations

    error = error_type("broken contract")

    def fail(*args, **kwargs):
        raise error

    loader = ResultLoader()
    parameters = InputParameters.create("DOS")
    result = TaskResult(parameters if stage == "registry" else None, None, tmp_path,
                        task_name="DOS")
    if stage == "registry":
        monkeypatch.setattr(InputParameters, "task_definition_required", fail)
        operation = lambda: task_file_declarations(result)
    else:
        output = _output(tmp_path / "run.out", scf=False)
        native = tmp_path / "run.inp"
        if stage != "potential":
            native.write_text(parameters.to_string(validate=False))
        result = TaskResult(None, None, tmp_path, output_file=output,
                            input_file=native if stage != "potential" else None, task_name="DOS")
        if stage == "input":
            monkeypatch.setattr(loader, "_parse_input", fail)
        elif stage == "enrichment":
            monkeypatch.setattr(result_loader, "register_declared_result_files", fail)
        else:
            monkeypatch.setattr(TaskResult, "potential_filename", property(fail))
        operation = lambda: loader.associate_result(result)
    with pytest.raises(error_type) as caught:
        operation()
    assert caught.value is error


@pytest.mark.parametrize("observed_first", (True, False))
def test_import_preserves_earlier_observation_across_parser_aliases(tmp_path, observed_first):
    from ase2sprkkr.outputs import FileAttribution

    path = tmp_path / "source.dat"
    path.write_text("original")
    observed = FileVersion.capture(path, digest=False)
    path.write_text("replacement")
    result = TaskResult(None, None, tmp_path, task_name="DOS")
    for name in (("parsed", "alias") if observed_first else ("alias", "parsed")):
        item = result.files.add_file(name, path)
        if name == "parsed":
            item.set_attribution(FileAttribution.LIKELY, observed_version=observed)

    with pytest.raises(RuntimeError, match="File changed after parsing"):
        ResultLoader().associate_result(result)
    assert result.file_manifest is None


@pytest.mark.parametrize("changed", ["primary", "host"])
def test_raw_potential_cache_replaces_old_version(tmp_path, monkeypatch, changed):
    import gc
    import weakref
    from ase2sprkkr import Potential

    primary, host = tmp_path / "source.pot", tmp_path / "host.pot"
    primary.write_text("first")
    host.write_text("host")
    class Parsed:
        def __init__(self, path, host):
            self.contents = Path(path).read_text()
            self.host = host

    monkeypatch.setattr(Potential, "from_file", classmethod(
        lambda cls, path, **kwargs: Parsed(path, kwargs.get("host"))))

    loader = ResultLoader()
    observations = []
    fingerprint = loader.file_operations.fingerprint

    def observe(path, *, refresh=False):
        if refresh:
            observations.append(Path(path))
        return fingerprint(path, refresh=refresh)

    monkeypatch.setattr(loader.file_operations, "fingerprint", observe)
    old = weakref.ref(loader.potential(primary, host=host))
    assert old().contents == "first"
    assert observations == [primary, host]

    (primary if changed == "primary" else host).write_text("second version")
    new = loader.potential(primary, host=host)
    assert new.contents == primary.read_text()
    assert new.host.contents == host.read_text()
    gc.collect()
    assert old() is None
    assert observations == [primary, host] * 2
