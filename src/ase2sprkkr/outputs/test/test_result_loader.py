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


@pytest.mark.parametrize("mode", ("newer", "tie", "unstable"))
def test_loader_indexes_only_out_and_identifies_overwritten_scf(tmp_path, monkeypatch, mode):
    potential = tmp_path / "Fe.pot_new"
    potential.write_text("current")
    first = _output(tmp_path / "older.out")
    second = _output(tmp_path / "newer.out")
    dos_output = _output(tmp_path / "dos.out", scf=False)
    other = _output(tmp_path / "other.out")
    other.write_bytes(other.read_bytes().replace(b"Fe.pot_new", b"Other.pot_new"))
    (tmp_path / "ignored.log").touch()
    os.utime(first, ns=(1_000_000_000, 1_000_000_000))
    os.utime(second, ns=((1_000_000_000 if mode == "tie" else 2_000_000_000),) * 2)

    reads = []

    def parse(_cls, path, *, on_files_parsed=None):
        reads.append(Path(path))
        cls = _DOS if Path(path).name == "dos.out" else _SCF
        return cls(None, None, tmp_path, output_file=path,
                   task_name="DOS" if cls is _DOS else "SCF")

    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    assert [p.name for p in loader.find_outputs(tmp_path)] == [
        "dos.out", "newer.out", "older.out", "other.out",
    ]
    real_open = Path.open
    probes = []
    def observe(path, *args, **kwargs):
        probes.append(path)
        return real_open(path, *args, **kwargs)
    with monkeypatch.context() as patch:
        patch.setattr(Path, "open", observe)
        assert loader.scf_claims(tmp_path, potential) == (second, first)
        assert loader.scf_claims(tmp_path, tmp_path / "Other.pot_new") == (other,)
        assert not loader.scf_claims(tmp_path, tmp_path / "absent.pot_new")
        assert sorted(probes) == sorted((first, second, dos_output, other))
    if mode == "unstable":
        from ase2sprkkr.outputs import result_loader
        probe = result_loader.probe_scf_output
        other.write_bytes(other.read_bytes() + b"\n")

        def mutate(path, **kwargs):
            result = probe(path, **kwargs)
            if path == other:
                other.write_bytes(other.read_bytes() + b"\n")
            return result
        monkeypatch.setattr(result_loader, "probe_scf_output", mutate)
    batch = loader.load_files((first, second, dos_output))
    assert not batch.failures
    older, newer, dos = batch.results
    if mode != "newer":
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
    _output(dos_output)
    os.utime(dos_output, ns=(3_000_000_000, 3_000_000_000))
    assert newer.files["converged"].is_current()
    reimported = ResultLoader().load_file(second)
    assert reimported.files["converged"].attribution is FileAttribution.NOT_THIS_RESULT
    assert reimported.files["converged"].attributed_to == dos_output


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


@pytest.mark.parametrize("scf", (True, False))
def test_explicit_import_observes_new_files_without_rewriting_history(tmp_path, monkeypatch, scf):
    output = _output(tmp_path / "run.out", scf=scf)
    path = tmp_path / "Fe.pot_new"
    if scf:
        path.write_text("before")
    loader = ResultLoader()
    kind = _SCF if scf else _DOS
    role = "converged" if scf else "potential"
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(
        lambda cls, filename, **kw: kind(None, None, tmp_path, output_file=filename,
                                         task_name="SCF" if scf else "DOS")))
    first = loader.load_file(output)
    manifest = first.file_manifest
    assert first.files[role].observed_version is None
    path.write_text("replacement bytes")
    assert not first.file_is_current(path)
    assert "open_unverified" in first.files[role].actions()
    second = loader.load_file(output)
    assert second is not first and first.file_manifest is manifest
    assert second.files[role].is_current()
    assert second.files[role].observed_version is None
    if scf:
        assert second.files[role].attribution is FileAttribution.LIKELY


@pytest.mark.parametrize("task,suffix,explicit", [
    ("DOS", ".inp", True), ("ARPES", ".in", False), ("ARPES", ".inp", False)])
def test_imported_parameters_cache_lifetime_and_isolation(tmp_path, monkeypatch, task, suffix, explicit):
    import gc
    import weakref
    from ase2sprkkr import InputParameters
    output = _output(tmp_path / "dos.out", scf=False)
    inp = output.with_suffix(suffix)
    parameters = InputParameters.create(task)
    parameters.CONTROL.POTFIL = "Fe.pot"
    parameters.CONTROL.DATASET = "original"
    inp.write_text(parameters.to_string(validate=False))
    read = InputParameters.from_file
    calls = []

    def observe(cls, filename, **kwargs):
        calls.append(filename)
        return read(filename, **kwargs)

    def parse(_cls, path, *, on_files_parsed):
        result = _DOS(None, None, tmp_path, output_file=path, task_name=task,
                      input_file=inp if explicit else None)
        assert result.known_input_parameters is None
        on_files_parsed(result)
        assert result.input_parameters.CONTROL.DATASET() == parameters.CONTROL.DATASET()
        return result

    monkeypatch.setattr(InputParameters, "from_file", classmethod(observe))
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    loader = ResultLoader()
    if explicit:
        from ase2sprkkr.input_parameters.input_parameters import NativeInputError

        inp.write_text("TASK\n  TASK=INVALID_TASK_SELECTOR\n")
        for name in (output.name, "another.out"):
            guessed = loader.associate_result(TaskResult(None, None, tmp_path, output_file=name, task_name=task))
            assert guessed.input_parameters is None and guessed.input_parameters_file is None
        assert len(calls) == 1
        with pytest.raises(NativeInputError):
            _ = TaskResult(None, None, tmp_path, input_file=inp).input_parameters
        inp.write_text(parameters.to_string(validate=False))
        calls.clear()
    result = loader.load_file(output)
    manifest = result.file_manifest
    assert result.files["input"].observed_version is None
    other = _DOS(None, None, tmp_path, output_file=output, task_name=task)
    assert other.input_parameters_file is None
    assert loader.associate_result(other) is other
    assert len(calls) == 1
    assert result is not other
    assert result.input_parameters is not other.input_parameters
    first = TaskResult.from_file(output)
    assert len(calls) == 2
    for imported in (result, other, first):
        assert imported.input_parameters_file == str(inp)
        assert imported.input_parameters.CONTROL.DATASET() == "original"
        assert imported.input_parameters.task_name == task
    other.input_parameters.CONTROL.DATASET = "changed"
    assert result.input_parameters.CONTROL.DATASET() == "original"

    parameters.CONTROL.DATASET = "replaced-by-new-content"
    inp.write_text(parameters.to_string(validate=False))
    assert not result.files["input"].is_current()
    assert "open_unverified" in result.files["input"].actions()
    fresh = loader.load_file(output)
    assert fresh is not result and result.file_manifest is manifest
    assert fresh.files["input"].is_current() and fresh.files["input"].observed_version is None
    assert fresh.input_parameters.CONTROL.DATASET() == "replaced-by-new-content"
    assert len(calls) == 3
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
    new = _output(root / "new.out", scf=False)
    assert loader.find_outputs(root) == (link, new)
    pot = root / "Fe.pot_new"
    pot.symlink_to(target / "first.pot")
    _output(new)
    assert loader.scf_claims(root, target / "first.pot") == (new,)
    pot.unlink()
    pot.symlink_to(target / "second.pot")
    assert loader.scf_claims(root, target / "second.pot") == (new,)


@pytest.mark.parametrize("changed", ("stdout", "explicit_input", "inferred_input", "before_input", "during_input"))
def test_rewrite_cannot_adopt_new_version(tmp_path, monkeypatch, changed):
    from ase2sprkkr import InputParameters

    output = _output(tmp_path / "calc.out", scf=False)
    native_input = tmp_path / "calc.inp"
    native_input.write_text("original")
    loader = ResultLoader()
    parameters = InputParameters.create("DOS")
    parameters.CONTROL.DATASET = "Fe"
    parameters.CONTROL.POTFIL = "Fe.pot"
    early = changed in {"before_input", "during_input"}

    def change():
        native_input.write_text("replacement bytes")

    def read(cls, path):
        if changed == "during_input":
            change()
        return parameters

    def parse(_cls, path, *, on_files_parsed):
        result = TaskResult(None, None, tmp_path, output_file=path,
                            input_file=None if changed == "inferred_input" else native_input, task_name="DOS")
        if changed != "stdout":
            on_files_parsed(result)
            assert result.files["input"].observed_version is not None
        if changed == "stdout":
            output.write_text("replacement bytes")
        elif not early:
            change()
        return result

    if changed == "before_input":
        read_selected = loader._parse_input
        def read_after_change(path, identity):
            change()
            return read_selected(path, identity)
        monkeypatch.setattr(loader, "_parse_input", read_after_change)
    monkeypatch.setattr(InputParameters, "from_file", classmethod(read))
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(parse))
    with pytest.raises(RuntimeError, match="Native input changed during parsing" if early else "File changed after parsing"):
        loader.load_file(output)
    if early:
        # A failed observation cannot conceal the newly selected, stable input.
        monkeypatch.setattr(InputParameters, "from_file", classmethod(lambda cls, path: parameters))
        if changed == "before_input":
            monkeypatch.setattr(loader, "_parse_input", read_selected)
        assert loader.load_file(output).input_parameters.task_name == "DOS"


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
        atoms = None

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
