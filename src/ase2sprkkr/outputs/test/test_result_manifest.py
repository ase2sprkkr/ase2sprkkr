"""Build manifests from parsed SPR-KKR file roles without a live execution."""
from pathlib import Path

import pytest

from kkrunner.files import FileManifest, FileState, FileVersion
from ase2sprkkr.outputs import ResultLoader, TaskResult


@pytest.mark.parametrize("present,digest_only", [(False, True), (True, False)])
def test_manifest_captures_native_files_and_preserves_original_version(tmp_path, present, digest_only):
    out = tmp_path / "run.out"
    out.write_text("OUT")
    inputs = {"run.inp", "start.pot"}
    outputs = {"start.pot_new", "run_DOS.dos"}
    result = TaskResult(None, None, tmp_path, output_file=out, task_name="SCF")
    for role, name in (("input_alias", "run.inp"), ("potential_alias", "start.pot"),
                       ("input", "run.inp"), ("potential", "start.pot"),
                       ("converged", "start.pot_new"), ("DOS", "run_DOS.dos"),
                       ("spectrum", "spectrum[1].dos")):
        result.files.add_file(role, name)
    for name in (inputs | outputs if present else set()) | {
        "other.out", "spectrum[1].dos", "spectrum1.dos",
    }:
        (tmp_path / name).write_text(name)
    version = FileVersion.capture(out, strict=True)
    evidence = FileVersion(None, version.digest) if digest_only else version
    loader = ResultLoader()
    manifest = loader.associate_result(result, output_version=evidence).file_manifest
    assert isinstance(manifest, FileManifest)
    assert manifest.input_path == str(tmp_path / "run.inp")
    assert manifest.outputs.stdout.local_path == str(out)
    assert manifest.outputs.stdout.version == version
    if not digest_only:
        assert manifest.outputs.stdout.version is version
    assert {Path(entry.local_path).name for entry in manifest.inputs} == (inputs if present else set())
    always = {"run.out", "spectrum[1].dos"}
    assert {Path(entry.local_path).name for entry in manifest.outputs.entries} == always | outputs
    assert {Path(path).name for path in manifest.outputs.versions_by_path()} == always | (outputs if present else set())
    if present:
        assert manifest.input.version.is_current(manifest.input.local_path)
    else:
        assert manifest.input is None
    assert manifest.outputs.state is FileState.CURRENT

    out.write_text("overwritten")
    assert loader.associate_result(result).file_manifest is manifest
    assert result.files["output"].recorded_version == version
    assert not result.files["output"].is_current()
    assert manifest.outputs.state is FileState.OVERWRITTEN


def test_task_cache_pattern_and_shape_function_origin(tmp_path):
    from ase2sprkkr import InputParameters

    parameters = InputParameters.create("SCF")
    parameters.CONTROL.DATASET = "Fe"
    parameters.CONTROL.POTFIL = "Fe.pot"
    files = parameters.output_files(tmp_path)
    assert tuple(map(str, files)) == (str(tmp_path / "Fe.pot_new"), str(tmp_path / "*_SCFSTART.dos"))
    assert not files[0].optional and files[1].optional
    assert not parameters.result_files(tmp_path)
    parameters.SCF.FULLPOT = True
    parameters.CONTROL.SFNFIL = "Fe.sfn"
    assert tuple(map(str, parameters.cache_files(tmp_path))) == (str(tmp_path / "Fe.sfn"),)
    out = tmp_path / "run.out"
    out.write_text("output")
    dos = tmp_path / "Fe_SCFSTART.dos"
    dos.write_text("startup DOS")
    shape = tmp_path / "Fe.sfn"
    shape.write_text("shape")
    (tmp_path / "Fe.pot_new").write_text("converged potential")

    def snapshot(*, generated=None):
        result = TaskResult(parameters, None, tmp_path, output_file=out, task_name="SCF")
        result.files.add_file("potential-new", "Fe.pot_new")
        if generated is not None:
            result.files.add_file("SFN", shape.name, "sfn")
            result.sfn_generated = generated
        return ResultLoader().associate_result(result)

    result = snapshot()
    assert {"potential-new", "output"} <= set(result.output_values)
    assert not result.result_values
    manifest = result.file_manifest
    assert {Path(cache.local_path).name for cache in manifest.outputs.caches} == {shape.name}
    assert all(cache.version.is_current(shape) for cache in manifest.outputs.caches)
    expected = {"run.out", "Fe.pot_new"}
    assert {Path(entry.local_path).name for entry in manifest.outputs.entries} == expected | {dos.name}
    optional = next(entry for entry in manifest.outputs.entries if entry.local_path == str(dos))
    assert optional.optional and optional.kind == "file" and optional.version.is_current(dos)
    assert result.files[dos.name].file_type == "dos"
    dos.unlink()
    assert {Path(entry.local_path).name for entry in snapshot().file_manifest.outputs.entries} == expected
    for fullpot in (True, False):
        parameters.SCF.FULLPOT = fullpot
        for generated in (True, False):
            manifest = snapshot(generated=generated).file_manifest
            assert (str(shape) in {entry.local_path for entry in manifest.inputs}) is not generated
            assert (str(shape) in {entry.local_path for entry in manifest.outputs.entries}) is generated
            assert all(cache.local_path != str(shape) for cache in manifest.outputs.caches)


@pytest.mark.parametrize("task, cache_name", [("XAS", "Fe_XAS.tau.dir"), ("BSFEK", "Fe_BLOCHSF.tau.dir")])
def test_internal_tau_cache_stays_in_manifest_not_result_actions(tmp_path, task, cache_name, monkeypatch):
    from ase2sprkkr import InputParameters

    parameters = InputParameters.create(task)
    parameters.CONTROL.DATASET = "Fe"
    (tmp_path / "run.out").write_text("output", encoding="utf-8")
    tau = tmp_path / cache_name
    cache, = parameters.cache_files(str(tmp_path))
    assert str(cache) == str(tau) and cache.kind == "directory"
    tau.mkdir()
    result = TaskResult(parameters, None, str(tmp_path), output_file="run.out", task_name=task)
    result.files.add_file("TAUDIR", tau.name)

    # The old UI displayed and offered actions for every FILES entry.
    assert "TAUDIR" not in result.output_values
    manifest = ResultLoader().associate_result(result).file_manifest
    entry = next(item for item in manifest.outputs.caches if item.local_path == tau.as_posix())
    assert entry.kind == "directory"
    assert entry.availability_state == "available"
    assert tau.as_posix() not in {item.local_path for item in manifest.outputs.entries}

    from dataclasses import replace
    from kkrunner.files import FileEntry
    baseline = tuple(result.output_values)
    result.file_manifest = replace(manifest, outputs=replace(manifest.outputs, caches=(
        *manifest.outputs.caches, FileEntry(tmp_path / "cache.untyped"), FileEntry(tmp_path / "typed.dos"),
    )))
    for name, filename, *kind in (
        ("internal", "cache.untyped"), ("typed", "typed.dos", "dos"), ("other", "other.untyped"),
        ("second", "second.dos", "dos"), ("late", "cache-other.untyped"),
    ):
        result.files.add_file(name, filename, *kind)
    monkeypatch.setattr(InputParameters, "cache_files",
                        lambda *args: pytest.fail("Recorded cache membership must not depend on task declarations"))
    values = result.output_values
    assert set(values) == set(baseline) | {"typed", "second", "other", "late"}
    assert tuple(name for name in values if name in baseline) == baseline
    assert list(values).index("typed") < list(values).index("other")
    assert list(values).index("second") < list(values).index("late")


def test_manifest_can_snapshot_file_backed_result_without_stdout(tmp_path, monkeypatch):
    from ase2sprkkr import InputParameters
    from ase2sprkkr.input_parameters.task_file import TaskFile

    empty = TaskResult(None, None, tmp_path, task_name="DOS")
    assert empty.file_manifest is None
    empty_manifest = ResultLoader().associate_result(empty).file_manifest
    assert not empty_manifest.outputs.entries and empty_manifest.inputs == ()

    parameters = InputParameters.create("DOS")
    parameters.CONTROL.POTFIL = "start.pot"
    tau = tmp_path / "tau.dir"
    tau.mkdir()
    generated = tmp_path / "generated.inp"
    generated.write_text("preprocessed input")
    inputs = (TaskFile(tau, kind="directory"), TaskFile(generated, write=True))
    monkeypatch.setattr(InputParameters, "file_declarations",
                        lambda self, directory, *kinds: {kind: inputs if kind == "input" else () for kind in kinds})
    result = TaskResult(parameters, None, tmp_path, task_name="DOS")
    result.files.add_file("TAUDIR", tau)
    path = tmp_path / "result.dos"
    path.write_text("scientific result")
    result.files.add_file("DOS", path)
    potential = tmp_path / "start.pot"
    potential.write_text("potential")
    result.files.add_file("potential", potential)
    manifest = ResultLoader().associate_result(result).file_manifest
    assert manifest.input is None and manifest.input_path is None
    by_path = {entry.local_path: entry for entry in manifest.inputs}
    assert by_path[str(potential)].version is not None
    assert by_path[str(tau)].availability_state == "available"
    assert by_path[str(generated)].write and not manifest.outputs.caches
    assert manifest.outputs.stdout is None
    assert len(manifest.outputs.entries) == 1
    version = manifest.outputs.entries[0].version
    assert version.digest is not None and version.available
    assert version.is_current(path)
    assert result.file_manifest is manifest
    assert result.files["DOS"].recorded_version is manifest.outputs.entries[0].version
    path.write_text("replacement")
    assert not result.files["DOS"].is_current()
    assert result.file_manifest is manifest


@pytest.mark.parametrize("role, second", [
    ("output", "output"),
    ("input", "output"),
    ("output", "cache"),
])
def test_import_does_not_hide_conflicting_task_declarations(tmp_path, monkeypatch, role, second):
    from ase2sprkkr import InputParameters
    from ase2sprkkr.input_parameters.task_file import TaskFile

    parameters = InputParameters.create("DOS")
    parameters.CONTROL.POTFIL = "Fe.pot"
    declarations = {"input": [], "cache": [], "output": []}
    for kind in (role, second):
        declarations[kind].append(TaskFile(str(tmp_path / "duplicate.dat")))
    monkeypatch.setattr(InputParameters, "file_declarations",
                        lambda self, directory, *kinds: {kind: tuple(declarations[kind]) for kind in kinds})
    result = TaskResult(parameters, None, tmp_path, task_name="DOS")

    with pytest.raises(ValueError, match="Duplicate file declaration"):
        ResultLoader().associate_result(result).file_manifest


