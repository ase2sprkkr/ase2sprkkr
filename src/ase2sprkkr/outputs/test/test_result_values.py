"""Scientifically meaningful result tabs are selected by task metadata."""
from ase2sprkkr.input_parameters.input_parameters import InputParameters
from ase2sprkkr.outputs.task_result import TaskResult


def test_recorded_cache_membership_does_not_reinterpret_task_declarations(tmp_path, monkeypatch):
    from kkrunner.files import FileEntry, FileManifest, OutputFiles

    result = TaskResult(InputParameters.create("DOS"), None, tmp_path, task_name="DOS")
    result.file_manifest = FileManifest(outputs=OutputFiles(declarations=None, caches=(
        FileEntry(tmp_path / "cache.dat"), FileEntry(tmp_path / "typed.dos"),
    )))
    result.files.add_file("output", "run.out")
    result.files.add_file("internal", "cache.dat")
    result.files.add_file("TAUDIR", "tau")
    result.files.add_file("typed", "typed.dos", "dos")
    result.files.add_file("other", "other.dat")
    result.files.add_file("second", "second.dos", "dos")
    result.files.add_file("late", "cache-other.dat")

    def unexpected(*args):
        raise AssertionError("Recorded cache membership must not depend on current task declarations")

    monkeypatch.setattr(InputParameters, "cache_files", unexpected)
    assert tuple(result.output_values) == ("typed", "second", "output", "other", "late")
