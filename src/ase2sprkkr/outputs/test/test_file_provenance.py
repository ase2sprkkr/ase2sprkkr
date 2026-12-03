from ase2sprkkr.outputs import TaskResult


def test_captured_result_supersedes_input_version_but_not_original_input_role(tmp_path):
    from kkrunner.files import FileEntry, FileManifest, FileVersion, OutputFiles
    from ase2sprkkr.outputs.file_provenance import result_file_version

    path = tmp_path / "in-place.dat"
    path.write_text("original input")
    original = FileVersion.capture(path, strict=True)
    path.write_text("final result")
    final = FileVersion.capture(path, strict=True)
    result = TaskResult(None, None, tmp_path, input_file=str(path), task_name="DOS")
    result.file_manifest = FileManifest(
        input_path=path,
        input_members=(FileEntry(path, version=original),), input_declarations=None,
        outputs=OutputFiles(declarations=None, members=(FileEntry(path, version=final),),
                            captured_at="2026-11-26T00:00:00+00:00"),
    )
    result.files.add_file("DATA", str(path))

    assert result_file_version(result, path) == final
    assert result_file_version(result, path, original_input=True) == original
    assert result.files["DATA"].is_current()
    assert not result.files["input"].is_current()
    assert not result.file_is_current(path, original_input=True)
    assert result.input_parameters_file is None


def test_captured_shape_functions_use_cache_identity(tmp_path):
    from kkrunner.files import FileEntry, FileManifest, FileVersion, OutputFiles
    from ase2sprkkr.outputs.file_provenance import result_file_version

    path = tmp_path / "shape.sfn"
    path.write_text("captured shape functions")
    version = FileVersion.capture(path, digest=False)
    result = TaskResult(None, None, tmp_path, task_name="SCF")
    result.file_manifest = FileManifest(outputs=OutputFiles(
        declarations=None, caches=(FileEntry(path, version=version, cache_only=True,
                                             availability_state="available"),),
        captured_at="2026-11-26T00:00:00+00:00"))
    assert result_file_version(result, path) is None
    assert result_file_version(result, path, original_input=True) is None
    assert not result.file_is_current(path)
    option = result.files.add_file("SFN", path, "sfn")
    assert option.recorded_version == version
    assert option.is_current()
    path.write_text("replacement")
    assert not option.is_current()
