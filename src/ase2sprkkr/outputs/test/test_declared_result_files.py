"""Reconcile task output declarations with parser-observed result files."""
import os
from pathlib import Path

import pytest

from ase2sprkkr.input_parameters.input_parameters import InputParameters
from ase2sprkkr.outputs.readers.arpes import ArpesResult
from ase2sprkkr.outputs.readers.bsf import BsfResult
from ase2sprkkr.outputs.readers.dos import DosResult
from ase2sprkkr.outputs.readers.jxc import JxcResult
from ase2sprkkr.outputs.readers.spec import SpecResult
from ase2sprkkr.outputs.task_result import TaskResult
from ase2sprkkr.outputs import ResultLoader


def _parameters(task, dataset="Fe"):
    parameters = InputParameters.create(task)
    parameters.CONTROL.DATASET = dataset
    parameters.CONTROL.POTFIL = f"{dataset}.pot"
    return parameters


def _declare_file(parameters, directory, suffix):
    return next(
        Path(file.pathname)
        for file in parameters.output_files(str(directory))
        if file.pathname.endswith(suffix)
    )


@pytest.mark.parametrize("registered", [False, True])
def test_dos_registration_and_scientific_presentation(tmp_path, monkeypatch, registered):
    parameters = _parameters("DOS")
    output = tmp_path / "run.out"
    output.write_bytes(b"OUT")
    dos = _declare_file(parameters, tmp_path, ".dos")
    dos.write_bytes(b"DOS data")

    from kkrunner.files import availability
    from kkrunner.files import FileVersion

    declarations = InputParameters.file_declarations
    calls, requests, checks = [], [], []
    observe, current = availability.observe_members, FileVersion.is_current

    def observe_members(batch, **kwargs):
        if batch:
            requests.append(tuple(batch))
        return observe(batch, **kwargs)

    def is_current(version, path):
        checks.append(Path(path))
        return current(version, path)

    monkeypatch.setattr(availability, "observe_members", observe_members)
    monkeypatch.setattr(FileVersion, "is_current", is_current)
    def file_declarations(self, directory, *kinds):
        if "output" in kinds:
            calls.append(directory)
        return declarations(self, directory, *kinds)
    monkeypatch.setattr(InputParameters, "file_declarations", file_declarations)

    reader = parameters.output_reader(directory=str(tmp_path))

    def parse(output_stream, error_stream, results, code):
        if registered:
            result = results[0]
            result.files.add_file("DOS", dos, "dos")
            result.files.add_file("alias", dos, "dos")
            result.files.add_file("input", "run.inp")
        return None, None, code

    monkeypatch.setattr(reader.parser, "read_from_file", parse)
    result = reader.read_from_file(str(output))

    assert len(calls) == len(requests) == 1
    assert output not in checks
    assert result.run_record is None and result.return_code is None
    assert isinstance(result, DosResult)
    assert result.files["DOS"].path() == str(dos)
    assert result.output_values["DOS"].file_type == "dos"
    assert result.dos_filename == str(dos)
    manifest = result.file_manifest
    assert manifest.outputs.captured_at is not None
    assert str(dos) in manifest.outputs.versions_by_path()
    assert ResultLoader().associate_result(result) is result
    assert len(calls) == 1
    assert sum(v.path() == str(dos) for v in result.files.items().values()) == (2 if registered else 1)
    if registered:
        assert set(result.output_values) == {"DOS", "output", "input", "potential", "alias"}
    with monkeypatch.context() as patch:
        for name in ("result_files", "output_files", "file_declarations"):
            patch.setattr(InputParameters, name, lambda *a, **k: pytest.fail("Presentation reinterprets task"))
        assert list(result.result_values) == ["DOS"]
        assert "output" in result.output_values
    other = tmp_path / "other.out"
    other.touch()
    monkeypatch.setattr(TaskResult, "_parse_file", classmethod(lambda cls, *a, **k: result))
    with pytest.raises(ValueError, match="selected OUT"):
        ResultLoader().load_file(other)


@pytest.mark.parametrize("kind", ["file", "pattern"])
def test_reader_uses_captured_membership_before_enriching_results(tmp_path, monkeypatch, kind):
    from ase2sprkkr.input_parameters.task_file import TaskFile
    from kkrunner.files import FileEntry, FileManifest, OutputFiles
    from kkrunner.files.availability import capture_local_manifest

    parameters = _parameters("DOS")
    output = tmp_path / "run.out"
    selected = tmp_path / "selected.dos"
    late = tmp_path / "late.dos"
    output.write_bytes(b"OUT")
    selected.write_bytes(b"captured DOS")
    manifest = capture_local_manifest(FileManifest(outputs=OutputFiles(
        declarations=(FileEntry(output), FileEntry(selected)), stdout_index=0,
    )))
    late.write_bytes(b"unrelated DOS")
    declaration = TaskFile(
        tmp_path / "*.dos" if kind == "pattern" else late,
        kind=kind, optional=True, type="dos", scientific=True, result_name="selected-result",
    )
    monkeypatch.setattr(InputParameters, "file_declarations",
                        lambda self, directory, *kinds: {kind: (declaration,) for kind in kinds})
    reader = parameters.output_reader(directory=str(tmp_path))

    def parse(output_stream, error_stream, results, code):
        assert results[0].file_manifest is manifest
        return None, None, code

    monkeypatch.setattr(reader.parser, "read_from_file", parse)
    from kkrunner.files import availability

    def unexpected(*args, **kwargs):
        pytest.fail("Captured membership must not be materialized again")

    monkeypatch.setattr(availability, "materialize_local_manifest", unexpected)
    result = reader.read_from_file(str(output), file_manifest=manifest)
    paths = {item.path() for item in result.files.items().values()}
    expected = selected if kind == "pattern" else late
    assert paths == {str(output), str(expected)}
    value, = result.result_values.values()
    assert value.path() == str(expected)
    assert value.is_current() == (kind == "pattern")
    assert ("plot_unverified" in value.actions()) == (kind == "file")


def test_literal_and_expanded_declarations_preserve_annotation_order(tmp_path):
    from ase2sprkkr.input_parameters.task_file import TaskFile
    from ase2sprkkr.outputs.file_provenance import match_result_declarations

    first, second = tmp_path / "b.dos", tmp_path / "a.dos"
    literal = TaskFile("a.dos")
    pattern = TaskFile("*.dos", kind="pattern")
    directory = TaskFile(".", kind="directory")
    declarations = (literal, pattern, directory, TaskFile("missing.dos"),
                    TaskFile("b.dos", collect=False))
    assert list(match_result_declarations(tmp_path, declarations, (first, second))) == [
        (second, literal), (first, pattern), (second, pattern),
        (first, directory), (second, directory),
    ]


@pytest.mark.parametrize("return_code", (0, 1))
def test_missing_output_diagnostic_comes_from_manifest(tmp_path, return_code):
    import warnings

    parameters = _parameters("DOS")
    output = tmp_path / "run.out"
    output.write_bytes(b"OUT")
    result = DosResult(parameters, None, str(tmp_path), output_file="run.out", task_name="DOS")

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result.complete(None, return_code)
        ResultLoader().associate_result(result)

    value = result.output_values["DOS"]
    assert value.actions() == ("open_directory",)
    assert "output" in result.output_values
    manifest = result.file_manifest
    expected = _declare_file(parameters, tmp_path, ".dos")
    declared = next(entry for entry in manifest.outputs.entries if entry.local_path == str(expected))
    if return_code == 0:
        assert declared.availability_state == "failed"
        assert not declared.optional
        assert "missing" in declared.availability_message
        assert [str(w.message) for w in caught] == [manifest.outputs.availability_message]
    else:
        assert declared.availability_state == "skipped"
        assert manifest.outputs.availability_message is None
        assert not caught
    expected.write_bytes(b"later calculation")
    assert value.actions() == ("open_unverified", "open_directory", "plot_unverified")
    assert not value.is_current() and value.recorded_version is None


def test_bsf_main_and_optional_spin_output_keep_distinct_keys(tmp_path):
    parameters = _parameters("BSFEK")
    output_files = parameters.output_files(str(tmp_path))
    main = next(Path(x.pathname) for x in output_files if not x.optional)
    spin = next(Path(x.pathname) for x in output_files if x.optional)
    main.write_bytes(b"BSF data")

    result = BsfResult(parameters, None, str(tmp_path), task_name="BSFEK")
    result.complete(None, 0)
    ResultLoader().associate_result(result)
    assert result.files["Bloch-SF"].path() == str(main)
    assert spin.name not in result.files
    assert "Bloch-SF" in result.output_values

    spin.write_bytes(b"spin BSF")
    ResultLoader().associate_result(result)
    assert spin.name not in result.output_values

    imported_again = BsfResult(parameters, None, str(tmp_path), task_name="BSFEK")
    ResultLoader().associate_result(imported_again)
    assert imported_again.files[spin.name].file_type == "bsf"
    assert list(imported_again.files.items()).count("Bloch-SF") == 1


@pytest.mark.parametrize("registered", (False, True))
def test_jxc_registers_existing_dat_and_agr_without_overwriting_parser_files(tmp_path, registered):
    parameters = _parameters("JXC")
    jij = _declare_file(parameters, tmp_path, "_XCPLTEN_Jij.dat")
    plot_pattern = next(x.pathname for x in parameters.output_files(str(tmp_path))
                        if "_XCPLTEN_Jij_" in x.pathname and ".agr" in x.pathname)
    plot = Path(plot_pattern.replace("*", "Fe"))
    jij.write_bytes(b"couplings")
    second_plot = Path(plot_pattern.replace("*", "Ni"))
    for item in (plot, second_plot):
        item.write_bytes(b"agr data")
    (tmp_path / "unrelated.dat").touch()
    (tmp_path / "run.out").write_bytes(b"OUT")
    result = JxcResult(parameters, None, tmp_path, output_file="run.out", task_name="JXC")
    observed = result.files.add_file("jxc", str(jij), "jxc") if registered else None
    result.files.add_file("unrelated", "unrelated.dat")
    with pytest.warns(RuntimeWarning, match="Required output file is missing"):
        result.complete(None, 0)
        ResultLoader().associate_result(result)
    assert result.files["jxc"].path() == str(jij)
    assert result.output_values["jxc"].file_type == "jxc"
    if registered:
        assert result.files["jxc"] is observed
    assert {plot.name, second_plot.name, "jxc"} <= set(result.result_values)
    assert "unrelated" in result.output_values and "unrelated" not in result.result_values
    assert "open" in result.output_values[plot.name].actions()
    assert sum(v.path() == str(jij) for v in result.files.items().values()) == 1
    assert str(plot) in {entry.local_path for entry in result.file_manifest.outputs.entries}


@pytest.mark.parametrize("task,npol,polarization,file_type", [
    ("ARPES", 1, "P", "spc"), ("ARPES", 1, "S", "spc"),
    ("CLPES", 1, "P", "spc"), ("CLPES", 1, "S", "spc"),
    ("ARPES", 3, "S", "spc"), ("BAND", None, None, "band_spc"),
])
def test_spectra_are_registered_during_import(tmp_path, task, npol, polarization, file_type):
    parameters = _parameters(task)
    if npol is not None:
        parameters.SPEC_PH.NPOL = npol
        parameters.SPEC_PH.POL_P = polarization
    suffixes = ("_data_pol1.spc", "_data_pol2.spc") if npol == 3 else ("_data.spc",)
    paths = tuple(tmp_path / (f"Fe_{task}" + suffix) for suffix in suffixes)
    for path in paths:
        path.write_bytes(b"SPC result")
    result = parameters.output_reader(directory=str(tmp_path)).create_result(None, None)
    with pytest.warns(RuntimeWarning, match="Required output file is missing"):
        result.complete(None, 0)
        ResultLoader().associate_result(result)
    assert result.spc_filenames == tuple(map(str, paths))
    assert result.spc_filename == result.path_to("SPC") == str(paths[0])
    assert result.output_values["SPC"].file_type == file_type
    for path in paths:
        assert path.name not in result.files
        assert sum(x.path() == str(path) for x in result.files.items().values()) == 1


def test_recorded_spectra_do_not_adopt_later_files(tmp_path, monkeypatch):
    from kkrunner.files import FileManifest
    from kkrunner.files.availability import capture_local_manifest

    parameters = _parameters("ARPES")
    output = tmp_path / "run.out"
    selected = tmp_path / "captured_data.spc"
    output.write_bytes(b"OUT")
    selected.write_bytes(b"captured spectrum")
    files = capture_local_manifest(FileManifest.from_declarations(
        output_file=output, output_files=(selected,),
    ))
    late = _declare_file(parameters, tmp_path, ".spc")
    late.write_bytes(b"unrelated spectrum")
    reader = parameters.output_reader(directory=str(tmp_path))
    def parse(output, error, results, code):
        results[0].files.add_file("native-spectrum", str(selected))
        return None, None, code

    monkeypatch.setattr(reader.parser, "read_from_file", parse)
    selected.unlink()
    reopened = reader.read_from_file(output, file_manifest=files)
    assert reopened.spc_filenames == (str(selected),)
    assert reopened.files["native-spectrum"].file_type == "spc"
    assert tuple(reopened.result_values) == ("native-spectrum",)
    assert "SPC" not in reopened.files
    assert reopened.output_values["native-spectrum"].actions() == ("open_directory",)


def test_spec_header_only_spc_is_not_promoted_to_spectrum(tmp_path):
    parameters = _parameters("SPLEED")
    parameters.SPEC_EL.TYP = 0  # The i(E) diagram is embedded in SPEC.out.
    spc = _declare_file(parameters, tmp_path, ".spc")
    spc.write_bytes(b"header only")

    result = SpecResult(parameters, None, str(tmp_path), task_name="SPLEED")
    result._file_content = ""
    with pytest.warns(RuntimeWarning, match="Required output file is missing"):
        result.complete(None, 0)
        ResultLoader().associate_result(result)
    assert spc.name not in result.files
    assert "SPC" not in result.files
    assert result.spc_filenames == ()
    assert "SPC" not in result.output_values


def test_only_existing_files_are_exposed_even_with_wildcard_declarations(tmp_path):
    parameters = _parameters("GILBERT")
    declared = parameters.output_files(str(tmp_path))
    plot = next(Path(x.pathname) for x in declared if x.pathname.endswith(".agr"))
    plot.write_bytes(b"agr test")

    result = TaskResult(parameters, None, str(tmp_path), task_name="GILBERT")
    with pytest.warns(RuntimeWarning, match="Required output file is missing"):
        result.complete(None, 0)
        ResultLoader().associate_result(result)

    assert plot.name in result.output_values
    assert "open" in result.output_values[plot.name].actions()
    assert all(
        os.path.isfile(option.path()) for key, option in result.output_values.items()
        if key not in {"output", "potential"}
    )


def test_historical_mismatched_schema_skips_declarations_but_keeps_result(tmp_path):
    parameters = _parameters("ARPES")
    parameters.TASK.TASK = "SPLEED"
    output = tmp_path / "run.out"
    output.write_text("historical output")

    # Execution validation stays strict: this is a historical, not runnable,
    # combination of effective task and input schema.
    with pytest.raises(RuntimeError, match="different input schema"):
        parameters.output_files(str(tmp_path))

    result = TaskResult(
        parameters, None, str(tmp_path), output_file="run.out", task_name="SPLEED",
    )
    result.complete(None, 0)
    ResultLoader().associate_result(result)
    assert result.task_name == "spleed"
    assert result.input_parameters.definition_name == "ARPES"
    assert "output" in result.output_values
    assert all(value.file_type != "spc" for value in result.output_values.values())

    # Do not infer SPLEED outputs using the incompatible ARPES schema.
    manifest = result.file_manifest
    assert manifest.outputs.stdout.local_path == str(output)
    assert manifest.outputs.entries == (manifest.outputs.stdout,)
    assert manifest.input_path is None
