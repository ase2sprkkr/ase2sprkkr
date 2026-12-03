import pytest

from ase2sprkkr.input_parameters.input_parameters import InputParameters


def test_phagen_outputs_follow_explicit_potential_name(tmp_path):
    parameters = InputParameters.create("PHAGEN")
    parameters.CONTROL.POTFIL = "Fe.pot"
    parameters.CONTROL.DATASET = "unrelated"

    expected = (str(tmp_path / "Fe.pot_ex_sprkkr"),
                str(tmp_path / "Fe.pot.only_coulomb_new"))
    assert tuple(map(str, parameters.output_files(str(tmp_path)))) == expected
    assert tuple(map(str, parameters.result_files(str(tmp_path)))) == expected


@pytest.mark.parametrize("task,adsi", [
    (task, adsi) for task in ("ARPES", "AIPES", "CLPES", "BAND", "SPLEED")
    for adsi in (None, "", "CUSTOM")
])
def test_spec_outputs_follow_polarization_and_task(tmp_path, task, adsi):
    p = InputParameters.create(task)
    p.CONTROL.DATASET = "Fe"
    assert p.CONTROL.ADSI() == task
    if adsi is not None:
        p.CONTROL.ADSI = adsi
    prefix = "Fe" + (f"_{adsi or task}" if adsi != "" else "")
    directory = str(tmp_path)
    if adsi is None:
        assert p.input_files(directory) == ()
        p.TASK.INPVER = 0
        assert tuple(map(str, p.input_files(directory))) == (str(tmp_path / "input.inp"),)
        p.TASK.STRVER = 0
        assert tuple(map(str, p.input_files(directory))) == (
            str(tmp_path / "input.inp"), str(tmp_path / "struc.inp"),
        )

    def check(suffixes):
        spectra = tuple(str(tmp_path / (prefix + suffix)) for suffix in suffixes)
        expected = (str(tmp_path / (prefix + "_SPEC.out")), *spectra)
        if task == "CLPES":
            expected += (str(tmp_path / (prefix + "_corewf")),)
        outputs = p.output_files(directory)
        collected = tuple(str(file) for file in outputs if file.collect)
        if task == "CLPES" or suffixes == ("_data.spc",) and task in ("ARPES", "AIPES"):
            assert set(collected) == set(expected)
        else:
            assert collected == expected
        assert tuple(map(str, p.result_files(directory))) == spectra
        assert {file.pathname for file in outputs if file.scientific} == set(spectra)
        assert {file.pathname for file in outputs if not file.collect} == {
            str(tmp_path / (prefix + ".dos")),
        }
        if task == "SPLEED":
            assert all(not file.optional for file in outputs)
        if task == "ARPES" and adsi is None and (str(p.SPEC_PH.NPOL()) == "0" or str(p.SPEC_PH.NPOL()) == "1" and p.SPEC_PH.POL_P() == "P"):
            from kkrunner.files import FileEntry
            from ase2sprkkr.input_parameters.task_definition import TaskFile
            from ase2sprkkr.sprkkr.profile import SPRKKRProfile

            manifest = SPRKKRProfile(mpi=False).create_execution(
                "true", tmp_path / "run.inp", tmp_path / "run.out", directory,
                input_files=(*p.input_files(directory), TaskFile("generated.dat", write=True)),
                output_files=outputs, cache_files=(TaskFile("cache", type="TAU", info="Internal cache",
                                                          kind="directory", optional=True),),
            ).files
            assert tuple(item.local_path for item in manifest.outputs.entries if item.local_path.endswith(".spc")) == spectra
            assert manifest.outputs.caches == (FileEntry(tmp_path / "cache", kind="tree", optional=True),)
            assert manifest.input.local_path == str(tmp_path / "run.inp")
            assert any(item.local_path == str(tmp_path / "generated.dat") and item.write for item in manifest.inputs)
            assert tuple(entry.local_path for entry in manifest.outputs.uncollected) == (str(tmp_path / (prefix + ".dos")),)
            assert not {entry.local_path for entry in manifest.outputs.uncollected} & {entry.local_path for entry in manifest.outputs.entries}

    check(("_data.spc",))
    # ADSI changes only the prefix. Exercise polarization with the default
    # prefix and with a custom prefix for ARPES, not all three combinations.
    if adsi is not None and (task != "ARPES" or adsi == ""):
        return
    if task in ("ARPES", "AIPES", "CLPES"):
        p.SPEC_PH.POL_P = "S"
        check(("_data.spc",))
        if task != "CLPES":
            for npol in (0, 3):
                p.SPEC_PH.NPOL = npol
                check(("_data_pol1.spc", "_data_pol2.spc"))
    elif task == "SPLEED":
        for diagram in (0, 1, 2):
            p.SPEC_EL.TYP = diagram
            check(("_data.spc",))


def test_manifest_rejects_duplicate_output_declarations(tmp_path):
    from ase2sprkkr.input_parameters.task_definition import TaskFile
    from ase2sprkkr.sprkkr.profile import SPRKKRProfile

    result = tmp_path / "result.dat"
    with pytest.raises(ValueError, match="Duplicate file declaration"):
        SPRKKRProfile(mpi=False).create_execution(
            "true", directory=str(tmp_path),
            input_file=tmp_path / "input.inp",
            output_file=tmp_path / "stdout.out",
            output_files=(TaskFile(result, optional=True), TaskFile(result)),
        )


def test_embedded_jxc_and_dmi_use_cluster_tensor_filenames(tmp_path):
    # DMI selects a submode of the native JXC task: the output ADSI
    # remains JXC, and CLUXCPLTENSOR writes both J and D files.
    for task in ("JXC", "DMI"):
        parameters = InputParameters.create(task)
        parameters.CONTROL.DATASET = "Fe"
        parameters.CONTROL.CLUTYPE = "embedded"
        parameters.CONTROL.POTFIL_CLU = "cluster.clupot"
        parameters.CONTROL.POTFIL = "host.pot"

        assert parameters.CONTROL.ADSI() == "JXC"
        files = parameters.file_declarations(str(tmp_path), "input", "output", "cache")
        assert str(tmp_path / "cluster.clupot") in tuple(map(str, files["input"]))
        assert files["cache"] == parameters.cache_files(str(tmp_path))
        assert tuple(map(str, files["output"])) == (
            str(tmp_path / "Fe_JXC_JJij.dat"),
            str(tmp_path / "Fe_JXC_Jij_*.agr"),
            str(tmp_path / "Fe_JXC_Dij_x.dat"),
            str(tmp_path / "Fe_JXC_Dij_y.dat"),
            str(tmp_path / "Fe_JXC_Dij_z.dat"),
            str(tmp_path / "Fe_JXC_Dij_[xyz]_*.agr"),
        )
        if task == "JXC":
            from ase2sprkkr.common.warnings import DataValidityError
            parameters.MODE.MODE = "SP-SREL"
            with pytest.raises(DataValidityError, match="Embedded JXC/DMI currently requires FREL"):
                parameters.validate("save")


@pytest.mark.parametrize(
    ("task", "diagnostic"),
    [("COMPTON", "Fe_COMPTON_data.mcp"), ("POSANI", "Fe_POSANI_data.mpa")],
)
def test_optional_diagnostic_dump_is_not_a_user_facing_result(tmp_path, task, diagnostic):
    p = InputParameters.create(task)
    p.CONTROL.DATASET = "Fe"
    p.CONTROL.PRINT = 1
    outputs = p.output_files(str(tmp_path))
    results = p.result_files(str(tmp_path))
    expected = str(tmp_path / diagnostic)
    assert expected in tuple(map(str, outputs))
    assert expected not in tuple(map(str, results))
