import pytest

from ase2sprkkr.input_parameters.input_parameters import InputParameters


def test_scf_declares_new_potential_as_output(tmp_path):
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.POTFIL = "Fe.pot"

    files = parameters.output_files(str(tmp_path))
    assert tuple(map(str, files)) == (
        str(tmp_path / "Fe.pot_new"), str(tmp_path / "*_SCFSTART.dos"),
    )
    assert not files[0].optional
    assert files[1].optional
    assert parameters.result_files(str(tmp_path)) == ()

    # FULLPOT adds an optional shape-function cache for the same SCF task.
    parameters.SCF.FULLPOT = True
    parameters.CONTROL.SFNFIL = "Fe.sfn"
    assert parameters.cache_files(str(tmp_path)) == (str(tmp_path / "Fe.sfn"),)


@pytest.mark.parametrize(
    ("task", "cache_name"),
    (
        pytest.param("XAS", "Fe_XAS.tau.dir", id="xas"),
        pytest.param("BSFEK", "Fe_BLOCHSF.tau.dir", id="bsfek"),
    ),
)
def test_task_reuses_dataset_tau_directory_as_optional_cache(tmp_path, task, cache_name):
    parameters = InputParameters.create(task)
    parameters.CONTROL.DATASET = "Fe"

    caches = parameters.cache_files(str(tmp_path))
    assert tuple(map(str, caches)) == (str(tmp_path / cache_name),)
    assert caches[0].kind == "directory"


def test_phagen_outputs_follow_explicit_potential_name(tmp_path):
    parameters = InputParameters.create("PHAGEN")
    parameters.CONTROL.POTFIL = "Fe.pot"
    parameters.CONTROL.DATASET = "unrelated"

    expected = (
        str(tmp_path / "Fe.pot_ex_sprkkr"),
        str(tmp_path / "Fe.pot.only_coulomb_new"),
    )
    assert tuple(map(str, parameters.output_files(str(tmp_path)))) == expected
    assert tuple(map(str, parameters.result_files(str(tmp_path)))) == expected


@pytest.mark.parametrize("adsi,prefix", [(None, "Fe_JXC"), ("", "Fe")])
def test_jxc_output_files_change_with_relativistic_mode(tmp_path, adsi, prefix):
    parameters = InputParameters.create("JXC")
    parameters.CONTROL.DATASET = "Fe"
    if adsi is not None:
        parameters.CONTROL.ADSI = adsi
    parameters.MODE.MODE = "FREL"
    assert tuple(map(str, parameters.output_files(tmp_path))) == tuple(
        str(tmp_path / (prefix + suffix)) for suffix in (
            "_XCPLTEN_Jij.dat", "_XCPLTEN_Jij_*.agr",
            "_XCPLTEN_Dij.dat", "_XCPLTEN_Dij_[xyz]_*.agr",
        )
    )
    parameters.MODE.MODE = "SP-SREL"
    assert tuple(map(str, parameters.output_files(tmp_path))) == tuple(
        str(tmp_path / (prefix + suffix)) for suffix in ("_J_ij.dat", "_Jij_*.agr")
    )


def test_spec_inputs_follow_native_flags(tmp_path):
    for task in ("ARPES", "AIPES", "BAND", "SPLEED", "CLPES"):
        parameters = InputParameters.create(task)
        parameters.CONTROL.DATASET = "Fe"
        assert parameters.input_files(str(tmp_path)) == ()
        parameters.TASK.INPVER = 0
        assert parameters.input_files(str(tmp_path)) == (
            str(tmp_path / "input.inp"),
        )
        parameters.TASK.STRVER = 0
        assert parameters.input_files(str(tmp_path)) == (
            str(tmp_path / "input.inp"), str(tmp_path / "struc.inp"),
        )


def test_spec_outputs_follow_polarization_and_task(tmp_path):
    from ase2sprkkr.outputs.readers.arpes import ArpesResult
    for task in ("ARPES", "AIPES", "CLPES"):
        parameters = InputParameters.create(task)
        parameters.CONTROL.DATASET = "Fe"
        outputs = (
            str(tmp_path / f"Fe_{task}_SPEC.out"),
            str(tmp_path / f"Fe_{task}_data.spc"),
        )
        if task == "CLPES":
            outputs += (str(tmp_path / "Fe_CLPES_corewf"),)
        declared = parameters.output_files(str(tmp_path))
        assert tuple(file for file in declared if file.collect) == outputs
        assert tuple(map(str, parameters.result_files(str(tmp_path)))) == (outputs[1],)
        if task != "CLPES":
            assert tuple(map(str, declared)) == outputs + (str(tmp_path / f"Fe_{task}.dos"),)
            assert tuple(f.collect for f in declared) == (True, True, False)

        # Selecting S polarization does not itself enable two output channels.
        for polarization in ("P", "S"):
            parameters.SPEC_PH.POL_P = polarization
            assert tuple(file for file in parameters.output_files(str(tmp_path)) if file.collect) == outputs
            if task in ("ARPES", "CLPES"):
                from pathlib import Path
                Path(outputs[1]).write_text("# SPC")
                result = ArpesResult(parameters, None, tmp_path)
                assert result.spc_filename == result.path_to("SPC") == outputs[1]
                assert result.output_values["SPC"].file_type == "spc"

        if task != "CLPES":
            for npol in (0, 3):
                parameters.SPEC_PH.NPOL = npol
                output_files = parameters.output_files(str(tmp_path))
                expected = (
                    str(tmp_path / f"Fe_{task}_SPEC.out"),
                    str(tmp_path / f"Fe_{task}_data_pol1.spc"),
                    str(tmp_path / f"Fe_{task}_data_pol2.spc"),
                )
                assert tuple(file for file in output_files if file.collect) == expected
                assert tuple(map(str, parameters.result_files(str(tmp_path)))) == expected[1:]
                if task == "ARPES":
                    for filename in expected[1:]:
                        Path(filename).write_text("# SPC")
                    assert ArpesResult(parameters, None, tmp_path).spc_filenames == expected[1:]

    parameters = InputParameters.create("BAND")
    parameters.CONTROL.DATASET = "Fe"
    declared = parameters.output_files(str(tmp_path))
    assert tuple(map(str, declared)) == (
        str(tmp_path / "Fe_BAND_SPEC.out"), str(tmp_path / "Fe_BAND_data.spc"), str(tmp_path / "Fe_BAND.dos"),
    )
    assert tuple(f.collect for f in declared) == (True, True, False)

    parameters = InputParameters.create("SPLEED")
    parameters.CONTROL.DATASET = "Fe"
    for diagram in (0, 1, 2):
        parameters.SPEC_EL.TYP = diagram
        declared = parameters.output_files(str(tmp_path))
        assert tuple(map(str, (f for f in declared if f.collect))) == (
            str(tmp_path / "Fe_SPLEED_SPEC.out"), str(tmp_path / "Fe_SPLEED_data.spc"),
        )
        assert all(not f.optional for f in declared)
        assert (str(declared[-1]), declared[-1].collect) == (str(tmp_path / "Fe_SPLEED.dos"), False)


def test_embedded_jxc_and_dmi_use_cluster_tensor_filenames(tmp_path):
    # DMI selects a submode of the native JXC task: the output ADSI
    # remains JXC, and CLUXCPLTENSOR writes both J and D files.
    for task in ("JXC", "DMI"):
        parameters = InputParameters.create(task)
        parameters.CONTROL.DATASET = "Fe"
        parameters.CONTROL.CLUTYPE = "embedded"

        assert parameters.CONTROL.ADSI() == "JXC"
        assert tuple(map(str, parameters.output_files(str(tmp_path)))) == (
            str(tmp_path / "Fe_JXC_JJij.dat"),
            str(tmp_path / "Fe_JXC_Jij_*.agr"),
            str(tmp_path / "Fe_JXC_Dij_x.dat"),
            str(tmp_path / "Fe_JXC_Dij_y.dat"),
            str(tmp_path / "Fe_JXC_Dij_z.dat"),
            str(tmp_path / "Fe_JXC_Dij_[xyz]_*.agr"),
        )


def test_embedded_jxc_requires_frel_in_current_native_audit():
    from ase2sprkkr.common.warnings import DataValidityError

    parameters = InputParameters.create("JXC")
    parameters.CONTROL.POTFIL = "host.pot"
    parameters.CONTROL.POTFIL_CLU = "cluster.clupot"
    parameters.CONTROL.CLUTYPE = "embedded"
    parameters.MODE.MODE = "SP-SREL"
    with pytest.raises(DataValidityError, match="Embedded JXC/DMI currently requires FREL"):
        parameters.validate("save")

def test_user_facing_result_files_are_also_collected_outputs(tmp_path):
    directory = str(tmp_path)
    for task in ("DOS", "BSFEK", "BSFKK", "XAS", "JXC", "DMI", "GILBERT", "ARPES", "AIPES", "BAND", "CLPES", "SPLEED"):
        parameters = InputParameters.create(task)
        parameters.CONTROL.DATASET = "Fe"
        results = parameters.result_files(directory)
        outputs = parameters.output_files(directory)
        assert results, task
        assert set(map(str, results)) <= set(map(str, outputs)), task
        if task in ("ARPES", "AIPES", "BAND", "CLPES", "SPLEED"):
            assert all(str(file).endswith(".spc") for file in results)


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


def test_direct_task_definition_output_contract_includes_results_without_duplicates():
    from ase2sprkkr.input_parameters.task_definition import TaskDefinition, TaskFile

    task = TaskDefinition(
        "DOS",
        output_files=("data.dos", "log.out"),
        result_files=(TaskFile("data.dos", type="DOS"),),
    )
    assert tuple(map(str, task.output_files)) == ("data.dos", "log.out")
    assert tuple(map(str, task.result_files)) == ("data.dos",)

    # A scientific declaration not explicitly listed in output_files must
    # still remain visible in the full legacy TaskDefinition.output_files API.
    dos = InputParameters.create("DOS").task_definition
    assert tuple(map(str, dos.output_files)) == ("{DATASET_ADSI}.dos",)
    assert tuple(map(str, dos.result_files)) == ("{DATASET_ADSI}.dos",)
