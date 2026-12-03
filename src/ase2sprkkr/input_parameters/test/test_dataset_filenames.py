"""Filename contracts for native DATSET0 versus DATSET in SPR-KKR 9.7."""

import pytest

from ...common.warnings import DataValidityError

from ..input_parameters import InputParameters
from ..task_definition import InputParametersRegistry, TaskFile


@pytest.mark.parametrize("adsi, effective", [("", "Fe"), ("CUSTOM", "Fe_CUSTOM")])
def test_dataset_template_fields_and_compatibility_alias(tmp_path, adsi, effective):
    parameters = InputParameters.create("DOS")
    parameters.CONTROL.DATASET = "Fe"
    parameters.CONTROL.ADSI = adsi
    declared = InputParametersRegistry._resolve_file_templates(
        parameters, tmp_path,
        ("{DATASET}.raw", "{dataset}.legacy", TaskFile("{DATASET_ADSI}.dos", type="DOS")),
    )
    assert tuple(map(str, declared)) == (
        str(tmp_path / "Fe.raw"), str(tmp_path / "Fe.legacy"),
        str(tmp_path / f"{effective}.dos"),
    )
    assert declared[-1].type == "DOS"


# These names come from the routines' DATSET/DOSFIL/TAUDIR expressions,
# not from a task-name convention (BSF and DMI have distinct ADSI defaults).
@pytest.mark.parametrize("task, adsi_default, kind, suffix", [
    ("DOS", "DOS", "output", ".dos"),
    ("TDOBS", "TDOBS", "output", ".dos"),
    ("BSFEK", "BLOCHSF", "output", ".bsf"),
    ("BSFKK", "BLOCHSF", "output", "_spol.bsf"),
    ("XAS", "XAS", "output", "_*_L23.rat"),
    ("XES", "XES", "cache", ".tau.dir"),
    ("XRS", "XRS", "cache", ".tau.dir"),
    ("AES", "AES", "input", ".tau.dir"),
    ("CLXPS", "CLXPS", "output", "*.L23.xps"),
    ("APS", "APS", "input", ".dos"),
    ("NRAES", "NRAES", "output", ".*.L23.aes"),
    ("COMPTON", "COMPTON", "output", "_TOT.mcp"),
    ("POSANI", "POSANI", "input", "_pos_dat.pan"),
    ("POSANI", "POSANI", "output", "_TOT.mpa"),
    ("POSANIPREP", "POSANIPREP", "output", "_pos_dat.pan"),
    ("POSANITAU", "POSANITAU", "cache", "_positron.rho"),
    ("BSDOSIJ", "BSDOSIJ", "output", "_XCPLTEN_Jij.dat"),
    ("JXC", "JXC", "output", "_XCPLTEN_Jij.dat"),
    ("DMI", "JXC", "output", "_DMIVEC_Dij.dat"),
    ("CHI", "CHI", "cache", ".tau"),
    ("CHIXAS", "CHIXAS", "output", "_*_L23.rat"),
    ("EKREL", "EKREL", "output", ".bnd"),
    ("FMAG", "FMAG", "output", "_fmag_*.agr"),
    ("FSCAT", "FSCAT", "output", "_GEO?_*.agr"),
    ("GILBERT", "GILBERT", "output", "alfa_T.dat"),
    ("MEPLOT", "MEPLOT", "output", "_VB_*.agr"),
    ("NUCSSCPL", "NUCSSCPL", "output", "_A_ij.dat"),
    ("PSHIFT", "PSHIFT", "output", "_pshift_*.agr"),
    ("SOCPAR", "SOCPAR", "output", "_soc_*.agr"),
    ("STONER", "STONER", "output", "_*_g-spin.dat"),
    ("VBPES", "VBPES", "input", ".tau.dir"),
    ("WFPLOT", "WFPLOT", "output", "_WF_match_l?_*.agr"),
])
@pytest.mark.parametrize("adsi", [None, "", "CUSTOM"])
def test_native_task_prefixes(tmp_path, task, adsi_default, kind, suffix, adsi):
    parameters = InputParameters.create(task)
    parameters.CONTROL.DATASET = "Fe"
    assert parameters.CONTROL.ADSI() == adsi_default
    if adsi is not None:
        parameters.CONTROL.ADSI = adsi
    effective_adsi = adsi_default if adsi is None else adsi
    prefix = "Fe" + ("_" + effective_adsi if effective_adsi else "")
    specs = getattr(parameters, f"{kind}_files")(tmp_path)
    files = tuple(map(str, specs))
    assert str(tmp_path / (prefix + suffix)) in files
    if task in ("BSFEK", "BSFKK"):
        assert files == tuple(str(tmp_path / (prefix + s)) for s in (".bsf", "_spol.bsf"))
    elif task == "DOS":
        assert files == (str(tmp_path / (prefix + ".dos")),)
        assert specs[0].type == "DOS"
    elif task == "JXC":
        assert files == tuple(str(tmp_path / (prefix + s)) for s in (
            "_XCPLTEN_Jij.dat", "_XCPLTEN_Jij_*.agr", "_XCPLTEN_Dij.dat", "_XCPLTEN_Dij_[xyz]_*.agr"))
    if kind == "output" and task in {"DOS", "BSFEK", "BSFKK", "XAS", "JXC", "DMI", "GILBERT"}:
        results = parameters.result_files(tmp_path)
        assert results and set(map(str, results)) <= set(files)
        assert {file.pathname for file in specs if file.scientific} == {
            file.pathname for file in results if file.collect
        }
    if adsi == "":
        additional = {
            "DMI": {"Fe_DMIVEC_Dij.dat", "Fe_DMIVEC_Dij_[xyz]_*.agr"},
            "CHI": {"Fe*_dens.agr", "Fe*_chifmag.agr", "Fe_*_GAMMA-OP.dat",
                    "Fe_*_CHI-r.dat", "Fe_*_*_I-spin.dat"},
            "BSDOSIJ": {"Fe_XCPLTEN_Jij.dat", "Fe_XCPLTEN_Jij_*.agr", "Fe_XCPLTEN_Dij_[xyz]_*.agr"},
            "GILBERT": {"Fealfa_x.dat", "Fealfa_T.dat", "Fe_alfa_T.agr"},
            "STONER": {"Fe_*_g-spin.dat", "Fe_*_g-orb.dat", "Fe_*_VWN_A-xc.dat"},
            "FSCAT": {"Fe_GEO?_*.agr"},
            "NUCSSCPL": {"Fe_A_ij.dat", "RK.dat", "tab_aij.dat", "Fe_Aij_*.agr", "Fe_Rij_*.agr"},
        }
        if task in additional:
            outputs = parameters.output_files(tmp_path) if kind != "output" else specs
            assert {str(tmp_path / name) for name in additional[task]} <= set(map(str, outputs))
        if task == "GILBERT":
            assert str(tmp_path / "Fe.tau.dir") in set(map(str, parameters.cache_files(tmp_path)))
    if task == "JXC":
        parameters.MODE.MODE = "SP-SREL"
        if adsi is None:
            parameters.CONTROL.POTFIL = "Fe.pot"
            parameters.validate("save")
        assert tuple(map(str, parameters.output_files(tmp_path))) == tuple(
            str(tmp_path / (prefix + s)) for s in ("_J_ij.dat", "_Jij_*.agr"))
        if adsi is None:
            parameters.TASK.DMI = True
            with pytest.raises(DataValidityError, match="DMI requires magnetic FREL"):
                parameters.validate("save")
