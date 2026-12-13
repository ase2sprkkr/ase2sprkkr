"""Filename contracts for native DATSET0 versus DATSET in SPR-KKR 9.7."""

from io import StringIO
import pickle

import pytest

from ...common.warnings import DataValidityError

from ..input_parameters import InputParameters
from ..task_file import TaskFile, resolve_file_templates
from ._pytest_helpers import assert_native_file_kinds


def test_dataset_template_fields_and_empty_adsi_roundtrip(tmp_path):
    p = InputParameters.create("DOS")
    p.CONTROL.set(DATASET="Fe", POTFIL="Fe.pot")
    for adsi, effective in (("CUSTOM", "Fe_CUSTOM"), ("", "Fe")):
        p.CONTROL.ADSI = adsi
        declared = resolve_file_templates(
            p, tmp_path,
            ("{DATASET}.raw", "{dataset}.legacy", TaskFile("{DATASET_ADSI}.dos", type="DOS")),
        )
        assert tuple(map(str, declared)) == (
            str(tmp_path / "Fe.raw"), str(tmp_path / "Fe.legacy"),
            str(tmp_path / f"{effective}.dos"),
        )
        assert declared[-1].type == "DOS"
    text = p.to_string(validate=True)
    assert "ADSI" not in text
    restored = p._definition.read_from_string(text)
    assert restored.CONTROL.ADSI() == ""
    assert pickle.loads(pickle.dumps(restored)).CONTROL.ADSI() == ""
    p.CONTROL.ADSI = "OLD"
    p.read_from_file(StringIO(text))
    assert p.CONTROL.ADSI() == ""


# These names come from the routines' DATSET/DOSFIL/TAUDIR expressions,
# not from a task-name convention (BSF and DMI have distinct ADSI defaults).
_NATIVE_PREFIXES = [
    ("DOS", "DOS", "output", ".dos"),
    ("TDOBS", "TDOBS", "output", ".dos"),
    ("BSFEK", "BLOCHSF", "output", ".bsf"),
    ("XAS", "XAS", "output", "_*_L23.rat"),
    ("CLXPS", "CLXPS", "output", "*.L23.xps"),
    ("APS", "APS", "input", ".dos"),
    ("NRAES", "NRAES", "output", ".*.L23.aes"),
    ("POSANI", "POSANI", "input", "_pos_dat.pan"),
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
    ("WFPLOT", "WFPLOT", "output", "_WF_match_l?_*.agr"),
]

@pytest.mark.parametrize("task, adsi_default, kind, suffix", _NATIVE_PREFIXES)
def test_native_task_prefixes(tmp_path, task, adsi_default, kind, suffix):
    parameters = InputParameters.create(task)
    parameters.CONTROL.DATASET = "Fe"
    assert parameters.CONTROL.ADSI() == adsi_default
    prefix = f"Fe_{adsi_default}"
    specs = getattr(parameters, f"{kind}_files")(tmp_path)
    files = tuple(map(str, specs))
    assert str(tmp_path / (prefix + suffix)) in files
    if kind == "output":
        assert_native_file_kinds(specs)
    if task == "BSFEK":
        assert files == tuple(str(tmp_path / (prefix + s)) for s in (".bsf", "_spol.bsf"))
    elif task == "DOS":
        assert files == (str(tmp_path / (prefix + ".dos")),)
        assert specs[0].type == "DOS"
    elif task == "TDOBS":
        assert not parameters.task_definition.mpi
        assert parameters.task_definition.executable == "kkrgen"
    elif task == "JXC":
        assert files == tuple(str(tmp_path / (prefix + s)) for s in (
            "_XCPLTEN_Jij.dat", "_XCPLTEN_Jij_*.agr", "_XCPLTEN_Dij.dat", "_XCPLTEN_Dij_[xyz]_*.agr"))
    if kind == "output" and task in {"DOS", "BSFEK", "XAS", "CLXPS", "NRAES", "JXC", "DMI", "GILBERT"}:
        results = parameters.result_files(tmp_path)
        assert str(tmp_path / (prefix + suffix)) in tuple(map(str, results))
        assert {file.pathname for file in specs if file.scientific} == {
            file.pathname for file in results if file.collect
        }
    additional = {
        "DMI": {"Fe_DMIVEC_Dij.dat", "Fe_DMIVEC_Dij_[xyz]_*.agr"},
        "CHI": {"Fe*_dens.agr", "Fe*_chifmag.agr", "Fe_*_GAMMA-OP.dat",
                "Fe_*_CHI-r.dat", "Fe_*_*_I-spin.dat"},
        "BSDOSIJ": {"Fe_XCPLTEN_Jij.dat", "Fe_XCPLTEN_Jij_*.agr", "Fe_XCPLTEN_Dij_[xyz]_*.agr"},
        "GILBERT": {"Fealfa_x.dat", "Fealfa_T.dat", "Fe_alfa_T.agr"},
        "STONER": {"Fe_*_g-spin.dat", "Fe_*_g-orb.dat", "Fe_*_VWN_A-xc.dat"},
        "NUCSSCPL": {"Fe_A_ij.dat", "RK.dat", "tab_aij.dat", "Fe_Aij_*.agr", "Fe_Rij_*.agr"},
    }
    if task in additional:
        parameters.CONTROL.ADSI = ""
        specs = getattr(parameters, f"{kind}_files")(tmp_path)
        assert str(tmp_path / ("Fe" + suffix)) in tuple(map(str, specs))
        outputs = parameters.output_files(tmp_path) if kind != "output" else specs
        assert {str(tmp_path / name) for name in additional[task]} <= set(map(str, outputs))
        assert_native_file_kinds(outputs)
        if task == "GILBERT":
            assert str(tmp_path / "Fe.tau.dir") in set(map(str, parameters.cache_files(tmp_path)))
    if task == "JXC":
        parameters.MODE.MODE = "SP-SREL"
        parameters.CONTROL.POTFIL = "Fe.pot"
        parameters.validate("save")
        assert tuple(map(str, parameters.output_files(tmp_path))) == tuple(
            str(tmp_path / (prefix + s)) for s in ("_J_ij.dat", "_Jij_*.agr"))
        parameters.TASK.DMI = True
        with pytest.raises(DataValidityError, match="DMI requires magnetic FREL"):
            parameters.validate("save")
