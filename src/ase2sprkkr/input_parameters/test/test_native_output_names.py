"""Native output and cache names, using the same declaration contract."""

import pytest
from ase2sprkkr.input_parameters.input_parameters import InputParameters


@pytest.mark.parametrize("task,adsi,expected", [
    ("JALF", "", {"Fe_JALF.dat", "curdns1", "curdns2", "curdns3"}),
    ("JORB", "", {"Fe_JORB.dat", "Fe_JORB_UP.dat", "Fe_JORB_DN.dat"}),
    ("DMI", "", {"Fe_DMIVEC_Dij.dat", "Fe_DMIVEC_Dij_[xyz]_*.agr"}),
    ("CHI", "", {"Fe*_dens.agr", "Fe*_chifmag.agr", "Fe_*_GAMMA-OP.dat",
                 "Fe_*_CHI-r.dat", "Fe_*_*_I-spin.dat"}),
    ("OPTABS", "", {"sig_?????_ISPR??_NV.dat", "sig_?????_ISPR??_VC.dat"}),
    ("BSDOSIJ", "", {"Fe_XCPLTEN_Jij.dat", "Fe_XCPLTEN_Jij_*.agr", "Fe_XCPLTEN_Dij_[xyz]_*.agr"}),
    ("PLOTPRS", None, {"Fe_V_*.agr", "Fe_VNS_*.agr", "Fe_RHO_*.agr",
                       "Fe_RNS_*.agr", "Fe_SFN_M*.agr"}),
    ("PLOTPOT", None, {"Fe_V_*.agr", "Fe_VNS_*.agr"}),
    ("PLOTRHO", None, {"Fe_RHO_*.agr", "Fe_RNS_*.agr"}),
    ("PLOTSFN", None, {"Fe_SFN_M*.agr"}),
    ("PLOT2DPR", None, {"PLY-V-ASA-*.ply", "POT-ASA-LINES.ply", "PLY-V-FP-*.ply",
                        "PLY-V-MT-*.ply", "PLY-FP-RWS-*.ply", "PLY-FP-RATM-*.ply",
                        "PLY-V-IS.ply", "PLY-FP-CELL-*.ply", "PLY-FP-RMT.ply",
                        "PLY-FP-CELL-BOUND-V.ply", "PLY-FP-CELL-BOUND-0.ply",
                        "PLY-FP-RATM.ply", "PLY-FP-RWS.ply"}),
    ("PLOT2DPOT", None, {"PLY-V-ASA-*.ply", "POT-ASA-LINES.ply", "PLY-V-FP-*.ply", "PLY-FP-CELL-*.ply"}),
    ("PLOT2DRHO", None, {"PLY-V-ASA-*.ply", "POT-ASA-LINES.ply", "PLY-V-FP-*.ply", "PLY-FP-CELL-*.ply"}),
    ("GILBERT", "", {"Fealfa_x.dat", "Fealfa_T.dat", "Fe_alfa_T.agr"}),
    ("STONER", "", {"Fe_*_g-spin.dat", "Fe_*_g-orb.dat", "Fe_*_VWN_A-xc.dat"}),
    ("FSCAT", "", {"Fe_GEO?_*.agr"}),
    ("NUCSSCPL", "", {"Fe_A_ij.dat", "RK.dat", "tab_aij.dat", "Fe_Aij_*.agr", "Fe_Rij_*.agr"}),
], ids=lambda value: value if isinstance(value, str) else None)
def test_native_output_names(tmp_path, task, adsi, expected):
    parameters = InputParameters.create(task)
    parameters.CONTROL.DATASET = "Fe"
    if adsi is not None:
        parameters.CONTROL.ADSI = adsi
    outputs = set(map(str, parameters.output_files(tmp_path)))
    assert {str(tmp_path / name) for name in expected} <= outputs
    if task in ("JALF", "JORB"):
        assert str(tmp_path / f"Fe0_{task}.dat") not in outputs
    if task == "GILBERT":
        assert str(tmp_path / "Fe.tau.dir") in set(map(str, parameters.cache_files(tmp_path)))
