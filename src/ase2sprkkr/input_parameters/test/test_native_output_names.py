"""Native output and cache names, using the same declaration contract."""

import pytest
from ase2sprkkr.input_parameters.input_parameters import InputParameters


@pytest.mark.parametrize("task,adsi,expected", [
    ("JALF", "", {"Fe_JALF.dat", "curdns1", "curdns2", "curdns3"}),
    ("JORB", "", {"Fe_JORB.dat", "Fe_JORB_UP.dat", "Fe_JORB_DN.dat"}),
    ("OPTABS", "", {"sig_?????_ISPR??_NV.dat", "sig_?????_ISPR??_VC.dat"}),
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
    if task in ("JALF", "JORB", "PLOTPOT", "PLOTRHO", "PLOTSFN", "PLOTPRS"):
        parameters.CONTROL.ADSI = "CUSTOM"
        suffix = {"JALF": "_JALF.dat", "JORB": "_JORB.dat",
                  "PLOTPOT": "_V_*.agr", "PLOTRHO": "_RHO_*.agr",
                  "PLOTSFN": "_SFN_M*.agr", "PLOTPRS": "_SFN_M*.agr"}[task]
        assert str(tmp_path / ("Fe" + suffix)) in tuple(map(str, parameters.output_files(tmp_path)))
        assert parameters.CONTROL.SFNFIL() == "Fe.sfn"
