"""Explicit native inputs: one serialization contract for task-specific values."""

import pickle

import numpy as np
import pytest

from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError, DataValidityErrors, DataValidityWarning


@pytest.mark.parametrize("task, values", [
    ("AES", {"IT": 2, "CL": "3D", "NEME": 12, "PRINTME": True, "PRINTAME": True}),
    ("APS", {"IT": 2, "CL": "3D", "CALCLS": True, "OUTGNU": True, "GAMMA": .2}),
    ("NRAES", {"IT": 2, "CL": "3D", "CALCLS": True, "OUTGNU": True}),
    ("OPTABS", {"NEB": 150, "NOMEGA": 150, "FRAMEGAM": 45., "CONTROL.NONMAG": True}),
    ("SIGMA", {"ENERGY.GRID": [5], "ENERGY.NE": [30], "SIGSPROJ": [1, 2, 3],
               "FRAMEGAM": 45., "SP_NO_ALPHA": True}),
    ("AIPES", {"ENERGY.EWORK_EV": 5., "SPEC_PH.EPHOT": 1253.6}),
    ("BAND", {"SPEC_EL.K1": [1., 0.], "SPEC_EL.NK1": 20, "SPEC_BAND.CALC_TRANS_PROB": True}),
    ("T1", {"ENERGY.ImE": .01}),
    pytest.param("PLOT2DPR", {"AVEC": [3., 0., 0.], "BVEC": [0., .001, 0.],
                             "DVEC": [-1., 0., 0.], "NA": 60, "NB": 1},
                 marks=pytest.mark.filterwarnings("ignore:^ASA PLOT2DRHO still writes potential:ase2sprkkr.common.warnings.DataValidityWarning")),
    ("CLXPS", {"ANGRES": True, "ANGQ0": [0., 0.], "ANGE0": [90., 0.],
               "ANGK0": [45., 0.], "CL": "4F", "ENERGY.NE": 18}),
    ("EKREL", {"NKDIR": 1, "KA1": [0., 0., 0.], "KE1": [1., 0., 0.]}),
    ("EKREL", {"F-SURF": True, "ESLICE": .5}),
    ("VBPES", {"GEOMETRY": 3, "TETPH": 45., "PHIPH": 90., "ImEFIN": .02}),
    ("STONER", {"ENERGY.EMINEV": 0., "ENERGY.EMAXEV": 0., "SITES.NL": [3]}),
    ("MEPLOT", {"IPRINT": 3, "NEPHOT": 1, "EPHOT": 150., "NONMAG": True}),
    pytest.param("MECHECK", {"PRINT": 3, "ERYDI": [-.1, .02], "ERYDF": [.9, .03],
                              "ITSEL": 2, "NONMAG": True},
                 marks=pytest.mark.filterwarnings("ignore:^MECHECK BAND uses TASK.ERYDI:ase2sprkkr.common.warnings.DataValidityWarning")),
    ("WFPLOT", {"PRINT": 3, "ENERGY.EMINEV": 2., "SITES.NL": [4]}),
    *((task, {"PNVEC": [0., 0., 1.], "PPVEC1": [1., 0., 0.],
              "TAU.TAUDIR": "Fe.tau.dir", "TAU.TAUPATH": "cache",
              "MEMODE": 2, "CONTROL.NONMAG": True,
              "SHFT": True, "NPN": 51, "NPP": 51}) for task in ("COMPTON", "POSANI")),
    *(("PLOTPRS", {"MODE.MODE": mode, "CONTROL.SFNFIL": "custom.sfn"})
      for mode in ("NREL", "SREL", "SP-SREL", "FREL")),
    *(("DOS", {"MODE.MODE": mode, "ENERGY.EMINEV": -10., "ENERGY.EMAXEV": 5.})
      for mode in ("NREL", "SREL", "SP-SREL")),
    *((task, {"ENERGY.EMINEV": -5., "ENERGY.EMAXEV": 10., "ENERGY.NE": 80,
              **({"MODE.MODE": mode} if mode else {})})
      for task, mode in (("FSCAT", None), ("SOCPAR", None),
                         *(("PSHIFT", mode) for mode in ("NREL", "SREL", "SP-SREL", "FREL")))),
    *(("SCF", {"SCF.ALG": algorithm}) for algorithm in ("ANDERSON", "TCHEBY")),
    ("TDOBS", {"TAU.TAUDIR": "old.tau.dir", "TAU.TAUPATH": "cache"}),
    ("CHILANDAU", {"NSHLCLU": 0, "SELECT": ["Fe", "Co"], "PRINT": 2}),
    ("CHI", {"MODE.PRINT": 2, "CHIPRINT": 3, "NOSYMCHI": True, "MODE.OP": "BROOKS"}),
    ("TORQUE", {"THETAQ": [90., 45.], "PHIQ": [0., 90.]}),
    ("XAS", {"IT": 2, "CL": "3D", "POLOBS": "C", "OUTPUT": "SIGMA",
             "FRAMEGAM": 20., "ENERGY.EMAX": 2.}),
    ("XES", {"IT": 2, "CL": "3D", "POLOBS": "C", "TAUCORE": [.4, .6],
             "FRAMETET": 30., "WRREGIRR": True}),
    ("XRS", {"NE3": 60, "EMAX3": 10., "TSELECT": 1, "TAUCORE": [.3, .5], "POLOBS": "C"}),
])
def test_explicit_native_roundtrip(tmp_path, task, values):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "rotated.pot" if task == "TORQUE" else "Fe.pot"
    values = {key if "." in key else "TASK." + key: value for key, value in values.items()}
    if task in ("MEPLOT", "MECHECK", "WFPLOT"):
        print_key = "IPRINT" if task == "MEPLOT" else "PRINT"
        p.CONTROL.PRINT = 2
        assert p.TASK[print_key]() == 2
        assert f"{print_key}=" not in p.TASK.to_string()
    momentum = task in ("COMPTON", "POSANI")
    if momentum:
        p.TASK.PNMAX = 3.
        defaults = p.to_string()
        split = task == "COMPTON"
        assert defaults.count("\tSPLITSS\n") == (2 if split else 0)
        assert ("GRID={5,5}" if split else "GRID={5}") in defaults
        assert ("NE={30,50}" if split else "NE={30}") in defaults
        if not split:
            assert "\tRDTAU\n" in defaults
        assert "EMAX=" not in defaults and "ImE=0.01" in defaults
    path = tmp_path / "options.in"
    if task == "PLOT2DPR":
        p.TASK.TASK = "PLOT2DPOT"
        path.write_text(p.to_string(validate=True))
        assert InputParameters.from_file(path).TASK.TASK() == "PLOT2DPOT"
        p.TASK.TASK = "PLOT2DRHO"
        with pytest.warns(DataValidityWarning, match="still writes potential"):
            text = p.to_string(validate=True)
        assert p._definition.read_from_string(text).TASK.TASK() == "PLOT2DRHO"
        p.TASK.TASK = "PLOT2DPR"
    p.set(values)
    strict = task in ("AES", "APS", "NRAES", "T1", "PLOT2DPR", "PLOTPRS", "TDOBS",
                      "FSCAT", "PSHIFT", "SOCPAR", "CLXPS", "EKREL", "VBPES",
                      "STONER", "MEPLOT", "MECHECK", "WFPLOT")
    if task in ("TORQUE", "XAS", "XES", "XRS"):
        p.save_to_file(path, atoms=False)
        parsed = InputParameters.from_file(path)
        assert parsed.task_name == task
    else:
        text = p.to_string(validate=True) if strict else p.to_string()
        if momentum or task == "PLOT2DPR":
            path.write_text(text)
            parsed = InputParameters.from_file(path)
            assert parsed.task_name == task
        else:
            parsed = p._definition.read_from_string(text)
    if momentum:
        assert parsed.TASK.TASK() == task
        assert parsed.task_definition.mpi and parsed.TASK.NPMAX() == 250
        assert pickle.loads(pickle.dumps(parsed)).to_string() == text
    if task in ("AES", "APS", "NRAES", "PLOT2DPR", "FSCAT", "PSHIFT", "SOCPAR",
                "CLXPS", "EKREL", "VBPES", "MECHECK"):
        assert parsed.to_string() == text
    if task not in ("AES", "APS", "NRAES", "PLOT2DPR"):
        checked = {
            "OPTABS": ("TASK.NEB", "TASK.FRAMEGAM"),
            "SIGMA": ("ENERGY.NE", "TASK.SIGSPROJ", "TASK.FRAMEGAM", "TASK.SP_NO_ALPHA"),
        }.get(task, values)
        for key in checked:
            section, name = key.split(".")
            expected = None if key == "MODE.MODE" and values[key] == "FREL" else values[key]
            np.testing.assert_equal(parsed[section][name](), expected)
    if task in ("FSCAT", "PSHIFT", "SOCPAR"):
        assert "EMINEV=-5.0" in text and "EMAXEV=10.0" in text
        assert "\tEMAX=" not in text and "\tEMIN=" not in text
        if task != "PSHIFT" or values["MODE.MODE"] == "FREL":
            parsed.ENERGY.set({"GRID": [5, 3], "NE": [20, 30], "SPLITSS": True, "ImE": .01})
            with pytest.warns(DataValidityWarning) as records:
                parsed.validate("save")
            messages = " ".join(str(w.message) for w in records)
            for expected in ("resets ENERGY.ImE", "disables ENERGY.SPLITSS", "only the first ENERGY path"):
                assert expected in messages
            if task == "PSHIFT":
                assert "unwraps phases" in messages
            elif task == "SOCPAR":
                assert "projected onto the real axis" in messages
    if momentum:
        parsed.TASK.PNVEC.clear()
        parsed.TASK.PPVEC2 = [0., 1., 0.]
        parsed.validate("save")
        parsed.TASK.SHFT_PP = True
        with pytest.raises((DataValidityError, DataValidityErrors), match="at most one"):
            parsed.validate("save")
        parsed.TASK.SHFT_PP.clear()
        parsed.TASK.EMD2D = True
        with pytest.raises((DataValidityError, DataValidityErrors), match="scaling twice"):
            parsed.validate("save")
        parsed.TASK.PNMAX.clear()
        parsed.validate("save")
        parsed.TASK.EMD2D.clear()
        with pytest.warns(DataValidityWarning, match="one point"):
            parsed.validate("save")
    if task == "SCF":
        assert pickle.loads(pickle.dumps(parsed)).to_string() == parsed.to_string()
        if values["SCF.ALG"] == "TCHEBY":
            parsed.SCF.FULLPOT = True
            with pytest.raises((DataValidityError, DataValidityErrors), match="TCHEBY"):
                parsed.validate("save")
    if task == "DOS":
        assert "EMINEV=-10.0" in text and "EMAXEV=5.0" in text
        assert "EMIN=" not in text and "EMAX=" not in text
        parsed.validate("save")
        if values["MODE.MODE"] == "NREL":
            parsed.ENERGY.set({"EMINEV": None, "EMAXEV": None})
            parsed.ENERGY.NE = 1
            for grid in (2, 3):
                parsed.ENERGY.GRID = [grid]
                with pytest.raises((DataValidityError, DataValidityErrors), match="two energy"):
                    parsed.validate("save")
            parsed.ENERGY.GRID = [0]
            parsed.validate("save")
    if task == "PLOT2DPR":
        assert "NB=1" in text
    if task == "CLXPS":
        assert "ANGQ0=" in text and "ANGK0=" in text
    if task == "EKREL":
        assert (("KA1=" in text and "KE1=" in text) if "TASK.NKDIR" in values
                else ("F-SURF" in text and "ESLICE=0.5" in text))
    if task in ("MEPLOT", "MECHECK", "WFPLOT"):
        assert parsed.CONTROL.PRINT() == 2 and f"\t{print_key}=3" in p.TASK.to_string()
        if task != "WFPLOT":
            assert "NONMAG" in p.TASK.to_string() and not p.CONTROL.NONMAG()
        if task == "MEPLOT":
            assert "NEPHOT=" not in text and "EPHOT=150.0" in text
        elif task == "MECHECK":
            assert "IPRINT" not in text
        else:
            assert "\tEMINEV=2.0" in text and "\tEMAXEV=2.0" in text
            assert "\tEMIN=" not in text and "\tEMAX=" not in text
            assert parsed.TASK.L() is None
            parsed.TASK.L = 4
            with pytest.raises(DataValidityError, match="smaller than SITES.NL"):
                parsed.validate("save")
            parsed.TASK.L = 3
            parsed.validate("save")
    if task == "PLOTPRS":
        assert "SFNFIL=custom.sfn" in text
    if task == "CHILANDAU":
        parsed.TASK.EXCLUDE = ["Co"]
        with pytest.raises((DataValidityError, DataValidityErrors), match="mutually exclusive"):
            parsed.validate("save")
    if task == "TDOBS":
        assert parsed.TASK.TASK() == parsed.CONTROL.ADSI() == "TDOBS"
        assert not parsed.task_definition.mpi and parsed.task_definition.executable == "kkrgen"
