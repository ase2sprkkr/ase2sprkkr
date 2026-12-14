"""Native constraints shared across task definitions."""

from contextlib import nullcontext
import re

import pytest
from ._pytest_helpers import native_parameters, assert_invalid_configuration
from ...common.warnings import DataValidityError, DataValidityWarning


def _parameters(task):
    p = native_parameters(task, {"BONDING": "molecule.pot", "PHAGEN": "Cu.pot",
                                 "TORQUE": "rotated.pot"}.get(task, "Fe.pot"))
    if task in ("COMPTON", "POSANI"):
        p.TASK.PNMAX.set(3.0)
    elif task in ("POSANIPREP", "POSANITAU"):
        p.ENERGY.EMIN.set(-0.1)
        if task == "POSANITAU":
            p.ENERGY.EMAX.set(0.1)
    return p


# Directly rejected values are independent edits of the same task configuration.
# Test task-specific restrictions; shared MODE/TAU constructors need only representative cases.
_REJECTED_VALUES = {
    "ARPES": [("SPEC_EL.NT", 0), ("SPEC_STR.N_LAYER", 0), ("SPEC_STR.N_LAYDBL", [1]),
              ("TASK.INPVER", 2)],
    "AIPES": [("SPEC_EL.NT", 2), ("SPEC_EL.NP", 2), ("SPEC_EL.THETA", [0., 45.])],
    "BAND": [("SPEC_BAND.EIG_IME", 0.), ("SPEC_BAND.NEIGMAX", 0),
             ("ENERGY.IMV_INI_EV", -1.)],
    "CLPES": [("SPEC_PH.NPOL", 0), ("SPEC_PH.NPOL", 3)],
    "SPLEED": [("ENERGY.EMINEV", -1.), ("ENERGY.NE", [1]), ("SPEC_EL.POL0", [0., 0., 0.])],
    "AES": [("ENERGY.NE", 2), ("TASK.NEME", 2), ("TASK.CL", "4F")],
    "APS": [("ENERGY.NE", 1), ("TASK.CL", "6S")],
    "BONDING": [("TAU.BZINT", "POINTS"), ("TAU.MOL", False)],
    "BSDOSIJ": [("ENERGY.GRID", 5), ("CONTROL.NONMAG", True)],
    "BSFKK": [("TASK.NK1", 1)],
    "CHI": [("TAU.BZINT", "WEYL"), ("MODE.NCHIITER", 2)],
    "CHILANDAU": [("TASK.CLURAD", -1.)],
    "CLXPS": [("TASK.ME", "NAB")],
    "COMPTON": [("TAU.BZINT", "WEYL"), ("ENERGY.SPLITSS", False), ("ENERGY.GRID", [3, 5]),
                ("TASK.PNMAX", -1.), ("TASK.PPMAX", -1.), ("TASK.NPMAX", 1), ("TASK.NPMAX", 10001),
                ("TASK.MEMODE", 3), ("TASK.NPN", 0), ("TASK.USE_PEQUIV", 3)],
    "DOS": [("ENERGY.NE", [0]), ("ENERGY.ImE", -.01), ("ENERGY.GRID", 11)],
    "EKREL": [("ENERGY.NE", 2), ("TASK.NE", 1), ("TASK.NE", 4001), ("TASK.NK", 1), ("TASK.KA", [[0., 0., 0.]] * 10)],
    "FMAG": [("MODE.MODE", "SREL"), ("MODE.MODE", "SP-SREL"), ("ENERGY.GRID", 3)],
    "FSCAT": [("ENERGY.ImE", .01), ("SITES.NL", 1)],
    "GILBERT": [("ENERGY.GRID", 3), ("ENERGY.NE", 2), ("CONTROL.NONMAG", True)],
    "JALF": [("ENERGY.GRID", 3)],
    "JXC": [("ENERGY.GRID", 3), ("CONTROL.NONMAG", True)],
    "MEPLOT": [("TASK.NEPHOT", 0), ("TASK.SEFIN", 4)],
    "NUCSSCPL": [("CONTROL.NONMAG", False), ("CONTROL.FINNUC", True)],
    "OPTABS": [("ENERGY.NE", 2), ("ENERGY.GRID", [3]),
               ("TASK.TEMPEL", 1.), ("TASK.OMEGA2", 0.),
               ("TASK.OMEGA1", 1.), ("TASK.NEB", 2)],
    "PHAGEN": [("MODE.OP", "DMFT"), ("SCF.VXC", "PBE"), ("SCF.FULLPOT", True)],
    "PLOT2DPR": [("TASK.NA", 0), ("TASK.AVEC", [1., 2.])],
    "PLOT2DRHO": [("SCF.FULLPOT", False)],
    "POSANI": [("ENERGY.GRID", 3), ("ENERGY.SPLITSS", True), ("TASK.SPLITSS", True),
               ("CONTROL.RDTAU", False)],
    "POSANIPREP": [("ENERGY.GRID", 5), ("ENERGY.NE", 2), ("SCF.FULLPOT", True)],
    "POSANITAU": [("ENERGY.GRID", 0)],
    "SCF": [("SITES.NL", []), ("SITES.NL", [3, -1])],
    "SIGMA": [("MODE.MODE", "SP-SREL")],
    "SOCPAR": [("ENERGY.SPLITSS", True), ("SITES.NL", 1), ("SITES.NL", 52), ("SITES.NL", [2, 3])],
    "STONER": [("ENERGY.EMAX", .2), ("ENERGY.EMAXEV", 1.), ("ENERGY.ImE", .01), ("ENERGY.GRID", 3),
               ("ENERGY.NE", 2), ("SITES.NL", [2, 3])],
    "T1": [("MODE.MODE", "SREL"), ("ENERGY.GRID", 1), ("ENERGY.NE", 20),
           ("CONTROL.RUNELOOP", False), ("CONTROL.PRINT", 0),
           ("SITES.NL", [3, 6])],
    "TORQUE": [("MODE.MODE", "SREL"), ("CONTROL.NONMAG", True),
               ("TASK.THETAQ", []), ("TASK.PHIQ", [])],
    "VBPES": [("TASK.ME", "GRV"), ("TASK.QVECPH", [0., 0., 0.])],
    "WFPLOT": [("TASK.L", -1), ("SCF.FULLPOT", True)],
    "XAS": [("TASK.IT", 0), ("TASK.DIPOL", 2)],
    "XES": [("TASK.TAUCORE", [-.1])],
    "XRS": [("TASK.NE3", 0), ("TASK.TSELECT", 3)],
}


@pytest.mark.parametrize("task", _REJECTED_VALUES)
def test_native_rejects_values(task):
    p = _parameters(task)
    for path, value in _REJECTED_VALUES[task]:
        section, option = path.split(".")
        expected_warnings = (pytest.warns(DataValidityWarning, match=r"Lengths differ: KA=10, KE=None|Item TASK[.]KA has to occur between 1 and 9 times")
                             if task == "EKREL" and path == "TASK.KA" else nullcontext())
        with expected_warnings:
            with pytest.raises((DataValidityError, ValueError),
                               match=path if task == "APS" and path == "TASK.CL" else None):
                p[section][option].set(value)
    if task == "AIPES":
        p.SPEC_EL.set(THETA=[30., 30.], PHI=[75., 75.])
        assert p.SPEC_EL.NT() == p.SPEC_EL.NP() == 1
        p.validate("save")
    if task == "SOCPAR":
        assert not p.ENERGY.SPLITSS()
        for nl in (2, 51):
            p.SITES.NL = nl
            p.validate("save")
        p.CONTROL.FSOHFF = True
        with pytest.raises(DataValidityError, match="requires a single energy contour") as exc:
            p.ENERGY.validate("setup")
        assert exc.value.paths == (("CONTROL", "FSOHFF"),)


def test_optabs_frequency_capacity():
    p = native_parameters("OPTABS")
    p.TASK.NOMEGA = 3
    with pytest.raises(DataValidityError, match="overflow"):
        p.validate("save")
    p.TASK.NEB = 3
    p.validate("save")


@pytest.mark.parametrize("task,values,message", [
    ("XRS", {"TASK.EMAX3": 4.}, "EMAX3 must be above ENERGY.EMAX"),
    ("JXC", {"TASK.JXC": False}, "At least one of TASK.JXC or TASK.DMI"),
    ("JXC", {"MODE.MODE": "SREL"}, "magnetic|magnetic calculation"),
    ("POSANI", {"TASK.OUTPUT_MODE": "MD2D", "TASK.SQQ_RESOLVED": True}, "not implemented"),
])
def test_native_completion_error(task, values, message):
    p = _parameters(task)
    expected_warnings = (pytest.warns(DataValidityWarning, match=r"JXC requires MODE[.]MODE=FREL or SP-SREL")
                         if task == "JXC" and "MODE.MODE" in values else nullcontext())
    with expected_warnings:
        p.set(values)
        with pytest.raises(DataValidityError, match=message):
            p.validate("save")


@pytest.mark.parametrize("task,values,message", [
    ("XAS", {"TASK.ME": "NAB"}, "forces DIPOL"),
    ("MEPLOT", {"MODE.MODE": "NREL"}, "relativistic kappa"),
    ("DOS", {"ENERGY.ImE": 0.}, "real axis"),
    ("WFPLOT", {"MODE.MODE": "NREL"}, "forces fully relativistic"),
    ("WFPLOT", {"ENERGY.NE": 3}, "only the first energy point"),
    ("PSHIFT", {"ENERGY.GRID": 5, "ENERGY.NE": 20}, "unwraps phases"),
    ("SOCPAR", {"ENERGY.GRID": 5, "ENERGY.NE": 20}, "projected onto the real axis"),
    ("PSHIFT", {"MODE.SOC": .5}, "without SOCTL"),
    ("SOCPAR", {"MODE.SOC": .5}, "SOCTL=1e-3"),
    ("PSHIFT", {"SITES.NL": 6}, "invalid legends"),
    ("MECHECK", {"TASK.ERYDI": [0., 0.]}, "magnitude"),
    ("MECHECK", {"TASK.NMEFORM": 2}, "overwrites"),
    ("MECHECK", {"ENERGY.NE": 10}, "ENERGY does not select"),
    ("XAS", {"TASK.NONDIPE2": True, "TASK.NONDIPM1": True}, "takes precedence"),
    ("PSHIFT", {"SITES.NL": [2,3], "MODE.MODE": "SP-SREL"}, "uninitialized"),
])
def test_native_save_warning(task, values, message):
    p = _parameters(task)
    # Some warnings are intentionally emitted both on edit and on save.
    match = re.escape(message)
    if task == "MECHECK":
        match += r"|MECHECK BAND uses TASK[.]ERYDI"
    if message in ("forces DIPOL", "ENERGY does not select"):
        p.set(values)
    else:
        with pytest.warns(DataValidityWarning, match=match):
            p.set(values)
    with pytest.warns(DataValidityWarning, match=match) as caught:
        p.validate("save")
    assert any(message in str(w.message) for w in caught)


@pytest.mark.parametrize("task,option,value,message", [
    ("SIGMA", "MODE.MODE", "NREL", "workflow is unverified"),
    ("BONDING", "MODE.MODE", "SP-SREL", "two-spin-block"),
    ("APS", "MODE.MODE", "FREL", "forces IREL"),
    ("APS", "TASK.GAMMA", 0., "disables"),
    ("FSCAT", "MODE.MODE", "NREL", "kappa/spin"),
    ("FSCAT", "SITES.NL", [2,3], "global maximum"),
    ("SOCPAR", "MODE.MODE", "NREL", "relativistic wave-function"),
    ("PLOTPRS", "TASK.HFF", True, "hyperfine"),
    ("PLOTPRS", "ENERGY.NE", 30, "radial data"),
    ("CLXPS", "TASK.ImE", 0., "replaces near-zero"),
])
def test_local_task_warnings(task, option, value, message):
    p = _parameters(task)
    # The generic warning-condition tests cover both edit and save phases.
    with pytest.warns(DataValidityWarning, match=message):
        p.set({option: value})


def test_sigma_grid_is_computed_and_checked_on_read(tmp_path):
    p = _parameters("SIGMA")
    assert [(file.pathname, file.kind) for file in p.result_files(tmp_path)] == [
        (str(tmp_path / "sigma?????.dat"), "pattern")
    ]
    assert p.ENERGY.GRID()[0] == "0"
    for path, value, message in (
        ("TASK.SIGSPROJ", [2, 1], "first"), ("TASK.SIGSPROJ", [1, 1], "duplicates"),
        ("TASK.SIGSPROJ", [1, 17], None), ("ENERGY.GRID", [5], "GRID"),
        ("ENERGY.SPLITSS", True, "SPLITSS"), ("ENERGY.ImE", 0., "ImE"),
        ("SCF.FULLPOT", True, "FULLPOT"),
    ):
        assert_invalid_configuration(p, {path: value}, match=message)
        section, name = path.split(".")
        p[section][name].clear()
    p.set({"CONTROL.NONMAG": True, "TASK.SIGSPROJ": [9]})
    p.validate("save")
    p.CONTROL.NONMAG.clear()
    p.ENERGY.NE.set(30)
    p.TASK.SIGSPROJ = [1, 2, 3]
    assert p.ENERGY.GRID()[0] == "5"
    text = p.to_string(validate=True)
    parsed = p._definition.read_from_string(text)
    assert parsed.TASK.SIGSPROJ().tolist() == [1, 2, 3]
    assert parsed.ENERGY.GRID.is_set()
    parsed.ENERGY.NE.set(1)
    assert parsed.ENERGY.GRID()[0] == "0"
    with pytest.warns(DataValidityWarning, match="ENERGY.GRID is fixed"):
        assert "GRID={0}" in parsed.to_string(validate=True)
    assert "GRID={5}" in text
    with pytest.raises(DataValidityError, match="GRID"):
        p._definition.read_from_string(text.replace("GRID={5}", "GRID={0}"), report_invalid="raise")


def test_stoner_single_energy():
    p = _parameters("STONER")
    energy = p.ENERGY
    assert all(energy[n]() is None for n in ("EMIN", "EMAX", "EMINEV", "EMAXEV"))
    assert p.SITES.NL() is None
    p.SITES.NL = 3
    energy.EMINEV = 0.
    parsed = p._definition.read_from_string(p.to_string(validate=True))
    assert parsed.ENERGY.EMINEV() == parsed.ENERGY["EMAXEV"]() == 0.
    energy.EMINEV.clear()
    for name, value in (("EMIN", .5), ("EMINEV", 2.)):
        upper = name.replace("MIN", "MAX")
        with pytest.warns(DataValidityWarning, match="nonstandard"):
            energy[name].set(value)
        assert energy[upper]() == value
        with pytest.warns(DataValidityWarning, match="nonstandard"):
            text = p.to_string(validate=True)
        assert f"{upper}={value}" in text
        with pytest.warns(DataValidityWarning, match="nonstandard"):
            parsed = p._definition.read_from_string(text)
        assert parsed.ENERGY[upper]() == value
        energy[name].clear()
        assert energy[upper]() is None
