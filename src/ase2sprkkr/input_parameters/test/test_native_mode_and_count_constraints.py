"""Native mode constraints and bounded integer options across task definitions."""

import pytest
from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError, DataValidityErrors


@pytest.mark.parametrize("task,option,value,message", [
    (task, "OP", method, "does not support MODE.OP" if task == "WFPLOT" else "does not support")
    for task in ("AES", "CLXPS", "PLOT2DPR", "PLOTPRS", "T1", "MECHECK", "WFPLOT",
                 "APS", "NRAES", "FSCAT", "PSHIFT", "SOCPAR")
    for method in ("DMFT", "LDA+U")
] + [
    (task, "MODE", mode, message)
    for tasks, modes, message in [
        (("AES","CLXPS","VBPES","MECHECK"), ("NREL","SREL","SP-SREL"), "IREL=3"),
        (("STONER",), ("NREL","SREL","SP-SREL"), "WAVFUN_READ_REL"),
        (("T1",), ("NREL","SREL"), "not available"),
        (("JALF","JORB"), ("NREL","SREL","SP-SREL"), "use FREL"),
    ] for task in tasks for mode in modes
])
@pytest.mark.filterwarnings("ignore:^MECHECK BAND uses TASK.ERYDI:ase2sprkkr.common.warnings.DataValidityWarning")
def test_native_mode_restriction(task, option, value, message):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "Fe.pot"
    p.MODE[option].set(value)
    with pytest.raises(DataValidityError, match=message):
        p.validate("save")


@pytest.mark.parametrize("task,section,option,value", [
    (task, "ENERGY", "NE", value)
    for task in ("BONDING","BSDOSIJ","PHAGEN","PLOTPRS","TORQUE","FSCAT","PSHIFT","SOCPAR","JXC")
    for value in (0,-1)
] + [
    ("BONDING","ENERGY","NE",1),
    *((task,"ENERGY","NE",0) for task in ("JALF","JORB","FMAG")),
    *(("AES","TASK","NEME",value) for value in (0,1,2)),
    *(("EKREL","TASK",key,value) for key,value in (("NE",1),("NK",1),("NKDIR",10))),
    *(("PLOT2DPR","TASK",key,0) for key in ("NA","NB")),
    *((task,"TASK",key,value) for task in ("MEPLOT","WFPLOT") for key,value in (("ITSEL",0),("L",-1))),
    ("MEPLOT","TASK","NEPHOT",0), ("MEPLOT","TASK","SEFIN",4),
])
def test_invalid_native_count(task, section, option, value):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "Fe.pot"
    with pytest.raises(DataValidityError):
        p[section][option].set(value)


# Keep per-task declarations explicit: sharing a validator does not prove that
# each native task selects it.
@pytest.mark.parametrize("task,section,option,value", [
    *(("BONDING", s, n, v) for s, n, v in [
        ("TAU", "BZINT", "POINTS"), ("TAU", "MOL", False),
        ("MODE", "MODE", "NREL"), ("MODE", "MODE", "SREL"), ("MODE", "MODE", "SP-SREL"),
        ("ENERGY", "SPLITSS", True), ("ENERGY", "GRID", [3, 5]), ("ENERGY", "NE", [300, 30]),
    ]),
    *(("BSDOSIJ", s, n, v) for s, n, v in [
        ("ENERGY", "GRID", 5), ("ENERGY", "GRID", [3, 5]),
        ("ENERGY", "NE", [30, 10]), ("ENERGY", "SPLITSS", True),
        ("MODE", "MODE", "NREL"), ("MODE", "MODE", "SREL"),
        ("MODE", "MODE", "SP-SREL"), ("CONTROL", "NONMAG", True),
        ("TAU", "BZINT", "WEYL"),
    ]),
    *(("PHAGEN", s, n, v) for s, n, v in [
        ("SCF", "FULLPOT", True), ("SCF", "VXC", "PBE"), ("SCF", "VXC", "PW92"),
        ("MODE", "OP", "DMFT"), ("MODE", "OP", "LDA+U"),
        ("ENERGY", "SPLITSS", True), ("ENERGY", "GRID", [5, 3]), ("ENERGY", "NE", [32, 10]),
    ]),
    *(("STONER", "ENERGY", n, v) for n, v in [
        ("GRID", 3), ("NE", 2), ("ImE", .01), ("SPLITSS", True), ("EMIN", -.2), ("EMAXEV", 1.),
    ]),
    *((task, "ENERGY", n, v) for task, grid, ne in [
        ("JALF", [5, 3], [30, 10]), ("JORB", [5, 3], [30, 10]),
        ("FMAG", [5, 3], [30, 10]), ("TORQUE", [8, 3], [36, 10]),
    ] for n, v in [("SPLITSS", True), ("GRID", grid), ("NE", ne)]),
])
def test_native_save_restriction(task, section, option, value):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = {"BONDING": "molecule.pot", "PHAGEN": "Cu.pot",
                        "TORQUE": "rotated.pot"}.get(task, "Fe.pot")
    p[section][option].set(value)
    with pytest.raises(DataValidityError):
        p.validate("save")


@pytest.mark.parametrize("section,option,value,message", [
    *(("MODE", "MODE", mode, "FREL") for mode in ("NREL", "SREL", "SP-SREL")),
    ("CONTROL", "NONMAG", True, "FREL"),
    ("ENERGY", "GRID", [3], "GRID=0"),
])
def test_gilbert_save_restriction(section, option, value, message):
    p = InputParameters.create("GILBERT")
    p.CONTROL.POTFIL.set("Fe.pot")
    p[section][option].set(value)
    with pytest.raises((DataValidityError, DataValidityErrors), match=message):
        p.validate("save")
