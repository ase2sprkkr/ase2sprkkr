"""ME_PLOT input syntax, omitted defaults and photon-loop pitfalls."""


import pytest

from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ._pytest_helpers import native_parameters


def test_complete_photon_scan_and_relative_initial_energy():
    p = native_parameters("MEPLOT")
    p.TASK.NEPHOT = 5
    p.TASK.EPHOTMAX = 100.
    with pytest.raises(DataValidityError, match="EPHOTMIN"):
        p.validate("save")
    p.TASK.EPHOTMAX.clear()
    p.TASK.EPHOTMIN = 100.
    with pytest.raises(DataValidityError, match="EPHOTMAX"):
        p.validate("save")
    for high in (10., 100.):
        with pytest.warns(DataValidityWarning, match="Non-increasing photon energies"):
            p.TASK.EPHOTMAX = high
        with pytest.warns(DataValidityWarning, match="Non-increasing photon energies"):
            p.validate("save")
    p.TASK.EPHOTMIN = 10.
    assert p.ENERGY.NE()[0] == 1
    p.ENERGY.NE = 300
    with pytest.raises(DataValidityError, match="overwrites"):
        p.validate("save")
    p.ENERGY.NE.clear()
    p.ENERGY.set({"EMINEV": -2.0, "EMAXEV": -2.0})
    text = p.to_string(validate=True)
    assert "\tEPHOT=" not in text
    parsed = p._definition.read_from_string(text)
    assert parsed.to_dict() == p.to_dict()
    with pytest.warns(DataValidityWarning, match="disables TASK.SEFIN"):
        p.TASK.SEFIN = 1
    with pytest.warns(DataValidityWarning, match="disables TASK.SEFIN"):
        assert p.to_string(validate=True) == text
    assert not any("_SE" in str(file) for file in p.result_files("."))

    p.TASK.NEPHOT = 1
    assert p.ENERGY.NE()[0] == 300
    assert p.TASK["EPHOTMIN"]() == 10.
    with pytest.warns(DataValidityWarning, match="is inactive"):
        fixed = p.to_string(validate=True)
    assert "NEPHOT=" not in fixed and "EPHOTMIN=" not in fixed and "EPHOTMAX=" not in fixed
    assert p.TASK.EPHOT() == 100. and "SEFIN=1" in fixed
    p.TASK["EPHOTMIN"].clear()
    p.TASK["EPHOTMAX"].clear()
    p.CONTROL.PRINT = 2
    assert p.TASK.IPRINT() == 2 and "IPRINT=" not in p.TASK.to_string()
    p.TASK.set(IPRINT=3, EPHOT=150., NONMAG=True)
    text = p.to_string(validate=True)
    parsed = p._definition.read_from_string(text)
    assert parsed.TASK.IPRINT() == 3 and parsed.CONTROL.PRINT() == 2
    assert parsed.TASK.NONMAG() and not parsed.CONTROL.NONMAG()
    assert parsed.TASK.EPHOT() == 150. and "NEPHOT=" not in text


@pytest.mark.parametrize("task", ("MEPLOT", "MECHECK"))
def test_core_uses_final_energy_grid_and_shell(task, tmp_path):
    p = native_parameters(task)
    meplot = task == "MEPLOT"
    if not meplot:
        assert not p.result_files(tmp_path)
        p.CONTROL.PRINT = 2
        assert p.TASK.PRINT() == 2 and "PRINT=" not in p.TASK.to_string()
        p.TASK.set(PRINT=3, ERYDI=[-.1, .02], ERYDF=[.9, .03], ITSEL=2, NONMAG=True)
        with pytest.warns(DataValidityWarning, match="MECHECK BAND uses TASK.ERYDI"):
            text = p.to_string(validate=True)
            parsed = p._definition.read_from_string(text)
            assert parsed.to_string() == text and "IPRINT" not in text
        assert parsed.TASK.PRINT() == 3 and parsed.CONTROL.PRINT() == 2
        assert parsed.TASK.NONMAG() and not parsed.CONTROL.NONMAG()
        p.TASK.ERYDI.clear()
        p.TASK.ERYDF.clear()
    p.TASK.INITIALSTATE = "CORE"
    p.TASK.set({"CL": "1S", "ITSEL": 2})
    p.ENERGY.set({"EMINEV": 0., "EMAXEV": 100., **({} if meplot else {"NE": 20})})
    text = p.to_string(validate=True)
    parsed = p._definition.read_from_string(text)
    assert parsed.to_string() == text
    if not meplot:
        assert [(file.pathname, file.kind) for file in p.result_files(tmp_path)] == [
            (str(tmp_path / f"MPZAZB_{pol}_*-*-*.dat"), "pattern") for pol in ("-", "z", "+")
        ]
        p.TASK.CL = "4F"
        p.SITES.NL = 3
        with pytest.raises(DataValidityError, match="SITES.NL > l"):
            p.validate("save")
        p.SITES.NL = 4
        p.validate("save")

    else:
        p.TASK.CL = "2P"
        p.SITES.NL = 1
        p.validate("save")
        for state, name, value in (("CORE", "CL", "4F"), ("BAND", "L", 3)):
            p.TASK.set(INITIALSTATE=state, **{name: value})
            p.SITES.NL = [2, 3]
            with pytest.raises(DataValidityError, match="global cutoff"):
                p.validate("save")
            p.SITES.NL = [1, 4]
            p.validate("save")
            p.TASK[name].clear()
