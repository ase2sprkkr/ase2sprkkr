"""ME_PLOT input syntax, omitted defaults and photon-loop pitfalls."""


import numpy as np
import pytest

from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("MEPLOT")
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_complete_photon_scan_and_relative_initial_energy():
    p = parameters()
    p.TASK.set({"NEPHOT": 5, "EPHOTMIN": 10.0, "EPHOTMAX": 100.0})
    with pytest.raises(DataValidityError, match="overwrites"):
        p.validate("save")
    p.ENERGY.set({"NE": 1, "EMINEV": -2.0, "EMAXEV": -2.0})
    text = p.to_string(validate=True)
    assert "NEPHOT=5" in text
    assert "EPHOTMIN=10.0" in text and "EPHOTMAX=100.0" in text
    assert "\tEPHOT=" not in text
    assert "EMINEV=-2.0" in text and "EMAXEV=-2.0" in text
    parsed = p._definition.read_from_string(text)
    assert parsed.to_dict() == p.to_dict()
    p.TASK.set({"EPHOT": 200.0, "SEFIN": 1})
    with pytest.warns(DataValidityWarning) as warnings:
        p.validate("save")
    assert any("disables TASK.SEFIN" in str(w.message) for w in warnings)
    assert any("EPHOT is ignored" in str(w.message) for w in warnings)


@pytest.mark.parametrize("task", ("MEPLOT", "MECHECK"))
def test_core_uses_final_energy_grid_and_shell(task):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "Fe.pot"
    meplot = task == "MEPLOT"
    p.TASK.set({"INITIALSTATE": "CORE", "CL": "1F" if meplot else "1P"})
    with pytest.raises(DataValidityError, match="l < n"):
        p.validate("save")
    p.TASK.set({"CL": "1S", "ITSEL": 2})
    p.ENERGY.set({"EMINEV": 0., "EMAXEV": 100., **({} if meplot else {"NE": 20})})
    text = p.to_string(validate=True)
    parsed = p._definition.read_from_string(text)
    assert parsed.to_string() == text
    if meplot:
        assert "INITIALSTATE=CORE" in text and "CL=1S" in text and "ITSEL=2" in text
        assert parsed.to_dict() == p.to_dict()
    else:
        for key in ("ERYDI", "ERYDF"):
            np.testing.assert_array_equal(parsed.TASK[key](), p.TASK[key]())
    key, value, message = ("EPHOT", 200., "ignores TASK.EPHOT") if meplot else (
        "ERYDF", [.9, .02], "ERYDF is ignored")
    p.TASK[key].set(value)
    with pytest.warns(DataValidityWarning, match=message):
        p.validate("save")
    p.TASK[key].clear()
    p.TASK.CL = "4F"
    p.SITES.NL = 3
    with pytest.raises(DataValidityError, match="SITES.NL > l"):
        p.validate("save")
    p.SITES.NL = 4
    p.validate("save")
