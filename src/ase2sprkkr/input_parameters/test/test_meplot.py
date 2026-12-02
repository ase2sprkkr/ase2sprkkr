"""ME_PLOT input syntax, omitted defaults and photon-loop pitfalls."""


import pytest

from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("MEPLOT")
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_iprint_inherits_control_and_uses_the_correct_key():
    p = parameters()
    p.CONTROL.PRINT = 2
    assert p.TASK.IPRINT() == 2
    assert "IPRINT=" not in p.TASK.to_string()
    p.TASK.IPRINT = 3
    text = p.to_string(validate=True)
    assert "\tIPRINT=3" in text
    assert p._definition.read_from_string(text).TASK.IPRINT() == 3


def test_explicit_default_nephot_is_not_written():
    p = parameters()
    p.TASK.NEPHOT = 1
    p.TASK.EPHOT = 150.0
    text = p.to_string(validate=True)
    assert "NEPHOT=" not in text
    assert "EPHOT=150.0" in text
    assert p._definition.read_from_string(text).TASK.EPHOT() == 150.0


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


@pytest.mark.parametrize("bounds, message", [
    ({"EPHOTMIN": 10.0}, "requires both"),
    ({"EPHOTMAX": 100.0}, "requires both"),
    ({"EPHOTMIN": 100.0, "EPHOTMAX": 10.0}, "must be >="),
])
def test_invalid_photon_scan_bounds(bounds, message):
    p = parameters()
    p.ENERGY.NE = 1
    p.TASK.set({"NEPHOT": 5, **bounds})
    with pytest.raises(DataValidityError, match=message):
        p.validate("save")


@pytest.mark.parametrize("bounds", [{"EPHOTMIN": 10.0}, {"EPHOTMAX": 100.0},
                                  {"EPHOTMIN": 10.0, "EPHOTMAX": 100.0}])
def test_range_without_photon_scan_is_rejected(bounds):
    p = parameters()
    p.TASK.set(bounds)
    with pytest.raises(DataValidityError, match="require NEPHOT>1"):
        p.validate("save")


def test_core_uses_final_energy_grid_and_shell_without_photon_input():
    p = parameters()
    p.TASK.set({"INITIALSTATE": "CORE", "CL": "1S", "ITSEL": 2})
    p.ENERGY.set({"EMINEV": 0.0, "EMAXEV": 100.0})
    text = p.to_string(validate=True)
    assert "INITIALSTATE=CORE" in text and "CL=1S" in text and "ITSEL=2" in text
    assert p._definition.read_from_string(text).to_dict() == p.to_dict()
    p.TASK.EPHOT = 200.0
    with pytest.warns(DataValidityWarning, match="ignores TASK.EPHOT"):
        p.validate("save")


def test_core_shell_and_explicit_angular_cutoff_are_checked():
    p = parameters()
    p.TASK.INITIALSTATE = "CORE"
    p.TASK.CL = "1F"
    with pytest.raises(DataValidityError, match="l < n"):
        p.validate("save")
    p.TASK.CL = "4F"
    p.SITES.NL = 3
    with pytest.raises(DataValidityError, match="SITES.NL > l"):
        p.validate("save")
    p.SITES.NL = 4
    p.validate("save")


def test_unverified_nonrelativistic_basis_warns():
    p = parameters()
    p.MODE.MODE = "NREL"
    with pytest.warns(DataValidityWarning, match="relativistic kappa"):
        p.validate("save")


def test_task_nonmag_is_distinct_from_control_nonmag():
    p = parameters()
    p.TASK.NONMAG = True
    text = p.to_string(validate=True)
    assert "NONMAG" in p.TASK.to_string()
    assert not p.CONTROL.NONMAG()
    assert p._definition.read_from_string(text).TASK.NONMAG()
