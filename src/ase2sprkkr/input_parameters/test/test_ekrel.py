"""EKREL defaults, numbered paths and separation of search energies."""
import pytest
from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("EKREL")
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_manual_path_round_trip():
    p = parameters()
    p.TASK.set({"NKDIR": 1, "KA1": [0.0, 0.0, 0.0], "KE1": [1.0, 0.0, 0.0]})
    text = p.to_string(validate=True)
    assert "KA1=" in text and "KE1=" in text
    assert p._definition.read_from_string(text).to_string() == text


def test_missing_manual_endpoint_rejected():
    p = parameters()
    p.TASK.NKDIR = 1
    with pytest.raises(DataValidityError, match="requires both"):
        p.validate("save")


def test_zero_length_segment_rejected():
    p = parameters()
    p.TASK.set({"NKDIR": 1, "KA1": [0.0, 0.0, 0.0], "KE1": [0.0, 0.0, 0.0]})
    with pytest.raises(DataValidityError, match="nonzero segment"):
        p.validate("save")


def test_search_window_rejected():
    p = parameters()
    p.TASK.EMAX = 0.0
    with pytest.raises(DataValidityError, match="EMIN < TASK.EMAX"):
        p.validate("save")


def test_fermi_slice_round_trip():
    p = parameters()
    p.TASK['F-SURF'].set(True)
    p.TASK.ESLICE = 0.5
    text = p.to_string(validate=True)
    assert "F-SURF" in text and "ESLICE=0.5" in text
    assert p._definition.read_from_string(text).TASK.ESLICE() == 0.5
    p.TASK.ESLICE = 2.0
    with pytest.raises(DataValidityError, match="ESLICE"):
        p.validate("save")
