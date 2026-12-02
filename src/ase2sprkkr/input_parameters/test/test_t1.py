"""T1 discovery and input safeguards against native initialization defects."""
import pytest
from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("T1")
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_zero_print_rejected():
    p = parameters()
    p.CONTROL.PRINT = 0
    with pytest.raises(DataValidityError, match="NN/MM"):
        p.validate("save")


def test_disabled_loop_rejected():
    p = parameters()
    p.CONTROL.RUNELOOP = False
    with pytest.raises(DataValidityError, match="initialize TAUT"):
        p.validate("save")


def test_energy_grid_is_overwritten():
    p = parameters()
    p.ENERGY.set({"GRID": 1, "NE": 20})
    with pytest.warns(DataValidityWarning, match="overwritten"):
        p.validate("save")


def test_relativistic_label_capacity():
    p = parameters()
    p.SITES.NL = 6
    with pytest.raises(DataValidityError, match="10 kappa labels"):
        p.validate("save")


def test_imaginary_fermi_energy_round_trip():
    p = parameters()
    p.ENERGY.ImE = 0.01
    text = p.to_string(validate=True)
    assert p._definition.read_from_string(text).ENERGY.ImE() == 0.01
