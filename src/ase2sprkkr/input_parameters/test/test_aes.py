import pytest
from ase2sprkkr.common.warnings import DataValidityError
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("AES")
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_explicit_options_round_trip():
    p = parameters()
    p.TASK.set({"IT": 2, "CL": "3D", "NEME": 12, "PRINTME": True, "PRINTAME": True})
    text = p.to_string(validate=True)
    assert p._definition.read_from_string(text).to_string() == text


def test_invalid_shell():
    p = parameters()
    p.TASK.CL = "1P"
    with pytest.raises(DataValidityError, match="l < n"):
        p.validate("save")
    with pytest.raises(DataValidityError):
        p.TASK.CL = "6S"


def test_capacity_minimum():
    p = parameters()
    p.ENERGY.NE = 2
    with pytest.raises(DataValidityError, match="three TAU energies"):
        p.validate("save")


def test_core_cache_name_table_limit():
    p = parameters()
    p.TASK.CL = "4F"
    with pytest.raises(DataValidityError, match="STRME"):
        p.validate("save")
