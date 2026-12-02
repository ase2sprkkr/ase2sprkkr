import pytest
from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


@pytest.fixture(params=["APS", "NRAES"])
def task(request):
    return request.param


@pytest.fixture
def p(task):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_explicit_options_round_trip(p, task):
    values = {"IT": 2, "CL": "3D", "CALCLS": True, "OUTGNU": True}
    if task == "APS":
        values["GAMMA"] = .2
    p.TASK.set(values)
    text = p.to_string(validate=True)
    assert p._definition.read_from_string(text).to_string() == text


def test_invalid_shell(p):
    p.TASK.CL = "1P"
    with pytest.raises(DataValidityError, match="l < n"):
        p.validate("save")


def test_unsupported_sixth_shell(p):
    with pytest.raises(DataValidityError, match="TASK.CL"):
        p.TASK.CL = "6S"


def test_mode_override_warning(p):
    p.MODE.MODE = "SP-SREL"
    with pytest.warns(DataValidityWarning, match="forces IREL"):
        p.validate("save")


def test_disabled_broadening_warning():
    p = InputParameters.create("APS")
    p.CONTROL.POTFIL = "Fe.pot"
    p.TASK.GAMMA = 0.0
    with pytest.warns(DataValidityWarning, match="disables"):
        p.validate("save")


def test_capacity_rejected(p):
    p.ENERGY.NE = 1
    with pytest.raises(DataValidityError, match="two DOS energies"):
        p.validate("save")
