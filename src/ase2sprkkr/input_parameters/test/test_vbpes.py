import pytest
from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("VBPES")
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_custom_geometry_round_trip():
    p = parameters()
    p.TASK.set({"GEOMETRY": 3, "TETPH": 45.0, "PHIPH": 90.0, "ImEFIN": .02})
    text = p.to_string(validate=True)
    assert p._definition.read_from_string(text).to_string() == text


def test_custom_vector_geometry():
    p = parameters()
    p.TASK.set({"GEOMETRY": 4, "QVECPH": [1.0, 0.0, 1.0]})
    p.validate("save")


@pytest.mark.parametrize("name", ["QVEC", "QVECPH", "NSPIN"])
def test_zero_vector_rejected(name):
    p = parameters()
    p.TASK[name].set([0.0, 0.0, 0.0])
    with pytest.raises(DataValidityError, match="nonzero"):
        p.validate("save")


def test_custom_geometry_needs_direction():
    p = parameters()
    p.TASK.GEOMETRY = 3
    with pytest.raises(DataValidityError, match="Custom geometry"):
        p.validate("save")
    p.TASK.TETPH = 45.0
    with pytest.raises(DataValidityError, match="requires PHIPH"):
        p.validate("save")


def test_final_state_flag_precedence():
    p = parameters()
    p.TASK.set({"USETFIN": True, "USETAUNN": True})
    with pytest.warns(DataValidityWarning, match="disables USETAUNN"):
        p.validate("save")


def test_grv_rejected():
    with pytest.raises(DataValidityError):
        parameters().TASK.ME = "GRV"
