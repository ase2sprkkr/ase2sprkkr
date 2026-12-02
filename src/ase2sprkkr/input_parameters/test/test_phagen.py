import pytest
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("PHAGEN")
    p.CONTROL.POTFIL = "Cu.pot"
    return p


@pytest.mark.parametrize("mode", ["NREL", "SREL"])
def test_no_invented_relativity_ban(mode):
    p = parameters()
    p.MODE.MODE = mode
    p.validate("save")
