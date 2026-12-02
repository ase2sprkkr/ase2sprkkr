import pytest
from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


@pytest.fixture(params=["JALF", "JORB", "FMAG"])
def task(request):
    return request.param


@pytest.fixture
def p(task):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_other_contour_warns(p):
    p.ENERGY.GRID = 3
    with pytest.warns(DataValidityWarning, match="GRID=5"):
        p.validate("save")


@pytest.mark.parametrize("mode", ["NREL", "SREL"])
def test_nonmagnetic_normalization_warning(mode):
    p = InputParameters.create("FMAG")
    p.CONTROL.POTFIL = "Fe.pot"
    p.MODE.MODE = mode
    with pytest.warns(DataValidityWarning, match="divide by zero"):
        p.validate("save")


def test_diagnostic_channel_capacity():
    p = InputParameters.create("JALF")
    p.CONTROL.POTFIL = "Fe.pot"
    p.SITES.NL = [2]
    with pytest.raises(DataValidityError, match="three channels"):
        p.validate("save")
    p.SITES.NL = [3]
    p.validate("save")
