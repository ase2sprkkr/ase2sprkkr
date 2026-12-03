"""WFPLOT reader syntax, omitted defaults and source-level restrictions."""

from contextlib import nullcontext

import pytest

from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    result = InputParameters.create("WFPLOT")
    result.CONTROL.POTFIL = "Fe.pot"
    return result


@pytest.mark.parametrize("value", ["1/2", "+3/2", "-5/2", "+61/2", "-61/2"])
def test_mj_uses_fortran_fraction_syntax(value):
    p = parameters()
    p.TASK.MJ = value
    # BAND limits MJ only when the angular momentum is known.
    if "61" in value:
        p.TASK.L = 1
    expected = pytest.warns(DataValidityWarning, match="reduces TASK.MJ") if "61" in value else nullcontext()
    with expected:
        parsed = p._definition.read_from_string(p.to_string(validate=False))
    assert parsed.TASK.MJ() == value


def test_core_selection_and_source_mj_clamping():
    p = parameters()
    p.TASK.set({"STATE": "CORE", "CL": "1S", "MJ": "3/2", "ITSEL": 2})
    with pytest.warns(DataValidityWarning, match="reduces TASK.MJ"):
        text = p.to_string(validate=True)
    assert "STATE=CORE" in text and "CL=1S" in text and "ITSEL=2" in text
    p.TASK.MJ = "-1/2"
    p.validate("save")
    p.TASK.CL = "1F"
    with pytest.raises(DataValidityError, match="l < n"):
        p.validate("save")
