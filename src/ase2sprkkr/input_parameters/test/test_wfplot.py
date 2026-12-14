"""WFPLOT reader syntax, omitted defaults and source-level restrictions."""

import pytest

from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ._pytest_helpers import native_parameters


def test_mj_uses_fortran_fraction_syntax():
    p = native_parameters("WFPLOT")
    for value in ("+3/2", "-5/2"):
        p.TASK.MJ = value
        parsed = p._definition.read_from_string(p.to_string(validate=False))
        assert parsed.TASK.MJ() == value

    # BAND limits MJ only when the angular momentum is known.
    p.TASK.MJ = "-61/2"
    p.TASK.L = 1
    with pytest.warns(DataValidityWarning, match="reduces TASK.MJ"):
        parsed = p._definition.read_from_string(p.to_string(validate=False))
    assert parsed.TASK.MJ() == "-61/2"

    for value in ("0/2", "2/2", "63/2", "1/3", "0.5"):
        with pytest.raises((DataValidityError, ValueError)):
            p.TASK.MJ.set(value)


def test_wfplot_state_switch():
    p = native_parameters("WFPLOT")
    p.SITES.NL = 4
    assert p.TASK.L() is None
    p.TASK.L = 4
    with pytest.raises(DataValidityError, match="smaller than SITES.NL"):
        p.validate("save")
    p.TASK.L = 3
    p.validate("save")
    p.TASK.STATE = "CORE"
    with pytest.warns(DataValidityWarning, match="reduces TASK.MJ"):
        p.TASK.set(CL="1S", MJ="3/2", ITSEL=2)
    with pytest.warns(DataValidityWarning, match="reduces TASK.MJ|TASK.L is inactive") as caught:
        text = p.to_string(validate=True)
    assert any("reduces TASK.MJ" in str(w.message) for w in caught)
    assert any("TASK.L is inactive" in str(w.message) for w in caught)
    assert "STATE=CORE" in text and "CL=1S" in text and "ITSEL=2" in text
    p.TASK.MJ = "-1/2"
    with pytest.warns(DataValidityWarning, match="TASK.L is inactive"):
        text = p.to_string(validate=True)
    assert "\tL=" not in text
    with pytest.raises(DataValidityError):
        p.TASK.CL = "1F"
    p.TASK.STATE = "BAND"
    assert p.TASK.L() == 3 and not p.TASK["CL"].is_allowed()
    with pytest.warns(DataValidityWarning, match="TASK.CL is inactive"):
        text = p.to_string(validate=True)
    assert "\tL=3" in text and "CL=" not in text

