"""COMPTON momentum geometry, native input and output-mode constraints."""
import pytest

from ..input_parameters import InputParameters
from ._pytest_helpers import native_parameters, assert_equal
from ...common.warnings import DataValidityError, DataValidityWarning


def test_compton_momentum_grid(tmp_path):
    p = native_parameters("COMPTON")
    task = p.TASK
    task.PNMAX = 3.
    task.PPVEC1 = [1., 0., 0.]
    with pytest.raises(DataValidityError, match="supply both PPVEC1 and PPVEC2"):
        p.validate("save")
    task.set(PNVEC=[0., 0., 1.], PPVEC1=[1., 0., 1.])
    with pytest.raises(DataValidityError, match="perpendicular"):
        p.validate("save")
    task.PNVEC.clear()
    task.set(PPVEC1=[1., 0., 0.], PPVEC2=[0., 1., 0.])
    task.PNVEC = [0., 0., 1.]
    with pytest.warns(DataValidityWarning, match="PPVEC2 is inactive"):
        assert "PPVEC2=" not in p.to_string(validate=True)
    task.SHIFT = "SHFT"
    with pytest.warns(DataValidityWarning, match="49 points instead of 50|PPVEC2 is inactive") as caught:
        p.validate("save")
    assert any("49 points instead of 50" in str(w.message) for w in caught)
    task.PNVEC.clear()
    assert_equal(task.PPVEC2(), [0., 1., 0.])
    task.set(NPN=51, NPP=51, MEMODE=2)
    p.CONTROL.NONMAG = True
    p.TAU.set(TAUDIR="Fe.tau.dir", TAUPATH="cache")
    assert p.has_separate_single_site_energy_contour()
    task.SPLITSS = True
    assert p.has_separate_single_site_energy_contour()
    text = p.to_string(validate=True)
    path = tmp_path / "compton.in"
    path.write_text(text)
    parsed = InputParameters.from_file(path)
    assert parsed.task_name == "COMPTON"
    assert parsed.ENERGY.SPLITSS() and "\tSPLITSS\n" in parsed.TASK.to_string()
    assert parsed.TASK.SHIFT() == "SHFT"
    assert "SHIFT=" not in text
    assert parsed.to_string() == text
    assert_equal(parsed.to_dict(), p.to_dict())

    task.SHIFT = "SHFT_PP"
    task.NPN = 50
    p.validate("save")
    task.SHIFT = "SHFT_PN"
    with pytest.warns(DataValidityWarning, match="49 points instead of 50"):
        p.validate("save")
    task.SHIFT.clear()
    task.OUTPUT_MODE = "EMD2D"
    with pytest.raises(DataValidityError, match="scaling twice"):
        p.validate("save")
    task.PNMAX.clear()
    task.set(SHIFT="SHFT", NPP=50, PPMAX=0.)
    p.validate("save")
    task.OUTPUT_MODE.clear()
    with pytest.warns(DataValidityWarning, match="one point"):
        p.validate("save")
