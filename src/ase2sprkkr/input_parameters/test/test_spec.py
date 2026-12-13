"""Native photoemission and SPLEED input-domain contracts."""
import pytest

from ._pytest_helpers import native_parameters, assert_invalid_configuration
from ...common.warnings import DataValidityError


def test_clpes_modern_and_legacy_input():
    p = native_parameters("CLPES")
    p.ENERGY.NE = 1
    assert_invalid_configuration(p, {"SPEC_CL.IE_ICST": 7}, match="state count")
    p.TASK.INPVER = 0
    assert not p["SPEC_PH"].is_allowed()
    assert "SPEC_PH" not in p.to_string()
    p.validate("save")
    p.TASK.INPVER = 1
    assert p.SPEC_PH.is_allowed()
    p.SPEC_CL.IE_ICST.clear()
    p.SPEC_PH.NPOL = "2"
    p.validate("save")


def test_spleed_energy_and_polarization():
    p = native_parameters("SPLEED")
    energy, electron = p.ENERGY, p.SPEC_EL
    assert "EMIN" not in energy and "EMAX" not in energy
    energy.EMAXEV = 5.
    with pytest.raises(DataValidityError, match="EMINEV must not exceed EMAXEV") as exc:
        p.validate("save")
    assert exc.value.paths == (("ENERGY", "EMINEV"), ("ENERGY", "EMAXEV"))
    energy.EMAXEV.clear()
    assert electron.POL_E() == "PZ"
    electron.POL_E = "PY"
    p.validate("save")
    electron.POL_E.clear()
    for name in ("POL0", "POL0L"):
        electron[name].set([0.5, 0., 0.5])
        assert electron.POL_E() is None
        text = p.to_string(validate=True)
        assert "POL_E=" not in text
        parsed = p._definition.read_from_string(text)
        assert parsed.SPEC_EL[name]().tolist() == [0.5, 0., 0.5]
        if name == "POL0":
            electron.POL_E = "PX"
            with pytest.raises(DataValidityError, match="exactly one"):
                p.validate("save")
            electron.POL_E.clear()
        electron[name].clear()
    p.TASK.INPVER = 0
    assert not energy["EMINEV"].is_allowed() and not energy["EMAXEV"].is_allowed()
    assert not any(electron[name].is_allowed() for name in ("POL_E", "POL0", "POL0L"))
    p.validate("save")


def test_spec_energy_mesh():
    p = native_parameters("ARPES")
    e = p.ENERGY
    assert e.GRID().tolist() == ["1"]
    with pytest.raises((DataValidityError, ValueError)):
        e.GRID.set(3)
    p.CONTROL.FSOHFF = True
    with pytest.raises(DataValidityError, match="requires a single energy contour"):
        e.validate("setup")
    p.CONTROL.FSOHFF = False
    with pytest.raises(DataValidityError):
        e.EWORK_EV = -1.
    with pytest.raises(DataValidityError):
        p.SPEC_PH.EPHOT = 0.
    electron = p.SPEC_EL
    electron.Q2 = 0.5 + 0j
    assert electron.POL_E() is None
    assert "POL_E=" not in electron.to_string()
    electron.POL_E = "PX"
    assert electron.POL_E() == "PX"
    electron.POL_E.clear()
    electron.Q2.clear()
    p.TASK.INPVER = 0
    assert all(not e[name].is_allowed() for name in ("EWORK_EV", "IMV_INI_EV", "IMV_FIN_EV"))
    assert not p["SPEC_PH"].is_allowed()
    assert all(not p.SPEC_EL[name].is_allowed() for name in ("THETA", "PHI", "NT", "NP"))
    e.validate("setup")


def test_band_allows_zero_photon_energy():
    p = native_parameters("BAND")
    p.SPEC_PH.EPHOT = 0.
    p.SPEC_BAND.CALC_TRANS_PROB = True
    parsed = p._definition.read_from_string(p.to_string(validate=True))
    assert parsed.SPEC_PH.EPHOT() == 0.
    assert parsed.SPEC_BAND.CALC_TRANS_PROB()
