"""GILBERT input constraints, without numerical response calculation."""
import pytest
from ._pytest_helpers import native_parameters
from ...common.warnings import DataValidityError, DataValidityWarning


def parameters(mode=None):
    p = native_parameters("GILBERT")
    p.TASK.SETFLUCT = mode
    return p


def test_mlin_spin():
    p = parameters("MLIN")
    task = p.TASK
    p.validate("save")
    for name in ("NFTET", "NFPHI"):
        with pytest.raises(DataValidityError):
            task[name].set(0)
    task.NFTET = 3
    with pytest.raises(DataValidityError, match="NFTET"):
        p.validate("save")
    task.NFTET.clear()
    with pytest.warns(DataValidityWarning, match="ignores DMAGDT"):
        task.DMAGDT = .01
    task.DMAGDT.clear()
    task.NFPHI = 2
    with pytest.raises(DataValidityError, match="DMAGDT"):
        p.validate("save")
    task.DMAGDT = .01
    task.NFTET = 4
    with pytest.warns(DataValidityWarning, match="Weiss"):
        p.validate("save")
    task.NFTET.clear()
    task.set(TMPMAX=300., NTMP=4)
    with pytest.raises(DataValidityError, match=r"DMAGDT\*T"):
        p.validate("save")
    task.TMPMAX = 200.
    p.validate("save")


def test_mlin_temperature_mesh():
    p = parameters("MLIN")
    task = p.TASK
    task.NTMP.set(4)
    with pytest.warns(DataValidityWarning, match="ignores NTMP"):
        p.validate("save")
    task.TMPMAX.set(100.)
    p.validate("save")
    task.TMPMIN.set(300.)
    with pytest.warns(DataValidityWarning, match="descending"):
        p.validate("save")
    task.NTMP.clear()
    with pytest.warns(DataValidityWarning, match="ignores TMPMAX"):
        p.validate("save")


def test_lattice_temperatures():
    p = parameters()
    task = p.TASK
    task.TMPMIN.set(100.)
    with pytest.raises(DataValidityError, match="together"):
        p.validate("save")
    task.TMPMAX.set(300.)
    task.NTMP.set(4)
    with pytest.raises(DataValidityError, match="NVIBRA"):
        p.validate("save")
    task.NVIBRA = 14
    with pytest.warns(DataValidityWarning, match="repeat temperatures"):
        p.validate("save")
    task.NVIBRA.clear()
    task.set(TMPMIN=0., NTMP=2)
    with pytest.warns(DataValidityWarning, match="does not advance temperatures"):
        p.validate("save")
    task.NVIBRA = 14
    p.validate("save")
    for name in ("NTMP", "NVIBRA"):
        with pytest.raises(DataValidityError):
            task[name].set(0)

