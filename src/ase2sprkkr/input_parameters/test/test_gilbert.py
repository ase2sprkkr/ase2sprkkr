"""GILBERT input constraints, without numerical response calculation."""
import pytest
from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError, DataValidityErrors

ERRORS = (DataValidityError, DataValidityErrors)


def parameters():
    p = InputParameters.create("GILBERT")
    p.CONTROL.POTFIL.set("Fe.pot")
    return p


def test_mlin_spin():
    p = parameters()
    p.TASK.SETFLUCT.set("MLIN")
    with pytest.raises(ERRORS, match="TMPMIN"):
        p.validate("save")
    p.TASK.TMPMIN.set(0.)
    p.TASK.TMPMAX.set(300.)
    p.TASK.NTMP.set(4)
    p.TASK.NFPHI.set(4)
    p.TASK.NFTET.set(4)
    with pytest.raises(ERRORS, match="DMAGDT"):
        p.validate("save")
    p.TASK.DMAGDT.set(0.001)
    p.TASK.TDEBYE.set(400.)
    p.TASK.NVIBRA.set(14)
    p.TASK.INITSVEC.set(0)
    q = p._definition.read_from_string(p.to_string())
    assert q.TASK.DMAGDT() == 0.001
    assert q.TASK.TDEBYE() == 400.


def test_m_t_file(tmp_path):
    p = parameters()
    p.TASK.SETFLUCT.set("M_T")
    with pytest.raises(ERRORS, match="FLUCTFIL"):
        p.validate("save")
    p.TASK.FLUCTFIL.set("mag.dat")
    p.validate("save")
    assert p.input_files(str(tmp_path)) == (str(tmp_path / "mag.dat"),)
    p.TASK.NTMP.set(4)
    with pytest.raises(ERRORS, match="temperature mesh"):
        p.validate("save")


def test_lattice_complete_mesh():
    p = parameters()
    p.TASK.TMPMIN.set(0.)
    with pytest.raises(ERRORS, match="together"):
        p.validate("save")
    p.TASK.TMPMAX.set(300.)
    p.TASK.NTMP.set(4)
    p.validate("save")


@pytest.mark.parametrize("name", ["NTMP","NVIBRA","NFTET","NFPHI"])
def test_positive_counts(name):
    p = parameters()
    with pytest.raises(ERRORS):
        p.TASK[name].set(0)
