import pytest
from ase2sprkkr.common.warnings import DataValidityError
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("BSDOSIJ")
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_selection(tmp_path):
    p = parameters()
    p.TASK.NSHLCLU = 2
    p.TASK.SELECT = ["Fe", "Co"]
    p.TASK.QREPONLY = True
    path = tmp_path / "selected.in"
    p.save_to_file(path, atoms=False)
    q = InputParameters.from_file(path)
    assert q.TASK.SELECT().tolist() == ["Fe", "Co"]
    assert q.TASK.NSHLCLU() == 2 and q.TASK.QREPONLY()
    p.TASK.EXCLUDE = ["Ni"]
    with pytest.raises(DataValidityError, match="mutually exclusive"):
        p.validate("save")
