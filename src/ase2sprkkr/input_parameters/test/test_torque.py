import numpy as np
import pytest
from ase2sprkkr.common.warnings import DataValidityError
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("TORQUE")
    p.CONTROL.POTFIL = "rotated.pot"
    return p


def test_site_angles(tmp_path):
    p = parameters()
    p.TASK.THETAQ = [90., 45.]
    p.TASK.PHIQ = [0., 90.]
    path = tmp_path / "sites.in"
    p.save_to_file(path, atoms=False)
    q = InputParameters.from_file(path)
    assert q.TASK.THETAQ().tolist() == [90., 45.]
    assert q.TASK.PHIQ().tolist() == [0., 90.]


@pytest.mark.parametrize("name", ["THETAQ", "PHIQ"])
def test_empty_angles(name):
    with pytest.raises(DataValidityError):
        parameters().TASK[name].set([])


@pytest.mark.parametrize("name,value", [("THETAQ", np.nan), ("PHIQ", np.inf)])
def test_nonfinite_angles(name, value):
    p = parameters()
    p.TASK[name].set([value])
    with pytest.raises(DataValidityError):
        p.validate("save")
