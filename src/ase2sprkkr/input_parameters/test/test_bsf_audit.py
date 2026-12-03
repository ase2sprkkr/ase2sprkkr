"""Native BSF grid and K-K denominator regressions."""
import pytest
from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError, DataValidityErrors


def parameters():
    p = InputParameters.create("BSFKK")
    p.CONTROL.POTFIL.set("Fe.pot")
    p.TASK.NK1.set(10)
    p.TASK.NK2.set(10)
    p.TASK.K1.set([1., 0., 0.])
    p.TASK.K2.set([0., 1., 0.])
    return p


@pytest.mark.parametrize("option,value", [
    ("TASK.NK1", 1), ("TASK.NK2", 1),
    ("TASK.K2", [float("nan"), 1., 0.]),
    ("ENERGY.NE", [0]),
])
def test_invalid(option, value):
    p = parameters()
    with pytest.raises((DataValidityError, DataValidityErrors, ValueError)):
        p.set({option: value})
        p.validate("save")
