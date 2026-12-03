import pytest

from ...input_parameters.input_parameters import InputParameters
from ...potentials.potentials import Potential
from ..calculator import SPRKKR


@pytest.mark.parametrize("options", [{}, {"NITER": 3}])
def test_constructor_kwargs_configure_input_parameters(options):
    calculator = SPRKKR(options=options, NITER=5)
    assert calculator.get("NITER") == 5
    if not options:
        assert SPRKKR.InputParameters is InputParameters
        assert SPRKKR.Potential is Potential
        calculator.set("ENERGY.NE", 11111)
        assert calculator.get("NE") == calculator.input_parameters.ENERGY.NE() == 11111
        calculator.change_task("DOS", retain_values=True)
        assert calculator.input_parameters.TASK.TASK() == "DOS"
        assert calculator.get("NE") == 11111
        calculator.input_parameters = "PHAGEN"
        assert calculator.input_parameters.TASK.TASK() == "PHAGEN"
        assert calculator.get("NE") != 11111


def test_constructor_rejects_unknown_parameter_keyword():
    with pytest.raises(KeyError, match="NOT_A_SPRKKR_OPTION"):
        SPRKKR(NOT_A_SPRKKR_OPTION=1)
