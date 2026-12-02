"""PLOTPRS round trips and initialization requirements."""
import pytest
from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("PLOTPRS")
    p.CONTROL.POTFIL = "Fe.pot"
    return p


@pytest.mark.parametrize("mode", ["NREL", "SREL", "SP-SREL", "FREL"])
def test_no_invented_relativistic_restriction(mode):
    p = parameters()
    p.MODE.MODE = mode
    text = p.to_string(validate=True)
    assert p._definition.read_from_string(text).MODE.MODE() == p.MODE.MODE()


def test_hyperfine_flag_is_ignored():
    p = parameters()
    p.TASK.HFF = True
    with pytest.warns(DataValidityWarning, match="hyperfine"):
        p.validate("save")


def test_energy_count_does_not_define_plot_samples():
    p = parameters()
    p.ENERGY.NE = 30
    with pytest.warns(DataValidityWarning, match="radial data"):
        p.validate("save")


def test_explicit_shape_function_filename_round_trip():
    p = parameters()
    p.CONTROL.SFNFIL = "custom.sfn"
    text = p.to_string(validate=True)
    assert "SFNFIL=custom.sfn" in text
    assert p._definition.read_from_string(text).CONTROL.SFNFIL() == "custom.sfn"
