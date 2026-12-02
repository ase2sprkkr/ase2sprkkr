"""Regression tests for the EF workflow and native Stoner constraints."""
import pytest
from ase2sprkkr.common.warnings import DataValidityError
from ase2sprkkr.input_parameters.input_parameters import InputParameters


def parameters():
    p = InputParameters.create("STONER")
    p.CONTROL.POTFIL = "Fe.pot"
    return p


def test_relative_zero_is_fermi_energy():
    p = parameters()
    p.ENERGY.EMINEV = 0.0
    p.ENERGY.EMAXEV = 0.0
    p.to_string(validate=True)


def test_missing_d_channel_rejected():
    p = parameters()
    p.SITES.NL = [2]
    with pytest.raises(DataValidityError, match="d channel"):
        p.validate("save")
    p.SITES.NL = [3]
    p.validate("save")
