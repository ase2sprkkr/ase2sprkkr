"""Task-specific KKRSPEC default values and restrictions."""
import numpy as np
import pytest
from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError, DataValidityErrors


@pytest.fixture(params=["AIPES","BAND","CLPES","SPLEED"])
def p(request):
    p = InputParameters.create(request.param)
    p.CONTROL.POTFIL = "Fe.pot"
    return p


@pytest.mark.parametrize("p,values", [
    ("AIPES", {"ENERGY.EWORK_EV":5., "SPEC_PH.EPHOT":1253.6}),
    ("BAND", {"SPEC_EL.K1":[1.,0.], "SPEC_EL.NK1":20, "SPEC_BAND.CALC_TRANS_PROB":True}),
], indirect=["p"])
def test_explicit_options(p, values):
    p.set(values)
    text = p.to_string()
    q = p._definition.read_from_string(text)
    for option,value in values.items():
        section,name = option.split(".")
        np.testing.assert_equal(q[section][name](), value)


@pytest.mark.parametrize("p,option,value", [
    (task, option, value)
    for tasks, option, value in [
        (("AIPES","CLPES","SPLEED"), "SPEC_EL.NT", 2),
        (("AIPES","CLPES","SPLEED"), "ENERGY.EWORK_EV", -1.),
        (("AIPES","BAND"), "ENERGY.SPLITSS", True),
        (("AIPES","BAND"), "ENERGY.NE", [0]),
        (("AIPES","SPLEED"), "SPEC_EL.K1", [1.,0.]),
        (("AIPES",), "SPEC_EL.NP", 0),
        (("AIPES",), "SPEC_EL.THETA", [0.,45.]),
        (("AIPES",), "ENERGY.IMV_FIN_EV", float("nan")),
        (("AIPES",), "SPEC_PH.EPHOT", 0.),
        (("BAND",), "SPEC_BAND.EIG_IME", 0.),
        (("BAND",), "SPEC_BAND.EIG_IME", float("nan")),
        (("BAND",), "SPEC_BAND.NEIGMAX", 0),
        (("BAND",), "SPEC_EL.NK1", 0),
        (("BAND",), "SPEC_EL.K3", [1.,0.]),
        (("BAND",), "ENERGY.IMV_INI_EV", -1.),
        (("CLPES",), "SPEC_CL.CL", "1P"),
        (("CLPES",), "SPEC_CL.IT", 0),
        (("CLPES",), "SPEC_PH.NPOL", 0),
        (("CLPES",), "SPEC_PH.NPOL", 3),
        (("SPLEED",), "ENERGY.EMINEV", -1.),
        (("SPLEED",), "ENERGY.EMAXEV", 5.),
        (("SPLEED",), "ENERGY.EMIN", 1.),
        (("SPLEED",), "ENERGY.NE", [1]),
        (("SPLEED",), "SPEC_EL.THETA", [40.,50.]),
        (("SPLEED",), "SPEC_EL.POL0", [0,0,1]),
    ] for task in tasks
], indirect=["p"])
def test_invalid(p, option, value):
    with pytest.raises((DataValidityError, DataValidityErrors, ValueError)):
        p.set({option:value})
        p.validate("save")


@pytest.mark.parametrize("p", ["CLPES"], indirect=True)
def test_single_core_state_bounds(p):
    p.ENERGY.NE.set([1])
    p.SPEC_CL.IE_ICST.set(7)
    with pytest.raises((DataValidityError, DataValidityErrors), match="state count"):
        p.validate("save")
