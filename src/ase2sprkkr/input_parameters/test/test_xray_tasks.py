"""Native X-ray spectroscopy input contracts."""
import pytest
from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.input_parameters.input_parameters import InputParameters


@pytest.fixture(params=["XAS", "XES", "XRS"])
def p(request):
    p = InputParameters.create(request.param)
    p.CONTROL.POTFIL = "Fe.pot"
    return p


@pytest.mark.parametrize("p,options", [
    ("XAS", {"IT": 2, "CL": "3D", "POLOBS": "C", "OUTPUT": "SIGMA", "FRAMEGAM": 20.}),
    ("XES", {"IT": 2, "CL": "3D", "POLOBS": "C", "TAUCORE": [.4,.6], "FRAMETET": 30., "WRREGIRR": True}),
    ("XRS", {"NE3": 60, "EMAX3": 10., "TSELECT": 1, "TAUCORE": [.3,.5], "POLOBS": "C"}),
], indirect=["p"])
def test_explicit_options(p, options, tmp_path):
    import numpy as np
    p.TASK.set(options)
    if p.task_name == "XAS":
        p.ENERGY.EMAX = 2.
    path = tmp_path / "options.in"
    p.save_to_file(path, atoms=False)
    q = InputParameters.from_file(path)
    assert q.task_name == p.task_name
    for name, value in options.items():
        np.testing.assert_equal(q.TASK[name](), value)
    if p.task_name == "XAS":
        assert q.ENERGY.EMAX() == 2.


@pytest.mark.parametrize("section,name,value", [
    ("MODE", "MODE", "NREL"), ("MODE", "MODE", "SREL"), ("MODE", "MODE", "SP-SREL"),
    ("ENERGY", "SPLITSS", True), ("TASK", "CL", "1P"),
])
def test_shared_restrictions(p, section, name, value):
    p[section][name].set(value)
    with pytest.raises(DataValidityError):
        p.validate("save")


@pytest.mark.parametrize("p,section,name,value", [
    ("XAS", "ENERGY", "GRID", [6,3]), ("XAS", "ENERGY", "NE", [180,30]),
    ("XES", "ENERGY", "GRID", [3,5]), ("XES", "ENERGY", "NE", [300,30]),
    ("XRS", "ENERGY", "GRID", [6,3]), ("XRS", "ENERGY", "NE", [180,30]),
    ("XAS", "TASK", "FRAMEGAM", float("inf")),
    ("XES", "TASK", "TAUCORE", [-.1]), ("XRS", "TASK", "TAUCORE", [-.1]),
    ("XRS", "TASK", "EMAX3", 4.), ("XRS", "TASK", "EMAX3", float("inf")),
], indirect=["p"])
def test_specific_restrictions(p, section, name, value):
    p[section][name].set(value)
    with pytest.raises(DataValidityError):
        p.validate("save")


@pytest.mark.parametrize("name,value", [("IT",0), ("CL","6S")])
def test_invalid_shell_selection(p, name, value):
    with pytest.raises(DataValidityError):
        p.TASK[name].set(value)


@pytest.mark.parametrize("p,section,name,value", [
    ("XAS","TASK","DIPOL",2), ("XES","TASK","DIPOL",2),
    ("XRS","TASK","NE3",0), ("XRS","TASK","TSELECT",3),
    ("XES","ENERGY","NE",0), ("XES","ENERGY","NE",1),
], indirect=["p"])
def test_invalid_values(p, section, name, value):
    with pytest.raises(DataValidityError):
        p[section][name].set(value)


@pytest.mark.parametrize("p", ["XAS","XES"], indirect=True)
def test_nab_override(p):
    p.TASK.ME = "NAB"
    with pytest.warns(DataValidityWarning, match="forces DIPOL"):
        p.validate("save")


@pytest.mark.parametrize("p", ["XAS"], indirect=True)
def test_nondipole_precedence(p):
    p.TASK.NONDIPE2 = p.TASK.NONDIPM1 = True
    with pytest.warns(DataValidityWarning, match="takes precedence"):
        p.validate("save")
