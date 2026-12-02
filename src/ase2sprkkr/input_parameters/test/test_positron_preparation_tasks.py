"""Input checks only; no numerical positron preparation."""
import io
import pickle
import warnings
import pytest
from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError, DataValidityErrors, DataValidityWarning


@pytest.fixture(params=["POSANIPREP", "POSANITAU"])
def p(request):
    p = InputParameters.create(request.param)
    p.CONTROL.POTFIL.set("Fe.pot")
    p.ENERGY.EMIN.set(-0.1)
    return p


def test_defaults_and_discovery(p, tmp_path):
    with pytest.warns(DataValidityWarning, match="band") as caught:
        text = p.to_string()
    prep = p.task_name == "POSANIPREP"
    terms = ("3D", "KMROT=0", "NQ=NT") if prep else ("POSVC",)
    assert all(term in str(caught[0].message) for term in terms)
    assert ("GRID={0}" if prep else "GRID={5}") in text
    assert ("NE={1}" if prep else "NE={30}") in text
    assert "POSVC=BM" in text and "EMIN=-0.1" in text
    assert "EMAX=" not in text and "SPLITSS" not in text
    filename = tmp_path / "prep.in"
    filename.write_text(text)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DataValidityWarning)
        q = InputParameters.from_file(filename)
        assert q.TASK.TASK() == p.task_name
        assert pickle.loads(pickle.dumps(q)).to_string() == text
    assert q.task_definition.mpi is False


@pytest.mark.parametrize("posvc", ["BM", "DR", "IPM"])
def test_posvc(p, posvc):
    p.TASK.POSVC.set(posvc)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DataValidityWarning)
        q = p._definition.read_from_file(io.StringIO(p.to_string()))
    assert q.TASK.POSVC() == posvc


@pytest.mark.parametrize("section,name,value", [
    ("MODE", "MODE", "SREL"), ("MODE", "MODE", "SP-SREL"), ("MODE", "MODE", "NREL"),
    ("SCF", "FULLPOT", True), ("ENERGY", "EMINEV", 1.), ("TAU", "BZINT", "CLUSTER"),
])
def test_constraints(p, section,name,value):
    p[section][name].set(value)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DataValidityWarning)
        with pytest.raises((DataValidityError, DataValidityErrors)):
            p.validate("save")


def test_nonmag_allowed(p):
    p.CONTROL.NONMAG.set(True)
    with pytest.warns(DataValidityWarning):
        p.validate("save")


@pytest.mark.parametrize("p", ["POSANITAU"], indirect=True)
def test_upper_bound(p):
    p.ENERGY.EMAX.set(0.2)
    with pytest.warns(DataValidityWarning):
        text = p.to_string()
    assert "EMAX=0.2" in text


@pytest.mark.parametrize("p,option,value", [
    ("POSANIPREP", "GRID", [5]), ("POSANIPREP", "NE", [2]),
    ("POSANITAU", "GRID", [0]), ("POSANITAU", "NE", [30,30]),
    ("POSANITAU", "EMAXEV", 1.),
], indirect=["p"])
def test_energy_constraints(p, option, value):
    p.ENERGY[option].set(value)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DataValidityWarning)
        with pytest.raises((DataValidityError, DataValidityErrors)):
            p.validate("save")
