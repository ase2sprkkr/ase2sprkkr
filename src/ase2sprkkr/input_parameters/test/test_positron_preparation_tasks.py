"""Input checks only; no numerical positron preparation."""
import io
import pickle
import warnings
import pytest
from ..input_parameters import InputParameters
from ...common.warnings import DataValidityWarning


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
    assert q.TASK.POSVC() == "BM"


    # The explicit variants reuse the already verified task and input.
    q.CONTROL.NONMAG = True
    if not prep:
        q.ENERGY.EMAX = .2
    for posvc in ("DR", "IPM"):
        q.TASK.POSVC = posvc
        with pytest.warns(DataValidityWarning, match="band"):
            text = q.to_string()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DataValidityWarning)
            q = q._definition.read_from_file(io.StringIO(text))
        assert q.TASK.POSVC() == posvc and q.CONTROL.NONMAG()
        if not prep:
            assert "EMAX=0.2" in text
