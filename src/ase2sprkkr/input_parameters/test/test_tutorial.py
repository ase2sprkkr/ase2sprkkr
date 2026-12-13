import io
import pytest
from ._pytest_helpers import native_parameters, assert_invalid_configuration
from ..definitions.tutorial import TUTORIAL_TASKS
from ...common.warnings import DataValidityError, DataValidityWarning


def parameters(task="YLM"):
    p = native_parameters("TUTORIAL")
    p.TASK["TUT-TASK"].set(task)
    if task == "DOS-CLU":
        p.TAU.CLUSTER.set(True)
        p.TAU.CLURAD.set(2.2)
    return p


_INVALID_BRANCH_VALUES = {
    "YLM": [("TASK.M", 3), ("TASK.L", -1)],
    "JLX": [("TASK.NX", 1), ("TASK.LMAX", 5),
            ("TASK.XMAX", .001), ("TASK.XMIN", .0001)],
    "RWF-L": [("ENERGY.EMINEV", 1.), ("SCF.FULLPOT", True)],
    "RWF-E": [("ENERGY.GRID", [5]), ("MODE.MODE", "FREL"),
              ("TASK.ITSEL", 0), ("CONTROL.FSOHFF", True)],
    "DOS-BULK": [("TAU.CLUSTER", True), ("ENERGY.NE", [1])],
    "DOS-SS": [("TAU.KKRMODE", "TB"), ("TAU.CLUSTER", True)],
}


@pytest.mark.parametrize("task", list(TUTORIAL_TASKS))
def test_roundtrip(task):
    p = parameters(task)
    text = p.to_string(validate=True)
    q = p._definition.read_from_file(io.StringIO(text))
    assert q.TASK["TUT-TASK"]() == task
    assert text == q.to_string(validate=True)
    for path, value in _INVALID_BRANCH_VALUES.get(task, ()):
        assert_invalid_configuration(p, {path: value})
        section, name = path.split(".")
        p[section][name].clear()
    if task == "DOS-BULK":
        p.TAU.set(CLUSTER=True, BZINT="POINTS", CLURAD=2.2)
        p.validate("save")
        p.TASK["TUT-TASK"].set("DOS-CLU")
        with pytest.raises(DataValidityError, match="DOS-CLU"):
            p.validate("save")
        p.TAU.BZINT.clear()
        p.validate("save")
    elif task == "JLX-ASYMPT":
        p.TASK["X-RANGE"].set("LARGE")
        p.TASK.XMIN = .1
        p.TASK["X-RANGE"].set("SMALL")
        with pytest.warns(DataValidityWarning, match="TASK.XMIN is fixed"):
            text = p.to_string(validate=True)
        assert p._definition.read_from_string(text).TASK.XMIN() == .001
    elif task == "POT-DECOMP":
        p.SCF.FULLPOT.set(True)
        with pytest.raises(DataValidityError, match="ASA"):
            p.validate("save")
    elif task == "RWF-L":
        assert p.MODE.MODE() == "SREL"
        assert p.ENERGY.NE().tolist() == [10]
        assert p.ENERGY.EMIN() == 1e-7


def test_changing_subtask_updates_written_defaults():
    p = parameters()
    assert p.ENERGY.NE().tolist() == [1]
    p.TASK.M.set(1)
    p.TASK["TUT-TASK"].set("DOS-SS")
    assert not p.TASK["M"].is_allowed()
    with pytest.warns(DataValidityWarning, match="TASK.M"):
        text = p.to_string(validate=True)
    assert "\tM=" not in text
    assert p.ENERGY.NE().tolist() == [300]
    assert p.TAU.KKRMODE() == "STANDARD"
    p.TASK["TUT-TASK"].set("RWF-E")
    assert p.ENERGY.NE().tolist() == [10]
    assert p.MODE.MODE() == "SREL"
    assert p.TASK.L.is_allowed() and p.TASK["ITSEL"].is_allowed()
    p.TASK["TUT-TASK"].set("YLM")
    assert p.TASK.M() == 1
