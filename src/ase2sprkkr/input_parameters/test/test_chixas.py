"""CHIXAS external data and grammar; no numerical solver run."""
import io
from pathlib import Path
import pickle
import pytest
from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError, DataValidityErrors


def test_defaults_and_data_roundtrip(tmp_path):
    p = InputParameters.create("CHIXAS")
    p.CONTROL.POTFIL.set("Fe.pot")
    with pytest.raises((DataValidityError, DataValidityErrors), match="required"):
        p.validate("save")
    p.TASK.NEF.set([[1., 2., 3.]])
    p.TASK.CHISPN.set([1.])
    p.TASK.CHIVV.set([0.2])
    text = p.to_string()
    q = p._definition.read_from_file(io.StringIO(text))
    assert q.TASK.ITXRAY() == 1 and q.TASK.CL() == "2P"
    assert "NEF1=" in text and "CHISPN=" in text
    assert q.TASK.NEF(all_values=True)[0].tolist() == [1., 2., 3.]
    assert q.ENERGY.EMAX() == 4 and q.ENERGY.NE().tolist() == [180]
    assert pickle.loads(pickle.dumps(q)).to_string() == q.to_string()
    assert p.task_definition.executable == "kkrchi" and p.task_definition.mpi is False

    # The same schema also supports multiple data types.
    p.TASK.NEF.set([[1., 2.], [3., 4.]])
    p.TASK.CHISPN.set([1., 2.])
    p.TASK.CHIVV.set([0.2, 0.3])
    p.TASK.ITXRAY.set(2)
    p.TASK.ABSUNIT.set(True)
    q = p._definition.read_from_file(io.StringIO(p.to_string()))
    assert q.TASK.ITXRAY() == 2 and q.TASK.ABSUNIT() is True
    assert q.TASK.NEF(all_values=True)[1].tolist() == [3., 4.]

    p.CONTROL.DATASET = "manifest_test"
    p.CONTROL.ADSI = ""
    names = {Path(path.pathname).name for path in p.output_files(tmp_path)}
    assert "manifest_test_*_L23.rat" in names
    assert {f"manifest_test_*_{kind}.pol" for kind in ("ss", "ls", "sl", "ll")} <= names
    assert {f"manifest_test_*_L23_spec_{kind}" for kind in ("0", "s", "o", "sr")} <= names
    assert {
        f"manifest_test_*_L23_{kind}.rat"
        for kind in ("SSZ", "SSX", "SST", "LLZ", "LLX", "LLT", "TOT")
    } <= names
    assert "manifest_test_*_GG.dat" not in names

    # The same task adds shells and diagnostics when configured for 3D output.
    p.TASK.CL = "3D"
    p.TASK.PRINT = 1
    names = {Path(path.pathname).name for path in p.output_files(tmp_path)}
    assert "manifest_test_*_M45.rat" in names
    assert "manifest_test_*_GG.dat" in names
