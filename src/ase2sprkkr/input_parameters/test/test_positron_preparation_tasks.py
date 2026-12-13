"""Native input discovery for positron preparation and lifetime."""
import pytest
from ...common.warnings import DataValidityError

from ..input_parameters import InputParameters
from ._pytest_helpers import native_parameters


@pytest.mark.parametrize("task,grid,ne,posvc", [
    ("POSANIPREP", 0, 1, "DR"),
    ("POSANITAU", 5, 30, "IPM"),
])
def test_defaults_and_discovery(task, grid, ne, posvc, tmp_path):
    p = native_parameters(task)
    with pytest.raises(DataValidityError, match="EMIN"):
        p.validate("save")
    p.ENERGY.EMIN = -.1
    if task == "POSANITAU":
        with pytest.raises(DataValidityError, match="EMAX"):
            p.validate("save")
        p.ENERGY.EMAX = .2
    assert p.TASK.POSVC() == "BM"
    text = p.to_string(validate=True)
    assert f"GRID={{{grid}}}" in text and f"NE={{{ne}}}" in text
    assert "POSVC=BM" in text and "EMIN=-0.1" in text
    assert ("EMAX=0.2" in text) == (task == "POSANITAU")
    assert "SPLITSS" not in text

    p.set({"TASK.POSVC": posvc, "CONTROL.NONMAG": True})
    filename = tmp_path / "prep.in"
    filename.write_text(p.to_string(validate=True))
    q = InputParameters.from_file(filename)
    assert q.task_name == task
    assert not q.task_definition.mpi
    assert q.TASK.POSVC() == posvc and q.CONTROL.NONMAG()
    q.CONTROL.DATASET = "Fe"
    assert q.CONTROL.ADSI() == task
    files, suffix = (q.output_files(tmp_path), "_pos_dat.pan") if task == "POSANIPREP" else (
        q.cache_files(tmp_path), "_positron.rho")
    assert str(tmp_path / f"Fe_{task}{suffix}") in map(str, files)
