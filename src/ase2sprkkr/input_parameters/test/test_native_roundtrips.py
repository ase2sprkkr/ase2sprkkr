"""Native geometry and selector transitions, including their input syntax."""

import warnings

import numpy as np
import pytest

from ..input_parameters import InputParameters
from ._pytest_helpers import native_parameters
from ...common.warnings import DataValidityError, DataValidityWarning
from ...common.generated_configuration_definitions import LengthMismatchWarning


@pytest.mark.filterwarnings("ignore:^ASA PLOT2DRHO still writes potential:ase2sprkkr.common.warnings.DataValidityWarning")
def test_plot2d_window_and_selectors(tmp_path):
    p = native_parameters("PLOT2DPR")
    task = p.TASK
    path = tmp_path / "options.in"
    task.TASK = "PLOT2DPOT"
    path.write_text(p.to_string(validate=True))
    assert InputParameters.from_file(path).TASK.TASK() == "PLOT2DPOT"
    task.TASK = "PLOT2DRHO"
    with pytest.warns(DataValidityWarning, match="still writes potential"):
        text = p.to_string(validate=True)
    assert p._definition.read_from_string(text).TASK.TASK() == "PLOT2DRHO"
    p.SCF.FULLPOT = True
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message="ASA PLOT2DRHO still writes potential",
                                category=DataValidityWarning)
        p.validate("save")
    task.TASK = "PLOT2DPR"
    p.SCF.FULLPOT = False

    for a, b in (([0., 0., 0.], [0., 1., 0.]), ([1., 0., 0.], [2., 0., 0.])):
        task.set(AVEC=a, BVEC=b)
        with pytest.raises(DataValidityError, match="nonzero, nonparallel"):
            p.validate("save")
    task.set(AVEC=[1., 0., 0.], BVEC=[1., 2., 0.])
    with pytest.warns(DataValidityWarning, match="orthogonalizes"):
        p.validate("save")
    task.set(AVEC=[3., 0., 0.], BVEC=[0., .001, 0.], DVEC=[-1., 0., 0.], NA=60)
    with pytest.raises(DataValidityError, match="rounds to zero"):
        p.validate("save")
    task.NB = 1
    text = p.to_string(validate=True)
    path.write_text(text)
    parsed = InputParameters.from_file(path)
    assert parsed.task_name == "PLOT2DPR"
    assert parsed.to_string() == text
    np.testing.assert_equal(parsed.to_dict(), p.to_dict())



def test_ekrel_path_and_fermi_surface(tmp_path):
    p = native_parameters("EKREL")
    task = p.TASK
    p.CONTROL.set(DATASET="custom", ADSI="")
    assert tuple(map(str, p.result_files(tmp_path))) == (str(tmp_path / "custom.bnd"),)
    for changes, message in (
        ({"EMAX": 0.}, "EMIN < TASK.EMAX"),
        ({"EMAX": None, "KA": [[0., 0., 0.]]}, "Lengths differ"),
        ({"KA": [[0., 0., 0.]], "KE": [[0., 0., 0.]]}, "nonzero segment"),
        ({"KA": [[0., 0., 0.], [1., 0., 0.]], "KE": [[1., 0., 0.]]}, "Lengths differ"),
    ):
        if message == "Lengths differ":
            with pytest.warns(LengthMismatchWarning, match=message):
                task.set(changes)
        else:
            task.set(changes)
        with pytest.raises(DataValidityError, match=message):
            p.validate("save")
    task.KE = [[1., 0., 0.], [1., 1., 0.]]
    task.NE = 4000
    assert task.NKDIR() == 2
    text = p.to_string(validate=True)
    assert all(f"{name}{i}=" in text for name in ("KA", "KE") for i in (1, 2))
    parsed = p._definition.read_from_string(text)
    assert parsed.to_string() == text
    np.testing.assert_equal(parsed.to_dict(), p.to_dict())

    task.set(KA=None, KE=None, **{"F-SURF": True, "ESLICE": 2.})
    assert tuple(map(str, p.result_files(tmp_path))) == (str(tmp_path / "*.bxsf"),)
    assert str(tmp_path / "custom.bnd") in map(str, p.output_files(tmp_path))
    with pytest.raises(DataValidityError, match="ESLICE"):
        p.validate("save")
    task.ESLICE = .5
    text = p.to_string(validate=True)
    assert "F-SURF" in text and "ESLICE=0.5" in text
    assert "NKDIR=" not in text
    assert p._definition.read_from_string(text.replace("F-SURF", "F-SURF\n\tNKDIR=0"), report_invalid="raise").TASK.NKDIR() in (None, 0)
    parsed = p._definition.read_from_string(text)
    assert parsed.to_string() == text
    np.testing.assert_equal(parsed.to_dict(), p.to_dict())


def test_clxps_numbered_geometries():
    p = native_parameters("CLXPS")
    task = p.TASK
    task.CL = "4F"
    p.ENERGY.NE = 6
    with pytest.raises(DataValidityError, match="4.l.2"):
        p.validate("save")
    p.ENERGY.NE = 18
    task.ANGRES = True
    with pytest.raises(DataValidityError, match="complete geometry"):
        p.validate("save")
    task.ANGRES.clear()
    task.ANGQ = [[0., 0.]]
    with pytest.raises(DataValidityError, match="equal length"):
        p.validate("save")
    task.set(ANGRES=True, ANGQ=[[0., 0.], [45., 0.]],
             ANGE=[[90., 0.], [90., 0.]], ANGK=[[45., 0.], [30., 0.]])
    text = p.to_string(validate=True)
    parsed = p._definition.read_from_string(text)
    np.testing.assert_equal(parsed.to_dict(), p.to_dict())
    for name in ("ANGQ", "ANGE", "ANGK"):
        assert all(f"{name}{i}=" in text for i in (1, 2))
    task.set(ANGQ0=[0., 0.], ANGE0=[90., 0.], ANGK0=[45., 0.])
    with pytest.warns(DataValidityWarning, match="Geometry 0 overrides"):
        text = p.to_string(validate=True)
    with pytest.warns(DataValidityWarning, match="Geometry 0 overrides"):
        parsed = p._definition.read_from_string(text)
    np.testing.assert_equal(parsed.to_dict(), p.to_dict())


def test_vbpes_custom_geometry():
    p = native_parameters("VBPES")
    task = p.TASK
    task.GEOMETRY = 3
    with pytest.raises(DataValidityError, match="Custom geometry"):
        p.validate("save")
    task.TETPH = 45.
    with pytest.raises(DataValidityError, match="requires PHIPH"):
        p.validate("save")
    task.set(GEOMETRY=4, PHIPH=90., ImEFIN=.02)
    text = p.to_string(validate=True)
    assert "TETPH=45.0" in text
    np.testing.assert_equal(p._definition.read_from_string(text).to_dict(), p.to_dict())
    task.set(GEOMETRY=3, TETPH=None, PHIPH=None, QVECPH=[1., 0., 1.])
    text = p.to_string(validate=True)
    assert "QVECPH=" in text
    np.testing.assert_equal(p._definition.read_from_string(text).to_dict(), p.to_dict())
